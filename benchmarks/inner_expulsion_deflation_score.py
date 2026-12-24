"""Track re-entry of originally interior cells after cavity drainage."""

from benchmarks.inner_expulsion_timing_score import _measurement, _position


TIME_TOL = 1e-9


def _at(rows, t):
    return next((row for row in rows if abs(row['t'] - t) <= TIME_TOL), None)


def _inside(row):
    return {address for address, inside in _position(row).items() if inside}


def _spells(rows, cohort, end_draining_t, persistence):
    """Follow every interval of consecutive interior samples for the same cells."""
    active = {}
    completed = {address: [] for address in sorted(cohort)}
    for row in rows:
        inside = _inside(row) & cohort
        for address in active.keys() - inside:
            completed[address].append(active.pop(address))
        for address in inside:
            measurement = _measurement(row, address)
            if address not in active:
                active[address] = dict(start=measurement, end=measurement, confirmed_t=None,
                                       onset_phase='draining' if row['t'] <= end_draining_t + TIME_TOL else 'hold')
            spell = active[address]
            spell['end'] = measurement
            if spell['confirmed_t'] is None and row['t'] - spell['start']['t'] >= persistence - TIME_TOL:
                spell['confirmed_t'] = row['t']
    for address, spell in active.items():
        completed[address].append(spell)

    return {address: dict(spells=spells,
                          first_inside=spells[0] if spells else None,
                          first_sustained=next((x for x in spells if x['confirmed_t'] is not None), None),
                          inside_at_end=address in active,
                          sustained_at_end=address in active and active[address]['confirmed_t'] is not None,
                          late_endpoint_unconfirmed=address in active and active[address]['confirmed_t'] is None)
            for address, spells in completed.items()}


def _summary(lineages, cohort, at_target, end_draining_t):
    selected = {a: lineages[a] for a in sorted(cohort)}
    return dict(any_inside=sorted(a for a, x in selected.items() if x['first_inside'] is not None),
                inside_during_draining=sorted(a for a, x in selected.items()
                                              if any(s['start']['t'] <= end_draining_t + TIME_TOL for s in x['spells'])),
                inside_during_hold=sorted(a for a, x in selected.items()
                                          if any(s['end']['t'] > end_draining_t + TIME_TOL for s in x['spells'])),
                inside_at_drain_end=sorted(cohort & at_target),
                sustained_reentry=sorted(a for a, x in selected.items() if x['first_sustained'] is not None),
                sustained_onset_during_draining=sorted(a for a, x in selected.items() if x['first_sustained']
                                                     and x['first_sustained']['onset_phase'] == 'draining'),
                sustained_onset_during_hold=sorted(a for a, x in selected.items() if x['first_sustained']
                                                 and x['first_sustained']['onset_phase'] == 'hold'),
                sustained_confirmed_during_draining=sorted(a for a, x in selected.items() if x['first_sustained']
                                                         and x['first_sustained']['confirmed_t'] <= end_draining_t + TIME_TOL),
                endpoint_inside=sorted(a for a, x in selected.items() if x['inside_at_end']),
                endpoint_sustained=sorted(a for a, x in selected.items() if x['sustained_at_end']),
                late_endpoint_unconfirmed=sorted(a for a, x in selected.items() if x['late_endpoint_unconfirmed']))


def score(reference_rows, sham_rows, drain_rows, branch_t, end_draining_t, *, persistence=1.):
    """Score re-entry over the same ages with the original lineage addresses fixed."""
    if persistence <= 0 or end_draining_t <= branch_t:
        raise ValueError('Invalid drainage or persistence interval')
    anchor = next((r for r in reference_rows if len(r['addresses']) == 64), None)
    expansion_270 = next((r for r in reference_rows if r['water_pl'] >= 270. and r.get('share', 0.) >= .8
                          and r.get('cavity') and r['t'] <= branch_t + TIME_TOL), None)
    branch = _at(reference_rows, branch_t)
    if anchor is None or expansion_270 is None or branch is None or anchor['t'] > expansion_270['t']:
        raise ValueError('Missing reference 64-cell, 270 pL or branch observation')
    reference_addresses = _position(branch).keys()
    end_t = min(sham_rows[-1]['t'], drain_rows[-1]['t'])
    arms = {}
    for name, rows in (('sham', sham_rows), ('drain', drain_rows)):
        rows = [r for r in rows if branch_t - TIME_TOL <= r['t'] <= end_t + TIME_TOL]
        if (not rows or abs(rows[0]['t'] - branch_t) > TIME_TOL or abs(rows[-1]['t'] - end_t) > TIME_TOL
                or _at(rows, end_draining_t) is None or any(a['t'] >= b['t'] for a, b in zip(rows, rows[1:]))
                or len(reference_addresses) != 64 or _position(rows[0]).keys() != reference_addresses
                or any(row['addresses'] != rows[0]['addresses'] for row in rows)):
            raise ValueError(f'Arm {name} lacks matched observations or changes cell addresses')
        arms[name] = rows
    if arms['sham'][0]['addresses'] != arms['drain'][0]['addresses']:
        raise ValueError('The fresh arms do not share the same ordered addresses at the branch')

    original = _inside(anchor)
    sham_inside = _inside(arms['sham'][0])
    drain_inside = _inside(arms['drain'][0])
    archived_inside = _inside(branch)
    broader = original - sham_inside - drain_inside
    primary = broader & _inside(expansion_270)
    lineages = {a: _spells(rows, broader, end_draining_t, persistence) for a, rows in arms.items()}
    targets = {a: _at(rows, end_draining_t) for a, rows in arms.items()}

    def compare(cohort):
        summaries = {a: _summary(lineages[a], cohort, _inside(targets[a]), end_draining_t) for a in arms}
        sham, drain = (set(summaries[a]['endpoint_sustained']) for a in ('sham', 'drain'))
        return dict(cohort=sorted(cohort), **summaries, shared_endpoint_sustained=sorted(sham & drain),
                    drain_only_endpoint_sustained=sorted(drain - sham), sham_only_endpoint_sustained=sorted(sham - drain))

    return dict(anchor=_measurement(anchor), expansion_270=_measurement(expansion_270), branch=_measurement(branch),
                branch_disagree=sorted(sham_inside ^ drain_inside),
                original_branch_disagree=sorted(original & (sham_inside ^ drain_inside)),
                archived_branch_disagree={a: sorted(original & (inside ^ archived_inside))
                                         for a, inside in (('sham', sham_inside), ('drain', drain_inside))},
                end_draining_t=end_draining_t, end_t=end_t, persistence=persistence,
                last_scorable_onset_t=end_t - persistence,
                primary=compare(primary), broader=compare(broader), lineages=lineages,
                readouts={a: dict(branch=_measurement(rows[0]), drain_end=_measurement(targets[a]),
                                  endpoint=_measurement(rows[-1]))
                          for a, rows in arms.items()})
