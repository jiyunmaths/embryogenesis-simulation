"""Score original inner-cell lineages under three cavity filling schedules."""

from statistics import median


def _position(row):
    if len(set(row['addresses'])) != len(row['addresses']):
        raise ValueError(f'Duplicate lineage addresses at t={row["t"]}')
    return {a: bit == '1' for a, bit in zip(row['addresses'], row['inner'], strict=True)}


def _same_prefix(full, branch, time):
    x = [row for row in full if row['t'] <= time]
    y = [row for row in branch if row['t'] <= time]
    return len(x) == len(y) and all(a['t'] == b['t'] and _position(a) == _position(b)
                                    and abs(a['water_pl'] - b['water_pl']) <= 1e-4
                                    for a, b in zip(x, y))


def _measurement(row, address=None):
    cavity = row.get('cavity') or {}
    shell = row.get('shell') or {}
    return dict(t=row['t'], water_pl=row['water_pl'], pressure_pa=cavity.get('pressure_pa'),
                near_um=cavity.get('near_um'), shell_min_um=shell.get('min_um'),
                neighbor_min_um=(shell.get('neighbor_min_um') or {}).get(address))


def _exposures(rows, cohort, persistence):
    """Return first exterior runs that last at least the required interval."""
    pending, events = {}, {}
    previous = None
    for row in rows:
        for address, inside in _position(row).items():
            if address not in cohort or address in events:
                continue
            if inside:
                pending.pop(address, None)
                continue
            start, before = pending.setdefault(address, (row, previous))
            if row['t'] - start['t'] >= persistence - 1e-9:
                events[address] = dict(_measurement(start, address), confirmed_t=row['t'],
                                       before=None if before is None else _measurement(before, address))
        previous = row
    return dict(sorted(events.items()))


def _first_crossing(rows, target):
    return next((r for r in rows if r['water_pl'] >= target), None)


def _observe(row, events, risk_set, last_scorable):
    if row is None:
        return None
    at_risk_inside = sorted(a for a, inside in _position(row).items() if inside and a in risk_set)
    cumulative = None if row['t'] > last_scorable + 1e-9 else sorted(
        a for a, event in events.items() if event['t'] <= row['t'])
    return dict(_measurement(row), inside=at_risk_inside, cumulative_exits=cumulative)


def score(full_rows, half_rows, hold_rows, branch_t, *, volumes=(150., 250.), hold_window=6.25, persistence=1.):
    """Compare same-lineage onset under full fill, half fill, and a verified hold."""
    arms = dict(full=full_rows, half=half_rows, hold=hold_rows)
    if persistence <= 0 or hold_window <= 0:
        raise ValueError('Observation intervals must be positive')
    if any(not rows or any(a['t'] >= b['t'] for a, b in zip(rows, rows[1:])) for rows in arms.values()):
        raise ValueError('Each arm needs strictly increasing sample times')
    anchor = next(row for row in full_rows if len(row['addresses']) == 64)
    branch_rows = {arm: [row for row in rows if row['t'] >= branch_t] for arm, rows in arms.items()}
    address_set = set(anchor['addresses'])
    for arm, rows in branch_rows.items():
        if len(rows) < 2 or rows[0]['t'] != branch_t or any(set(r['addresses']) != address_set for r in rows):
            raise ValueError(f'Arm {arm} lacks the branch state or changes cell IDs after branching')
    cohort = {a for a, inside in _position(anchor).items() if inside}
    exposed_at_branch = {a for a, inside in _position(branch_rows['full'][0]).items() if not inside and a in cohort}
    prior_events = _exposures([r for r in full_rows if anchor['t'] <= r['t'] <= branch_t], cohort, persistence)
    risk_set = cohort - exposed_at_branch - prior_events.keys()
    events = {arm: _exposures(rows, risk_set, persistence) for arm, rows in branch_rows.items()}
    last_scorable = {arm: rows[-1]['t'] - persistence for arm, rows in branch_rows.items()}

    def observe(arm, row):
        return _observe(row, events[arm], risk_set, last_scorable[arm])

    matched_volume, matched_age = [], []
    for target in volumes:
        crossings = {arm: _first_crossing(branch_rows[arm], target) for arm in ('full', 'half')}
        matched_volume.append(dict(target_pl=target, **{a: observe(a, r) for a, r in crossings.items()}))
        if crossings['half'] is not None:
            age = crossings['half']['t']
            full_at_age = next((r for r in branch_rows['full'] if r['t'] == age), None)
            matched_age.append(dict(age=age, target_half_pl=target, full=observe('full', full_at_age),
                                    half=observe('half', crossings['half'])))

    age_tol = max(b['t'] - a['t'] for rows in branch_rows.values() for a, b in zip(rows, rows[1:]))
    paired = {}
    for address in sorted(events['full'].keys() & events['half'].keys()):
        full, half = (events[arm][address] for arm in ('full', 'half'))
        crossing = _first_crossing(branch_rows['half'], full['water_pl'])
        dt = half['t'] - full['t']
        dv = half['water_pl'] - full['water_pl']
        volume_age = None if crossing is None else crossing['t']
        if volume_age is None:
            closer = 'unavailable'
        elif abs(dt) + age_tol < abs(half['t'] - volume_age):
            closer = 'age'
        elif abs(half['t'] - volume_age) + age_tol < abs(dt):
            closer = 'volume'
        else:
            closer = 'within_one_sample'
        paired[address] = dict(full=full, half=half, half_minus_full_t=dt, half_minus_full_pl=dv,
                               half_age_at_full_exit_volume=volume_age, closer=closer)

    window_t = branch_t + hold_window
    window = {arm: observe(arm, next((r for r in rows if abs(r['t'] - window_t) <= 1e-9), None))
              for arm, rows in branch_rows.items()}
    hold = branch_rows['hold']
    hold_pl = hold[0]['water_pl']
    return dict(anchor_t=anchor['t'], branch_t=branch_t, branch_pl=branch_rows['full'][0]['water_pl'],
                cohort=sorted(cohort), exposed_at_branch=sorted(exposed_at_branch), prior_exits=prior_events,
                at_risk=sorted(risk_set), persistence=persistence, pairing_age_tolerance=age_tol,
                pre_match={arm: _same_prefix(full_rows, rows, branch_t) for arm, rows in arms.items() if arm != 'full'},
                trajectories={arm: dict(events=events[arm], last_scorable_t=last_scorable[arm],
                                        right_censored=sorted(risk_set - events[arm].keys()),
                                        final=observe(arm, rows[-1])) for arm, rows in branch_rows.items()},
                hold=dict(max_drift_pl=max(abs(r['water_pl'] - hold_pl) for r in hold), hold_pl=hold_pl,
                          enclosed=all(r.get('share', 0.) >= 0.8 and r.get('crossing', 0) == 0
                                       and r.get('cavity') for r in hold)),
                matched_age=matched_age, matched_volume=matched_volume,
                common_window=dict(duration=hold_window, end=window_t, arms=window),
                paired_events=paired, median_half_minus_full_t=median((p['half_minus_full_t'] for p in paired.values()))
                if paired else None, median_half_minus_full_pl=median((p['half_minus_full_pl'] for p in paired.values()))
                if paired else None)
