"""Compare lineage exposures under uninterrupted and pause-resume filling."""

from statistics import median

from benchmarks.inner_expulsion_timing_score import _exposures, _first_crossing, _measurement, _position


VOLUME_MARKS_PL = (300., 350., 400.)
TIME_TOL = 1e-9


def _at(rows, t):
    return next((r for r in rows if abs(r['t'] - t) <= TIME_TOL), None)


def _through(events, t):
    return {a: e for a, e in events.items() if e['t'] <= t + TIME_TOL}


def _observation(row, events, cohort, censor_t):
    if row is None:
        return None
    inside = {a for a, state in _position(row).items() if state and a in cohort}
    return dict(_measurement(row), inside=sorted(inside), outside=sorted(cohort - inside),
                sustained_onsets=sorted(_through(events, row['t']))
                if row['t'] <= censor_t + TIME_TOL else None)


def score(full_rows, resume_rows, cohort, branch_t, release_t, *, persistence=1., similarity_pl=10.):
    """Track the first sustained onset of each preassigned 270 pL lineage.

    Common-age comparisons subtract the hold duration from resumed ages.
    Events beginning at or before release are reported separately even when
    they attain the required duration after pumping has resumed.
    """
    if release_t <= branch_t or persistence <= 0 or similarity_pl < 0:
        raise ValueError('Invalid hold interval, exposure duration or volume tolerance')
    cohort = set(cohort)
    arms = dict(full=[r for r in full_rows if r['t'] >= branch_t - TIME_TOL],
                resume=[r for r in resume_rows if r['t'] >= branch_t - TIME_TOL])
    for name, rows in arms.items():
        if _at(rows, branch_t) is None or any(a['t'] >= b['t'] for a, b in zip(rows, rows[1:])):
            raise ValueError(f'Arm {name} needs the branch state and strictly increasing times')
        initial = _position(rows[0])
        if not cohort <= {a for a, inside in initial.items() if inside}:
            raise ValueError(f'Arm {name} lacks eligible interior lineages at the branch')
        if len(initial) != 64 or any(_position(row).keys() != initial.keys() for row in rows):
            raise ValueError(f'Arm {name} changes its 64 cell addresses')
    if _position(arms['full'][0]) != _position(arms['resume'][0]):
        raise ValueError('Branch positions do not match the uninterrupted control')
    release = _at(arms['resume'], release_t)
    if release is None:
        raise ValueError('The resume arm has no observation at release')

    delay = release_t - branch_t
    last = {a: rows[-1]['t'] for a, rows in arms.items()}
    censor = {a: t - persistence for a, t in last.items()}
    common_end = min(last['full'], last['resume'] - delay)
    common_censor = common_end - persistence
    if common_censor < branch_t - TIME_TOL:
        raise ValueError('The arms share no follow-up long enough to verify a sustained exit')
    events = {a: _exposures(rows, cohort, persistence) for a, rows in arms.items()}
    confirmation_in_hold = {a: e for a, e in events['resume'].items() if e['confirmed_t'] <= release_t + TIME_TOL}
    started_in_hold = _through(events['resume'], release_t)
    carried_through_release = {a: started_in_hold[a] for a in sorted(started_in_hold.keys() - confirmation_in_hold.keys())}
    new_after_release = {a: e for a, e in events['resume'].items() if a not in started_in_hold}
    common_full = _through(events['full'], common_censor)
    common_resume = _through(new_after_release, common_censor + delay)

    paired = {}
    for address in sorted(common_full.keys() & common_resume.keys()):
        full, resume = common_full[address], common_resume[address]
        delta_volume = resume['water_pl'] - full['water_pl']
        delta_age = resume['t'] - full['t']
        paired[address] = dict(full=full, resume=resume, resume_minus_full_pl=delta_volume,
                               resume_minus_full_t=delta_age, shifted_resume_minus_full_t=delta_age - delay,
                               similar_volume=abs(delta_volume) <= similarity_pl)

    resumed = [r for r in arms['resume'] if r['t'] >= release_t - TIME_TOL]
    volume_comparison = []
    for target in VOLUME_MARKS_PL:
        full_obs = _observation(_first_crossing(arms['full'], target), events['full'], cohort, censor['full'])
        resume_obs = _observation(_first_crossing(resumed, target), new_after_release, cohort, censor['resume'])
        volume_comparison.append(dict(target_pl=target, full=full_obs, resume=resume_obs))

    endpoints = {}
    for arm, rows in arms.items():
        endpoint = _observation(rows[-1], events[arm], cohort, censor[arm])
        endpoints[arm] = dict(endpoint, right_censored=sorted(cohort - events[arm].keys()),
                              exterior_at_endpoint_without_confirmed_exit=sorted(
                                  set(endpoint['outside']) - events[arm].keys()))

    median_volume_shift = median([p['resume_minus_full_pl'] for p in paired.values()]) if paired else None
    median_age_shift = median([p['shifted_resume_minus_full_t'] for p in paired.values()]) if paired else None
    return dict(cohort=sorted(cohort), branch_t=branch_t, release_t=release_t, hold_duration=delay,
                persistence=persistence, similarity_pl=similarity_pl, events=events,
                hold=dict(confirmed_before_or_at_release=confirmation_in_hold,
                          onset_in_hold_confirmed_after_release=carried_through_release,
                          outside_at_release=sorted(a for a, inside in _position(release).items()
                                                    if a in cohort and not inside)),
                new_after_release=new_after_release, endpoints=endpoints,
                common_age=dict(end_ref_t=common_end, last_scorable_ref_t=common_censor,
                                last_scorable_resume_t=common_censor + delay,
                                fill_exits=sorted(common_full), resume_exits=sorted(common_resume),
                                fill_only=sorted(common_full.keys() - common_resume.keys()),
                                resume_only=sorted(common_resume.keys() - common_full.keys()),
                                fill_right_censored=sorted(cohort - common_full.keys()),
                                resume_right_censored=sorted(cohort - common_resume.keys() - started_in_hold.keys()),
                                fill_at_end=_observation(_at(arms['full'], common_end), events['full'], cohort, censor['full']),
                                resume_at_end=_observation(_at(arms['resume'], common_end + delay), new_after_release,
                                                           cohort, censor['resume'])),
                matched_volume=volume_comparison, paired=paired,
                same_lineage_and_volume=sorted(a for a, p in paired.items() if p['similar_volume']),
                median_signed_volume_shift_pl=median_volume_shift, median_shifted_age_difference=median_age_shift)
