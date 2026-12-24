"""Score retention of the original 32-cell inner lineages as cleavage continues."""

from itertools import product
from statistics import mean


PUMP_ONSET = 9.125
TIME_TOL = 1e-9


def _position(row):
    addresses = row['addresses']
    if len(set(addresses)) != len(addresses) or any(set(a) - {'0', '1'} for a in addresses):
        raise ValueError(f'Invalid binary addresses at t={row["t"]}')
    return {a: bit in (True, '1') for a, bit in zip(addresses, row['inner'], strict=True)}


def _identity(row):
    return {key: values if isinstance(values, dict) else dict(zip(row['addresses'], values, strict=True))
            for key in ('cls', 'labels', 'identity') if (values := row.get(key)) is not None}


def _prefix_match(control, arm, anchor_t):
    reference = [r for r in control if r['t'] <= anchor_t + TIME_TOL]
    candidate = [r for r in arm if r['t'] <= anchor_t + TIME_TOL]
    return len(reference) == len(candidate) and all(
        abs(a['t'] - b['t']) <= TIME_TOL and a['addresses'] == b['addresses']
        and _position(a) == _position(b) and abs(a['water_pl'] - b['water_pl']) <= 1e-4
        for a, b in zip(reference, candidate))


def _descendants(position, roots, previous, t):
    """Require exact prefix coverage and refinement at each saved division state."""
    root_length = len(roots[0])
    groups = {root: [] for root in roots}
    for address in position:
        if address[:root_length] not in groups or not any(address[:n] in previous for n in range(root_length, len(address) + 1)):
            raise ValueError(f'Unexpected descendant {address} at t={t}')
        groups[address[:root_length]].append(address)
    for root, leaves in groups.items():
        depth = max(map(len, leaves), default=root_length)
        if sum(1 << (depth - len(a)) for a in leaves) != 1 << (depth - root_length):
            raise ValueError(f'Incomplete or overlapping descendants of {root} at t={t}')
        if any(a[:n] in position for a in leaves for n in range(root_length, len(a))):
            raise ValueError(f'An ancestor and its descendant coexist at t={t}')
    return groups


def _trajectory(rows, roots, cohort, persistence):
    continuous = set(cohort)
    pending, confirmed = {}, {}
    history = []
    previous = set(roots)
    for row in rows:
        t = row['t']
        position = _position(row)
        groups = _descendants(position, roots, previous, t)
        previous = position
        identities = _identity(row)
        lineages = {}
        for ancestor in cohort:
            descendants = groups[ancestor]
            inside = [a for a in descendants if position[a]]
            if len(inside) == len(descendants):
                pending.pop(ancestor, None)
            else:
                continuous.discard(ancestor)
                if ancestor not in confirmed:
                    start = pending.setdefault(ancestor, dict(t=t, water_pl=row['water_pl'],
                                                               exposed=sorted(set(descendants) - set(inside))))
                    if t - start['t'] >= persistence - TIME_TOL:
                        confirmed[ancestor] = dict(start, confirmed_t=t)
            lineages[ancestor] = dict(descendants=descendants, inside=inside, fraction=len(inside) / len(descendants),
                                      identity={k: {a: x[a] for a in descendants} for k, x in identities.items()})
        history.append(dict(t=t, water_pl=row['water_pl'], share=row.get('share'), cavity=row.get('cavity'),
                            cells=len(position), reached_128=len(position) == 128,
                            inner_cells=sum(position.values()), inner_members=[a for a, v in position.items() if v],
                            all_inside=[a for a, x in lineages.items() if x['fraction'] == 1.],
                            any_inside=[a for a, x in lineages.items() if x['fraction'] > 0.],
                            mean_descendant_coverage=mean(x['fraction'] for x in lineages.values()) if lineages else None,
                            continuously_inside=sorted(continuous), sustained_exits=dict(confirmed),
                            pending_exposure=sorted(pending.keys() - confirmed.keys()), lineages=lineages))
    return history


def _bracket(rows, target):
    for i, row in enumerate(rows):
        if row['water_pl'] >= target:
            return (None if i == 0 else rows[i - 1], row)
    return None


def _match_volume(arms, target):
    brackets = {name: _bracket(rows, target) for name, rows in arms.items()}
    first = {name: b[1] if b else None for name, b in brackets.items()}
    if any(b is None for b in brackets.values()):
        return dict(target_pl=target, matched=False, reason='target_not_reached', first_crossing=first, arms=None)

    # A full-rate step is the observed local volume increment of the faster arms.
    tolerance = max((b[1]['water_pl'] - b[0]['water_pl'] for name, b in brackets.items()
                     if name in ('control', 'full') and b[0] is not None), default=0.)

    def acceptable(samples):
        volumes = [r['water_pl'] for r in samples]
        return max(volumes) - min(volumes) <= tolerance + TIME_TOL and all(
            abs(v - target) <= tolerance + TIME_TOL for v in volumes)

    samples = tuple(first.values())
    selection = 'first_crossing'
    if not acceptable(samples):
        candidates = [s for s in product(*(tuple(r for r in b if r is not None) for b in brackets.values()))
                      if acceptable(s)]
        if not candidates:
            return dict(target_pl=target, tolerance_pl=tolerance, matched=False, reason='volume_gap',
                        first_crossing=first, arms=None)
        samples = min(candidates, key=lambda group: (max(abs(r['water_pl'] - target) for r in group),
                                                     sum(abs(r['water_pl'] - target) for r in group)))
        selection = 'nearest_bracketing'
    selected = dict(zip(arms, samples, strict=True))
    volumes = [r['water_pl'] for r in samples]
    return dict(target_pl=target, tolerance_pl=tolerance, matched=True, selection=selection,
                max_volume_gap_pl=max(volumes) - min(volumes), arms=selected,
                both_128_at_target=all(selected[k]['reached_128'] for k in ('full', 'half')))


def score(control_rows, full_rows, half_rows, *, targets=(270., 330., 450.), persistence=1.):
    """Follow the original interior addresses across full- and half-rate filling."""
    if persistence <= 0 or any(target <= 0 for target in targets):
        raise ValueError('Positive duration and target volumes are required')
    raw = dict(control=control_rows, full=full_rows, half=half_rows)
    if any(not rows or any(a['t'] >= b['t'] for a, b in zip(rows, rows[1:])) for rows in raw.values()):
        raise ValueError('Each arm needs strictly increasing saved observations')
    anchor = next((r for r in control_rows if len(r['addresses']) == 32 and r['t'] <= PUMP_ONSET + TIME_TOL), None)
    if anchor is None or any(len(a) != 5 for a in anchor['addresses']):
        raise ValueError('The control lacks the original 32-cell sample at pump activation')
    roots = anchor['addresses']
    cohort = sorted(a for a, v in _position(anchor).items() if v)
    prefix = {a: _prefix_match(control_rows, raw[a], anchor['t']) for a in ('full', 'half')}
    result = dict(anchor_t=anchor['t'], anchor_water_pl=anchor['water_pl'], cohort=cohort, shared_prefix=prefix,
                  persistence=persistence, matched_volume=[], near_450=None, first_128=None, ever_128=None, endpoint=None)
    if not all(prefix.values()):
        return result
    arms = {a: _trajectory([r for r in rows if r['t'] >= anchor['t'] - TIME_TOL], roots, cohort, persistence)
            for a, rows in raw.items()}
    matched = [_match_volume(arms, target) for target in targets]
    near_450 = next((m for m in matched if m['target_pl'] == 450.), None)
    first_128 = {a: next((r for r in rows if r['reached_128']), None) for a, rows in arms.items()}
    result.update(matched_volume=matched, near_450=near_450 if near_450 and near_450['matched'] else None,
                  first_128=first_128, ever_128={a: r is not None for a, r in first_128.items()},
                  endpoint={a: rows[-1] for a, rows in arms.items()})
    return result
