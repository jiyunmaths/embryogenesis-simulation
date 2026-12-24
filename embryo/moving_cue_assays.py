"""Saved-data readouts for a finite cue during a single 32-to-64 division wave.

Family means retain all 32 entry families. Profile labels describe a finite
window; neither label persistence nor a small range proves a steady identity.
"""
import numpy as np
from scipy.stats import wasserstein_distance
from .regulation import RegulatoryNetwork

FAMILIES = tuple(format(i, '05b') for i in range(32))
THRESHOLDS = ('0.15/0.85', '0.2/0.8', '0.25/0.75')


def _row(row):
    addresses = list(row['addresses']); v = np.asarray(row['volumes'], float)
    a = np.asarray(row['paths']['2']['amounts'], float)[0]
    y = np.asarray(row['paths']['2']['concentrations'], float)[0]
    if (len(set(addresses)) != len(addresses) or len(set(row['ids'])) != len(addresses)
            or len(row['ids']) != len(addresses) or v.shape != (len(addresses),)
            or a.shape != (3, len(v)) or y.shape != a.shape
            or any(len(s) not in (5, 6) or set(s)-{'0', '1'} for s in addresses)
            or not all(np.isfinite(z).all() and np.all(z > 0) for z in (v, a, y))):
        raise ValueError('Positive complete amounts, volumes and unique living lineage addresses required')
    for family in FAMILIES:
        living = {s for s in addresses if s[:5] == family}
        if living not in ({family}, {family+'0', family+'1'}):
            raise ValueError('Each entry family must contain its mother or both daughters')
    eta = a[2]/y[2]/v
    if not np.allclose(a[:2]/v, y[:2], rtol=1e-12, atol=0) or not np.allclose(eta, eta[0], rtol=1e-12, atol=0):
        raise ValueError('Saved concentrations and compartment capacities disagree')
    return addresses, v, a, y, float(eta[0])


def family_values(row):
    """Return N/G/F concentration means, shape (3,32), sorted by entry address."""
    addresses, v, a, _, eta = _row(row)
    return np.stack([a[:, [s[:5] == f for s in addresses]].sum(1) /
                     (v[[s[:5] == f for s in addresses]].sum()*np.array([1., 1., eta]))
                     for f in FAMILIES], axis=1)


def _histories(first, second):
    expected = 24.+np.arange(81)*.075
    for h in (first, second):
        if len(h) != len(expected) or not np.allclose([r['time'] for r in h], expected, rtol=0, atol=1e-12):
            raise ValueError('Complete aligned observations at 24 + 0.075 k through 30 required')
        for row in h:
            _row(row)


def _classifier(chemistry):
    model = RegulatoryNetwork(np.eye(1), **{k: chemistry[k] for k in ('alpha', 'K', 'tau_g', 'tau_f')})
    gstar = model.uniform()[1]; scale = model.alpha/(1+(2*model.K)**-4)
    def labels(y):
        return np.array([np.where((y[0] > hi*scale) & (y[1] < gstar), 1,
                         np.where((y[0] < lo*scale) & (y[1] > gstar), -1, 0))
                         for lo, hi in ((.15, .85), (.2, .8), (.25, .75))])
    return labels


def compare(cue_history, sham_history, source_row, chemistry):
    """High-cue-positive family responses and conservative descendant readouts."""
    _histories(cue_history, sham_history); classify = _classifier(chemistry)
    addresses, _, _, source, _ = _row(source_row)
    if source_row['time'] != 24. or set(addresses) != set(FAMILIES):
        raise ValueError('The declared quiet 32-mother t=24 source is required')
    labels = classify(source)
    if not np.all(labels == labels[0]) or np.any(labels == 0) or np.sum(labels[0] == 1) != 16:
        raise ValueError('Source must contain unanimous 16/16 resolved profiles')
    targets = sorted(a for a, label in zip(addresses, labels[0]) if label == 1)
    for row in (source_row, *cue_history, *sham_history):
        if not np.isclose(_row(row)[4], chemistry['eta'], rtol=1e-12, atol=0):
            raise ValueError('Ligand capacity differs from declared eta')
    values = np.array([family_values(r) for r in cue_history])
    native = np.array([family_values(r) for r in sham_history])
    scores = (-np.log(values[:, 0]/native[:, 0])+np.log(values[:, 1]/native[:, 1]))/np.sqrt(2)
    late = np.array([29.-1e-12 <= r['time'] <= 30.+1e-12 for r in cue_history])
    ranges = np.ptp(np.log(values[late, :2]), axis=0)
    native_ranges = np.ptp(np.log(native[late, :2]), axis=0)
    cue_end = cue_history[40]; descendants = []
    for address in cue_history[-1]['addresses']:
        if address[:5] not in targets:
            continue
        ancestor = next((s for s in cue_end['addresses'] if address.startswith(s)), None)
        late_y = []; missing = 0
        for a, b in zip(np.array(cue_history, object)[late], np.array(sham_history, object)[late]):
            if address in a['addresses'] and address in b['addresses']:
                late_y.append(_row(a)[3][:, a['addresses'].index(address)])
            else:
                missing += 1
        end_label = classify(_row(cue_end)[3][:, cue_end['addresses'].index(ancestor)][:, None]) if ancestor else None
        current = classify(np.array(late_y).T) if late_y else None
        variation = float(np.ptp(np.log(np.array(late_y)[:, :2]), axis=0).max()) if late_y else None
        course = ('unmatched' if current is None or missing else 'switched' if np.all(end_label == -1) and np.all(current == -1)
                  else 'returned' if np.all(current == 1) else 'mixed_intermediate')
        descendants.append(dict(address=address, id=cue_history[-1]['ids'][cue_history[-1]['addresses'].index(address)],
            cue_end_address=ancestor, cue_end_switched=bool(end_label is not None and np.all(end_label == -1)), profile_course=course,
            missing_late_homologues=missing, late_log_NG_range=variation,
            response_unfinished=bool(missing or variation is None or variation > .01)))
    return dict(families=list(FAMILIES), targets=targets, directional_sign='G-high positive',
        cue_end_scores=scores[40].tolist(), late_mean_scores=scores[late].mean(0).tolist(),
        target_cue_end_scores=scores[40, [FAMILIES.index(a) for a in targets]].tolist(),
        target_late_mean_scores=scores[late][:, [FAMILIES.index(a) for a in targets]].mean(0).tolist(),
        late_family_log_NG_ranges=ranges.tolist(), late_sham_family_log_NG_ranges=native_ranges.tolist(),
        late_directional_score_ranges=np.ptp(scores[late], axis=0).tolist(),
        late_sample_times=[r['time'] for r, keep in zip(cue_history, late) if keep],
        descendants=descendants, steady_state_established=False, biological_identity_established=False)


def clock_pair(first, second, limits):
    """Aggregate clock gates plus separate full-homologue qualification."""
    _histories(first, second)
    errors = dict.fromkeys(('chemical_distribution_log', 'contrast_absolute', 'relative_axis', 'relative_total_volume',
        'relative_whole_amount', 'mean_polarity', 'relative_spectrum', 'cell_count_difference', 'unmatched_observations'), 0.)
    homologous = 0.; disagreements = 0; unmatched = []
    for a, b in zip(first, second):
        aa, va, qa, x, _ = _row(a); ab, vb, qb, y, _ = _row(b)
        for row in (a, b):
            if (not np.isfinite(row['axis_ratio']) or row['axis_ratio'] <= 0
                    or np.asarray(row['polarity']).shape != (len(row['ids']), 3)
                    or np.asarray(row['transport_spectrum']).shape != (len(row['ids']),)
                    or not all(np.isfinite(row[k]).all() for k in ('polarity', 'transport_spectrum'))
                    or any(len(row['profiles'][t]) != len(row['ids']) or not set(row['profiles'][t]) <= {-1, 0, 1} for t in THRESHOLDS)):
                raise ValueError('Finite aligned physical fields and all three profile thresholds required')
        vals = dict(chemical_distribution_log=max(wasserstein_distance(np.log(u), np.log(v)) for u, v in zip(x, y)),
            contrast_absolute=abs(np.log(x[0]).std()-np.log(y[0]).std()), relative_axis=abs(a['axis_ratio']/b['axis_ratio']-1),
            relative_total_volume=abs(va.sum()/vb.sum()-1), relative_whole_amount=float(abs(qa.sum(1)/qb.sum(1)-1).max()),
            mean_polarity=float(abs(np.mean(a['polarity'], axis=0)-np.mean(b['polarity'], axis=0)).max()),
            cell_count_difference=abs(len(aa)-len(ab)))
        if len(aa) == len(ab):
            ea, eb = np.array(a['transport_spectrum']), np.array(b['transport_spectrum'])
            vals['relative_spectrum'] = float(abs(ea-eb).max()/max(1e-12, abs(eb).max()))
        if set(aa) != set(ab):
            errors['unmatched_observations'] += 1; unmatched.append(dict(time=a['time'], first=sorted(set(aa)-set(ab)), second=sorted(set(ab)-set(aa))))
        for key, value in vals.items():
            errors[key] = max(errors[key], value)
        common = sorted(set(aa) & set(ab)); ia = [aa.index(s) for s in common]; ib = [ab.index(s) for s in common]
        if common:
            homologous = max(homologous, float(abs(np.log(x[:, ia]/y[:, ib])).max()))
            for threshold in THRESHOLDS:
                disagreements += int(np.count_nonzero(np.asarray(a['profiles'][threshold])[ia] != np.asarray(b['profiles'][threshold])[ib]))
    checks = {k: v <= limits[k] if k in ('unmatched_observations', 'cell_count_difference') else v < limits[k] for k, v in errors.items()}
    return dict(passed=all(checks.values()), checks=checks, errors=errors, homologous_log=homologous,
        profile_disagreements=disagreements, unmatched=unmatched, cellwise_profile_agreement=disagreements == 0,
        cell_specific_claims_qualified=bool(homologous < .01 and disagreements == 0 and not unmatched))
