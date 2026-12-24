"""Registered calibration-only observation scorecard; no fitted model outputs.

Only the pinned prepared calibration export is opened. Marker classes are author
labels, not an independently calibrated latent-concentration observation law.
The proposed model comparison stays blocked until that law is established.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import time

import numpy as np
from scipy.stats import rankdata

REPO = Path(__file__).resolve().parents[2]
PROTOCOL = REPO/'docs/coexpression_observation_protocol.json'
CALIBRATION = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/prepared/calibration_cells.json')
CLASSES = ('EPI', 'PRE', 'DP', 'DN')


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def write_new(path, value):
    with Path(path).open('x') as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write('\n')


def load_protocol():
    cfg = json.loads(PROTOCOL.read_text())
    if cfg['protocol_version'] != 'coexpression-observation-v1':
        raise ValueError('Unexpected observation protocol')
    if Path(cfg['input']['path']).resolve() != CALIBRATION.resolve():
        raise ValueError('Only the prepared calibration export is allowed')
    if tuple(cfg['input']['classes']) != CLASSES:
        raise ValueError('The four declared classes are required')
    if cfg['toy_sensitivity']['draws'] > cfg['execution']['maximum_toy_draws']:
        raise ValueError('Toy budget exceeded')
    if cfg['future_model_comparison']['model_predictions_scored_now'] is not False:
        raise ValueError('Model scoring requires a separate measurement registration')
    return cfg


def marker_values(rows, cfg):
    names = cfg['input']
    x = np.asarray([[float(r[names['N_channel']]), float(r[names['G_channel']])] for r in rows], dtype=float)
    if not rows:
        return np.empty((0, 2))
    if not np.isfinite(x).all():
        raise ValueError('Nonfinite marker channels')
    return x


def collapsed_ranks(x, tolerance):
    if tolerance == 0:
        return rankdata(x, method='average')
    order = np.argsort(x, kind='stable')
    ranks = np.empty(len(x), dtype=float)
    start = 0
    while start < len(x):
        stop = start+1
        while stop < len(x) and x[order[stop]]-x[order[start]] <= tolerance:
            stop += 1
        ranks[order[start:stop]] = (start+1+stop)/2
        start = stop
    return ranks


def rank_correlation(x, tolerance=0.):
    if len(x) < 2:
        return None
    ranks = np.column_stack([collapsed_ranks(x[:, j], tolerance) for j in range(2)])
    centered = ranks-ranks.mean(axis=0)
    denominator = np.linalg.norm(centered[:, 0])*np.linalg.norm(centered[:, 1])
    return None if denominator == 0 else float(np.clip(centered[:, 0]@centered[:, 1]/denominator, -1., 1.))


def rank_diagnostic(x, cfg):
    policy = cfg['rank_diagnostics']
    ranges = np.ptp(x, axis=0) if len(x) else np.zeros(2)
    rhos = [rank_correlation(x, t) for t in policy['tie_tolerances_processed_log_units']]
    reasons = []
    if len(x) < policy['minimum_cells']:
        reasons.append('fewer_than_five_cells')
    if np.any(ranges <= policy['minimum_channel_range']):
        reasons.append('constant_or_insufficient_channel_range')
    if any(v is None for v in rhos):
        reasons.append('undefined_raw_or_tied_rank')
    shift = None if any(v is None for v in rhos) else max(abs(v-rhos[0]) for v in rhos)
    if shift is not None and shift > policy['maximum_tie_rho_shift']:
        reasons.append('near_tie_rank_sensitivity')
    return dict(cells=len(x), channel_ranges=ranges.tolist(), raw_rho=rhos[0],
        tied_rhos=rhos, maximum_tie_shift=shift, eligible=not reasons, reasons=reasons)


def covariance_decomposition(x, labels):
    """Exact covariance identity using original global ranks, not subset ranks."""
    if len(x) < 2:
        return None
    ranks = np.column_stack([rankdata(x[:, j], method='average') for j in range(2)])
    center = ranks.mean(axis=0)
    sdproduct = np.sqrt(np.mean((ranks[:, 0]-center[0])**2)*np.mean((ranks[:, 1]-center[1])**2))
    if sdproduct == 0:
        return None
    within = between = 0.
    for label in CLASSES:
        subset = ranks[np.asarray(labels) == label]
        if not len(subset):
            continue
        mean = subset.mean(axis=0)
        within += np.sum((subset[:, 0]-mean[0])*(subset[:, 1]-mean[1]))/len(ranks)
        between += len(subset)/len(ranks)*(mean[0]-center[0])*(mean[1]-center[1])
    total = float(np.mean((ranks[:, 0]-center[0])*(ranks[:, 1]-center[1]))/sdproduct)
    within, between = float(within/sdproduct), float(between/sdproduct)
    error = abs(total-within-between)
    if error > 1e-12:
        raise ArithmeticError('Rank covariance decomposition failed')
    return dict(rho=total, within_class_component=within, between_class_component=between, closure_error=error)


def validate_rows(rows, cfg, expected_counts=True):
    p = cfg['input']
    if not isinstance(rows, list) or len(rows) > cfg['execution']['maximum_input_rows']:
        raise ValueError('Invalid or oversized calibration export')
    if any(r['Experiment'] not in p['allowed_experiments'] or r['Regime'] not in p['allowed_regimes'] for r in rows):
        raise ValueError('Noncalibration experiment or regime')
    selected = [r for r in rows if r[p['icm_field']] == p['icm_value']]
    for r in selected:
        expected_arms = [p['starting_arm']] if r[p['point_field']] == p['starting_point'] else p['endpoint_arms']
        if r[p['point_field']] not in (p['starting_point'], p['endpoint']) or r['Treatment'] not in expected_arms:
            raise ValueError('Point/arm does not match calibration protocol')
        if r[p['class_field']] not in CLASSES:
            raise ValueError('Unknown author class')
    marker_values(selected, cfg)
    if expected_counts:
        for point, prefix in [(p['starting_point'], 'starting'), (p['endpoint'], 'endpoint')]:
            subset = [r for r in selected if r[p['point_field']] == point]
            if len(subset) != p[f'expected_{prefix}_icm_rows'] or len({r['Embryo_ID'] for r in subset}) != p[f'expected_{prefix}_embryos']:
                raise ValueError('Calibration cohort size changed')
        if {r['Experiment'] for r in selected} != set(p['allowed_experiments']):
            raise ValueError('Missing calibration litter')
    return selected


def deduplicate(rows):
    seen = {}
    for row in rows:
        key = (row['Embryo_ID'], row['Cell_ID'])
        if key in seen and row != seen[key]:
            raise ValueError('Conflicting duplicate cell record')
        seen.setdefault(key, row)
    return list(seen.values())


def aggregate_ranks(records):
    eligible = [r['raw_rho'] for r in records if r['eligible']]
    complete = bool(records) and len(eligible) == len(records)
    return dict(total_embryos=len(records), eligible_embryos=len(eligible), all_eligible=complete,
        eligible_mean_rho=float(np.mean(eligible)) if eligible else None,
        complete_mean_rho=float(np.mean(eligible)) if complete else None)


def summarize(selected, cfg):
    p = cfg['input']
    grouped = defaultdict(list)
    for row in selected:
        grouped[row['Embryo_ID']].append(row)
    embryos = []
    for embryo, rows in sorted(grouped.items()):
        keys = ('Experiment', 'Treatment', p['point_field'])
        if any(any(r[k] != rows[0][k] for k in keys) for r in rows):
            raise ValueError('Inconsistent embryo metadata')
        counts = Counter(r[p['class_field']] for r in rows)
        fractions = {c: counts[c]/len(rows) for c in CLASSES}
        if abs(sum(fractions.values())-1.) > 1e-12:
            raise ArithmeticError('Class fractions do not sum to one')
        x = marker_values(rows, cfg)
        embryos.append(dict(embryo=embryo, experiment=rows[0]['Experiment'], arm=rows[0]['Treatment'],
            point=rows[0][p['point_field']], cells=len(rows), counts={c: counts[c] for c in CLASSES}, fractions=fractions,
            all_icm_rank=rank_diagnostic(x, cfg), within_class_rank={c: rank_diagnostic(marker_values([r for r in rows if r[p['class_field']] == c], cfg), cfg) for c in CLASSES},
            rank_covariance_decomposition=covariance_decomposition(x, [r[p['class_field']] for r in rows])))
    groups = defaultdict(list)
    for embryo in embryos:
        groups[embryo['experiment'], embryo['point'], embryo['arm']].append(embryo)
    litters = []
    for (experiment, point, arm), group in sorted(groups.items()):
        decomp = [e['rank_covariance_decomposition'] for e in group]
        litters.append(dict(experiment=experiment, point=point, arm=arm, embryos=len(group), cells=sum(e['cells'] for e in group),
            fractions={c: float(np.mean([e['fractions'][c] for e in group])) for c in CLASSES},
            all_icm_rank=aggregate_ranks([e['all_icm_rank'] for e in group]),
            within_class_rank={c: aggregate_ranks([e['within_class_rank'][c] for e in group]) for c in CLASSES},
            rank_covariance_decomposition={k: float(np.mean([d[k] for d in decomp])) for k in decomp[0]} if all(d is not None for d in decomp) else None))
    cohorts = []
    for point, arm in sorted({(r['point'], r['arm']) for r in litters}):
        group = [r for r in litters if r['point'] == point and r['arm'] == arm]
        cells = [r for r in selected if r[p['point_field']] == point and r['Treatment'] == arm]
        counts = Counter(r[p['class_field']] for r in cells)
        cohorts.append(dict(point=point, arm=arm, litters=len(group), embryos=sum(r['embryos'] for r in group), cells=len(cells),
            equal_litter_mean_fractions={c: float(np.mean([r['fractions'][c] for r in group])) for c in CLASSES},
            published_row_counts={c: counts[c] for c in CLASSES}, pooled_fractions_diagnostic_only={c: counts[c]/len(cells) for c in CLASSES}))
    responses = []
    for experiment in sorted({r['experiment'] for r in litters}):
        arms = {r['arm']: r for r in litters if r['experiment'] == experiment and r['point'] == p['endpoint']}
        if set(arms) == set(p['endpoint_arms']):
            control, treated = (arms[a] for a in p['endpoint_arms'])
            responses.append(dict(experiment=experiment, class_fraction_treated_minus_control={c: treated['fractions'][c]-control['fractions'][c] for c in CLASSES}))
    return dict(embryos=embryos, litters=litters, cohorts=cohorts, endpoint_treatment_responses=responses)


def toy_sensitivity(cfg):
    p = cfg['toy_sensitivity']
    sizes = p['class_sizes']
    n = np.concatenate([center+np.arange(size)*p['N_within_class_increment'] for center, size in zip(p['N_centers'], sizes)])
    g = p['curve_K']*(p['curve_alpha']/n-1)**.25/np.sqrt(1+n*n)
    rng = np.random.default_rng(p['seed'])
    unit = rng.uniform(-1., 1., (p['draws'], len(n), 2))
    results = []
    for halfwidths in p['independent_uniform_halfwidths_N_G']:
        correlations = []
        for noise in unit*np.asarray(halfwidths):
            x = np.column_stack((n, g))+noise
            correlations.append([rank_correlation(x), rank_correlation(x[:sizes[0]]), rank_correlation(x[sizes[0]:])])
        results.append(dict(independent_uniform_halfwidths_N_G=halfwidths, draws=p['draws'],
            mean_rhos=dict(zip(('all_cells', 'class_1', 'class_2'), np.mean(correlations, axis=0).tolist()))))
    analytic = []
    for total in p['analytic_block_sizes']:
        for fraction in p['analytic_block_fractions']:
            first = round(total*fraction)
            analytic.append(dict(total=total, first_class_cells=first, expected_rho=-3*first*(total-first)/(total*total-1)))
    return dict(observation_noise_identified=False, amplitudes_fitted=False, latent_rho=rank_correlation(np.column_stack((n, g))),
        declared_toy_cases=results, analytic_random_within_block_order=analytic,
        exact_two_state_tied_rho=-1., warning='These amplitudes are arbitrary, declared illustrations; they are not inferred technical noise or evidence of a realistic observation model.')


def run(output):
    cfg = load_protocol()
    if digest(CALIBRATION) != cfg['input']['required_sha256']:
        raise ValueError('Prepared calibration file changed')
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    sources = [Path(__file__).resolve(), PROTOCOL, REPO/'docs/coexpression_observation.md', REPO/'tests/test_coexpression_observation.py', CALIBRATION]
    pins = {str(p): digest(p) for p in sources}
    registration = dict(protocol_version=cfg['protocol_version'], registered_utc=datetime.now(timezone.utc).isoformat(),
        registered_before_scoring=True, prior_exploratory_same_cohort_acknowledged=True, source_and_input_sha256=pins,
        protocol=cfg, late_outcomes_opened=False, reserved_reporter_outcomes_opened=False, new_fits=0, new_dynamics=0)
    write_new(output/'registration.json', registration)
    began = time.monotonic()
    try:
        selected = validate_rows(json.loads(CALIBRATION.read_text()), cfg)
        unique = deduplicate(selected)
        primary = summarize(selected, cfg)
        sensitivity = summarize(unique, cfg)
        toy = toy_sensitivity(cfg)
        if pins != {p: digest(p) for p in pins}:
            raise ValueError('Source/input changed during diagnostic')
        result = dict(analysis_complete=True, method='calibration-only-observation-diagnostic',
            scientific_model_comparison_status='blocked_measurement_map', model_predictions_scored=False,
            experimental_litters=4, new_simulated_histories=0, primary_as_published=primary,
            exactly_duplicated_icm_rows_removed_in_sensitivity=len(selected)-len(unique), deduplicated_sensitivity=sensitivity,
            toy_sensitivity=toy, source_and_input_sha256=pins, inputs_unchanged=True,
            historical_rank_acceptance_decisions_unchanged=True, mapping_identified=False, technical_noise_identified=False,
            preregistered_future_comparison=cfg['future_model_comparison'], limits=cfg['limits'],
            late_outcomes_opened=False, reserved_reporter_outcomes_opened=False, new_fits=0, new_roots=0, new_dynamics=0,
            wall_seconds=time.monotonic()-began)
        write_new(output/'result.json', result)
        return result
    except BaseException as error:
        write_new(output/'failure.json', dict(analysis_complete=False, error=f'{type(error).__name__}: {error}', no_automatic_retry=True))
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--execute', action='store_true')
    args = parser.parse_args()
    if not args.execute:
        print(json.dumps(dict(protocol=str(PROTOCOL), output=str(args.output),
            model_comparison='blocked_measurement_map', new_fits=0, new_dynamics=0)))
        return
    result = run(args.output)
    print(json.dumps(dict(analysis_complete=result['analysis_complete'],
        scientific_model_comparison_status=result['scientific_model_comparison_status'], output=str(args.output))))


if __name__ == '__main__':
    main()
