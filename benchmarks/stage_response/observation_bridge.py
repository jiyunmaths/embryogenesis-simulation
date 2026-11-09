"""Early starting-sample measurement test; no endpoint fitting or late scoring."""
import argparse
from collections import defaultdict
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import sys
import time

import numpy as np
from scipy.special import expit, logit

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO))
from embryo.regulation import RegulatoryNetwork

BASE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
INPUT = BASE / 'prepared'
PARAMETERS = dict(alpha=10., K=.9, tau_g=.1, tau_f=.1)
WIDTHS = [.25, .5, 1.]
LIMITS = dict(max_litter_fraction_error=.10, min_balanced_accuracy=.80)


def read(path):
    return json.loads(Path(path).read_text())


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_new(path, value):
    with Path(path).open('x') as f:
        json.dump(value, f, indent=2, allow_nan=False)
        f.write('\n')


def load_starts():
    prep = read(INPUT / 'preparation.json')
    if prep['protocol_sha256'] != digest(HERE / 'protocol.json'):
        raise ValueError('Original benchmark protocol changed')
    for name in ['calibration_cells.json', 'split.json']:
        if digest(INPUT / name) != prep['artifacts'][name]:
            raise ValueError('Prepared calibration input changed')
    records = [r for r in read(INPUT / 'split.json')['records'] if r['split'] == 'calibration']
    experiments = sorted({r['Experiment'] for r in records})
    if len(experiments) != 4 or len({r['collection_date'] for r in records}) != 4:
        raise ValueError('Expected four independent early collection dates')
    rows = [r for r in read(INPUT / 'calibration_cells.json')
            if r['Xpoint'] == 'sp' and r['TE_ICM'] == 'ICM']
    if {r['Experiment'] for r in rows} != set(experiments):
        raise ValueError('Starting samples do not match calibration litters')
    if len(rows) != 190 or len({r['Embryo_ID'] for r in rows}) != 9:
        raise ValueError('Unexpected starting cohort size')
    ids = [(r['Embryo_ID'], r['Cell_ID']) for r in rows]
    if len(set(ids)) != len(ids):
        raise ValueError('Duplicate starting cell ID')
    if any(r['Identity.km'] not in {'EPI', 'PRE', 'DP', 'DN'} for r in rows):
        raise ValueError('Missing author class; no manual-label fallback')
    return rows, experiments, {e: sorted({r['Regime'] for r in records if r['Experiment'] == e}) for e in experiments}


def arrays(rows):
    x = np.array([[float(r['CH5.ebLogCor']), float(r['CH4.ebLogCor'])] for r in rows])
    if not np.all(np.isfinite(x)):
        raise ValueError('Nonfinite measurement')
    y = np.array([r['Identity.km'] == 'EPI' for r in rows])
    return x, y


def nested_weights(rows):
    counts = defaultdict(lambda: defaultdict(int))
    for r in rows:
        counts[r['Experiment']][r['Embryo_ID']] += 1
    return np.array([1 / (len(counts) * len(counts[r['Experiment']]) *
                          counts[r['Experiment']][r['Embryo_ID']]) for r in rows])


def candidates(values):
    unique = np.unique(values)
    span = np.ptp(unique)
    if span <= 0:
        raise ValueError('Constant marker channel')
    return np.r_[unique[0] - span / 2, unique[:-1] + np.diff(unique) / 2, unique[-1] + span / 2]


def raw_class(x, thresholds):
    return (x[:, 0] > thresholds[0]) & (x[:, 1] < thresholds[1])


def fit(rows):
    x, y = arrays(rows)
    w = nested_weights(rows)
    positive = float(w[y].sum())
    if not 0 < positive < 1:
        raise ValueError('Both measurement classes required')
    balanced = w / np.where(y, 2 * positive, 2 * (1 - positive))
    tn, tg = candidates(x[:, 0]), candidates(x[:, 1])
    n_ok, g_ok = x[:, 0, None] > tn, x[:, 1, None] < tg
    # Sum the misclassification weights for every possible rectangle exactly.
    losses = np.empty((len(tn), len(tg)))
    for i in range(len(tn)):
        losses[i] = balanced @ ((n_ok[:, i, None] & g_ok) != y[:, None])
    near = np.argwhere(np.isclose(losses, losses.min(), atol=1e-13, rtol=0))
    margins_n = np.min(abs(x[:, 0, None] - tn), axis=0) / np.ptp(x[:, 0])
    margins_g = np.min(abs(x[:, 1, None] - tg), axis=0) / np.ptp(x[:, 1])
    best = min(near, key=lambda ij: (-min(margins_n[ij[0]], margins_g[ij[1]]), tn[ij[0]], tg[ij[1]]))
    thresholds = [float(tn[best[0]]), float(tg[best[1]])]
    iqr = np.subtract(*np.quantile(x, [.75, .25], axis=0))
    if np.any(iqr <= 0):
        raise ValueError('Zero training IQR')
    return dict(thresholds=thresholds, iqr=iqr.tolist(), balanced_training_error=float(losses[tuple(best)]),
                candidate_count=int(losses.size), equal_minima=int(len(near)),
                training_litters=sorted({r['Experiment'] for r in rows}),
                training_mean_fraction=positive)


def model_cuts():
    model = RegulatoryNetwork(np.eye(1), **PARAMETERS)
    return np.array([.8 * model.alpha / (1 + (2 * model.K)**-4), model.uniform()[1]])


def bounded_states(x, bridge, factors):
    alpha = PARAMETERS['alpha']
    widths = np.array(bridge['iqr']) * factors
    if np.any(widths <= 0):
        raise ValueError('Positive mapping widths required')
    return alpha * expit(logit(model_cuts() / alpha) + (x - bridge['thresholds']) / widths)


def model_class(states):
    # Independent existing project classifier, including its strict inequalities.
    model = RegulatoryNetwork(np.eye(len(states)), **PARAMETERS)
    state = np.r_[states[:, 0], states[:, 1], np.full(len(states), states[:, 0].mean())]
    return model.classify(state) == 1


def metrics(rows, predicted):
    _, y = arrays(rows)
    predicted = np.asarray(predicted, bool)
    w = nested_weights(rows)
    sens = float(w[y & predicted].sum() / w[y].sum()) if y.any() else None
    spec = float(w[~y & ~predicted].sum() / w[~y].sum()) if (~y).any() else None
    by = defaultdict(list)
    for i, r in enumerate(rows):
        by[(r['Experiment'], r['Embryo_ID'])].append(i)
    embryos = []
    for (e, embryo), inds in sorted(by.items()):
        obs, pred = float(y[inds].mean()), float(predicted[inds].mean())
        embryos.append(dict(experiment=e, embryo=embryo, n=len(inds), observed=obs, predicted=pred, error=pred-obs))
    litters = []
    for e in sorted({r['Experiment'] for r in rows}):
        rr = [r for r in embryos if r['experiment'] == e]
        obs, pred = np.mean([r['observed'] for r in rr]), np.mean([r['predicted'] for r in rr])
        litters.append(dict(experiment=e, observed=float(obs), predicted=float(pred), error=float(pred-obs)))
    return dict(sensitivity=sens, specificity=spec,
                balanced_accuracy=None if sens is None or spec is None else (sens+spec)/2,
                weighted_accuracy=float(w[y == predicted].sum()), embryos=embryos, litters=litters,
                confusion_counts={name: int(np.sum(mask)) for name, mask in
                    [('TP', y & predicted), ('FN', y & ~predicted), ('TN', ~y & ~predicted), ('FP', ~y & predicted)]})


def evaluate(rows, bridge):
    x, _ = arrays(rows)
    predicted = raw_class(x, bridge['thresholds'])
    maps, states_all = [], []
    for n_factor in WIDTHS:
        for g_factor in WIDTHS:
            state = bounded_states(x, bridge, [n_factor, g_factor])
            states_all.append(state)
            maps.append(dict(width_factors=[n_factor, g_factor],
                             min_NG=state.min(0).tolist(), max_NG=state.max(0).tolist(),
                             bounded=bool(np.all(np.isfinite(state)) and np.all(state >= 0) and
                                          np.all(state <= PARAMETERS['alpha'])),
                             matches_raw_classes=bool(np.array_equal(predicted, model_class(state)))))
    spread = np.ptp(states_all, axis=0)
    return dict(metrics=metrics(rows, predicted), mappings=maps,
                concentration_range_across_widths=dict(median_NG=np.median(spread, axis=0).tolist(),
                                                       max_NG=spread.max(0).tolist()),
                cells=[dict(experiment=r['Experiment'], embryo=r['Embryo_ID'], cell_id=r['Cell_ID'],
                            author_class=r['Identity.km'], predicted_EPI=bool(p)) for r, p in zip(rows, predicted)])


def run(root):
    start = time.monotonic()
    root.mkdir(parents=True, exist_ok=True)
    files = [HERE/'OBSERVATION_BRIDGE.md', Path(__file__), REPO/'embryo/regulation.py',
             REPO/'tests/test_observation_bridge.py', HERE/'protocol.json',
             INPUT/'preparation.json', INPUT/'calibration_cells.json', INPUT/'split.json']
    pins = {str(p): digest(p) for p in files}
    write_new(root/'registration.json', dict(registered_utc=datetime.now(timezone.utc).isoformat(),
              source_hashes=pins, parameters=PARAMETERS, width_factors=WIDTHS, limits=LIMITS,
              endpoint_fitting=False, late_evaluation_allowed=False))
    rows, experiments, regimes = load_starts()
    full_bridge = fit(rows)
    full = dict(bridge=full_bridge, evaluation=evaluate(rows, full_bridge))
    folds, oof = [], []
    for omitted in experiments:
        train = [r for r in rows if r['Experiment'] != omitted]
        test = [r for r in rows if r['Experiment'] == omitted]
        bridge = fit(train)
        evaluation = evaluate(test, bridge)
        baseline_error = bridge['training_mean_fraction'] - evaluation['metrics']['litters'][0]['observed']
        folds.append(dict(omitted=omitted, regimes=regimes[omitted], bridge=bridge, evaluation=evaluation,
                          constant_fraction_error=baseline_error))
        oof.extend(evaluation['cells'])
    by_id = {(r['embryo'], r['cell_id']): r['predicted_EPI'] for r in oof}
    aggregate = metrics(rows, [by_id[(r['Embryo_ID'], r['Cell_ID'])] for r in rows])
    synthetic = bool(model_class(np.array([[10., 0.]]))[0] and not model_class(np.array([[0., 10.]]))[0])
    bounded = all(m['bounded'] and m['matches_raw_classes'] for ev in
                  [full['evaluation']] + [f['evaluation'] for f in folds] for m in ev['mappings'])
    max_error = max(abs(r['error']) for r in aggregate['litters'])
    gates = dict(bounded_and_class_preserving=bounded, readout_zero_one=synthetic,
                 omitted_litter_fractions=max_error <= LIMITS['max_litter_fraction_error'],
                 out_of_fold_balanced_accuracy=aggregate['balanced_accuracy'] >= LIMITS['min_balanced_accuracy'])
    result = dict(status='complete', runtime_seconds=time.monotonic()-start,
                  cohort=dict(cells=len(rows), embryos=9, litters=4, collection_dates=4),
                  full_fit=full, folds=folds, out_of_fold=aggregate,
                  constant_non_EPI=metrics(rows, np.zeros(len(rows), bool)),
                  baseline_constant_fraction_MAE=float(np.mean([abs(f['constant_fraction_error']) for f in folds])),
                  out_of_fold_fraction_MAE=float(np.mean([abs(r['error']) for r in aggregate['litters']])),
                  max_omitted_litter_fraction_error=max_error, gates=gates, measurement_gate_pass=all(gates.values()),
                  absolute_concentrations_identified=False, cultured_endpoint_mapping_validated=False,
                  late_outcomes_opened=False, scientific_prediction_validated=False)
    if any(digest(p) != h for p, h in pins.items()):
        raise ValueError('Sources changed during fit')
    write_new(root/'result.json', result)
    write_new(root/'receipt.json', dict(result_sha256=digest(root/'result.json'),
              registration_sha256=digest(root/'registration.json'), source_hashes_unchanged=True))
    print(json.dumps({k: result[k] for k in ['status', 'runtime_seconds', 'gates', 'measurement_gate_pass',
          'max_omitted_litter_fraction_error', 'out_of_fold_fraction_MAE', 'baseline_constant_fraction_MAE']}, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=BASE/'observation-bridge-v1')
    run(parser.parse_args().output)
