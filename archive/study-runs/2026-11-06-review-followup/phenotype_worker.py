"""One frozen-source CPU panel; outputs preserve every numerical failure.

This worker never runs mechanics or reserves a GPU. It writes only beneath its
registered study root. The independent final assessor remains responsible for
source-clock acceptance and reconstruction from saved arrays.
"""
import argparse
from copy import deepcopy
import hashlib
from itertools import combinations
import json
import os
from pathlib import Path
import sys
import tempfile
import time
import traceback

import numpy as np
from scipy.integrate import trapezoid

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))
from embryo.phenotype_screen import MODES, VARIANTS, compare, equations, solve


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def native(value):
    if isinstance(value, dict):
        return {str(k): native(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [native(v) for v in value]
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    return value


def write(path, value):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode='w', dir=path.parent, prefix=path.name+'.', suffix='.tmp', delete=False) as stream:
        temporary = stream.name
        json.dump(native(value), stream, indent=2, allow_nan=False)
        stream.write('\n')
    os.replace(temporary, path)


def write_npz(path, arrays):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode='wb', dir=path.parent, prefix=path.name+'.', suffix='.tmp', delete=False) as stream:
        temporary = stream.name
        np.savez_compressed(stream, **arrays)
    os.replace(temporary, path)


def verify(protocol):
    for filename, expected in protocol.get('pinned_sha256', {}).items():
        if sha(filename) != expected:
            raise ValueError('Registered input changed: '+filename)


def settings(protocol):
    container = protocol['config']
    config = deepcopy(container.get('phenotype', container))
    cases = config.pop('cases', None)
    if cases is None:
        cases = protocol.get('cases', container.get('cases'))
    if not isinstance(cases, list) or not cases or len({c['name'] for c in cases}) != len(cases):
        raise ValueError('Distinct registered phenotype cases required')
    return config, deepcopy(cases)


def numerical_checks(result, snapshot, case, config):
    m = result['metadata']; limits = config['limits']
    checks = dict(finite_sampled=bool(np.isfinite(result['concentrations']).all()),
                  finite_internal=bool(np.isfinite(result['internal_concentrations']).all()),
                  no_clipping=m['clipping_count'] == 0,
                  negative_bound=m['minimum_concentration'] >= -limits['negative_scaled'],
                  exact_boundaries=all(w['dynamic_state_exact'] for w in m['boundaries']))
    if m['mode'] == 'full':
        checks['ligand_budget'] = m['budget_error'] < limits['budget']
        residual = None
    else:
        _, _, geo = equations(snapshot, case, 'quasisteady', {})
        y = result['internal_concentrations']
        left, right = y[:, 2]@geo['H'].T, y[:, 0]*geo['q']
        residual = float(np.max(abs(left-right)/np.maximum(1., np.maximum(abs(left), abs(right)))))
        checks['algebraic_balance'] = residual < limits.get('qs_algebraic', 1e-12)
    return dict(passed=all(checks.values()), checks=checks, algebraic_balance_mixed=residual)


def save_solution(directory, variant, result, checks):
    profile_keys = {name: 'profile_'+name.replace('/', '_') for name in result['profiles']}
    margin_keys = {name: 'margin_'+name.replace('/', '_') for name in result['classification_margins']}
    arrays = {name: value for name, value in result.items() if isinstance(value, np.ndarray)}
    arrays.update({profile_keys[name]: value for name, value in result['profiles'].items()})
    arrays.update({margin_keys[name]: value for name, value in result['classification_margins'].items()})
    npz, meta = directory/(variant+'.npz'), directory/(variant+'.json')
    if npz.exists() or meta.exists():
        raise FileExistsError('Refusing to overwrite an existing integration: '+str(npz))
    write_npz(npz, arrays)
    write(meta, dict(metadata=result['metadata'], checks=checks,
                     profiles_array_keys=profile_keys, margins_array_keys=margin_keys))
    return dict(npz=str(npz), json=str(meta), sha256=dict(npz=sha(npz), json=sha(meta)), checks=checks)


def solver_comparisons(results, config):
    out = []
    for a, b in combinations(VARIANTS, 2):
        if a not in results or b not in results:
            out.append(dict(first=a, second=b, passed=False, reason='missing_integration'))
            continue
        x, y = results[a], results[b]
        same_times = bool(np.array_equal(x['times'], y['times']))
        if not same_times:
            out.append(dict(first=a, second=b, passed=False, reason='different_observation_times'))
            continue
        metric = compare(x['concentrations'], y['concentrations'])
        labels = {name: bool(np.array_equal(x['profiles'][name], y['profiles'][name])) for name in x['profiles']}
        passed = metric['normalized_absolute'] < config['limits'].get('solver_mixed', 1e-6) and all(labels.values())
        out.append(dict(first=a, second=b, metrics=metric, profiles_equal=labels, passed=passed))
    return out


def observed(result, elapsed):
    indices = np.flatnonzero(abs(result['times']-elapsed) <= 1e-11)
    if not len(indices):
        return dict(available=False, requested_elapsed=float(elapsed))
    i = min(indices, key=lambda k: abs(result['times'][k]-elapsed))
    return dict(available=True, elapsed=float(result['times'][i]),
                concentrations=result['concentrations'][i].tolist(),
                signals=result['signals'][i].tolist(),
                counts={name: {str(k): int(np.count_nonzero(labels[i] == k)) for k in (-1, 0, 1)}
                        for name, labels in result['profiles'].items()})


def scientific_comparison(full, qs, case):
    if not np.array_equal(full['times'], qs['times']):
        raise ValueError('Full and reduced comparisons require exact matched observation times')
    elapsed = 0.; cue_end = None
    for phase in case.get('segments', []):
        elapsed += float(phase['duration'])
        if float(phase.get('signal_scale', 1.)) != 1. or float(phase.get('signal_offset', 0.)) != 0.:
            cue_end = elapsed
    if cue_end is None:
        cue_end = float(full['times'][-1])
    return dict(NG=compare(full['concentrations'][:, :2], qs['concentrations'][:, :2]),
                actual_F=compare(full['concentrations'][:, 2], qs['concentrations'][:, 2]),
                sensed_S=compare(full['signals'], qs['signals']),
                cue_end=dict(elapsed=cue_end, full=observed(full, cue_end), quasisteady=observed(qs, cue_end)),
                endpoint=dict(full=observed(full, float(full['times'][-1])),
                              quasisteady=observed(qs, float(qs['times'][-1]))),
                category_disagreements={name: dict(all_observations=int(np.count_nonzero(full['profiles'][name] != qs['profiles'][name])),
                                                   endpoint=int(np.count_nonzero(full['profiles'][name][-1] != qs['profiles'][name][-1])))
                                        for name in full['profiles']},
                difference_is_numerical_failure=False)


def native_comparison(result, baseline):
    # Shared saved times only: no interpolation of categories or hidden ODE solve.
    a = {round(float(t), 11): i for i, t in enumerate(result['times'])}
    b = {round(float(t), 11): i for i, t in enumerate(baseline['times'])}
    common = sorted(a.keys() & b.keys()); ia = [a[t] for t in common]; ib = [b[t] for t in common]
    return dict(common_observations=len(common), interpolation_used=False,
                NG=compare(result['concentrations'][ia, :2], baseline['concentrations'][ib, :2]),
                actual_F=compare(result['concentrations'][ia, 2], baseline['concentrations'][ib, 2]),
                category_disagreements={name: int(np.count_nonzero(result['profiles'][name][ia] != baseline['profiles'][name][ib]))
                                        for name in result['profiles']})


def late_summary(result, endpoint=None):
    """Declared last-unit readout; change is separate from category persistence."""
    end = float(result['times'][-1] if endpoint is None else endpoint)
    start = end-1.
    mask = (result['times'] >= start-1e-11) & (result['times'] <= end+1e-11)
    t = result['times'][mask]
    if len(t) < 2 or abs(t[0]-start) > 1e-11 or abs(t[-1]-end) > 1e-11:
        return dict(available=False, start=start, end=end, reason='exact_last_unit_not_recorded')
    ng = result['concentrations'][mask, :2]
    mean = trapezoid(ng, t, axis=0)/(end-start)
    mixed_range = float(np.max(np.ptp(ng, axis=0)/np.maximum(1., np.max(abs(ng), axis=0))))
    eligible = np.all(ng > 1e-8, axis=0)
    positive_log_range = float(np.ptp(np.log(ng[:, eligible]), axis=0).max()) if np.any(eligible) else None
    stability = {}
    for name, labels in result['profiles'].items():
        window = labels[mask]
        constant = np.all(window == window[0], axis=0)
        stability[name] = dict(constant_N_high=int(np.count_nonzero(constant & (window[0] == 1))),
                               constant_G_high=int(np.count_nonzero(constant & (window[0] == -1))),
                               constant_intermediate=int(np.count_nonzero(constant & (window[0] == 0))),
                               mixed=int(np.count_nonzero(~constant)),
                               endpoint_labels=window[-1].tolist())
    return dict(available=True, start=start, end=end, observations=len(t),
                NG_time_weighted_mean=mean.tolist(), NG_mixed_range=mixed_range,
                NG_positive_log_range=positive_log_range, positive_log_components=int(eligible.sum()),
                positive_log_components_excluded=int((~eligible).sum()), positive_log_floor=1e-8,
                mean_actual_F=(trapezoid(result['concentrations'][mask, 2], t, axis=0)/(end-start)).tolist(),
                mean_sensed_S=(trapezoid(result['signals'][mask], t, axis=0)/(end-start)).tolist(),
                window_categories=stability, stationarity_not_inferred_from_categories=True)


def run(root, key):
    root = Path(root).resolve(); protocol_path = root/'protocol.json'
    protocol = json.loads(protocol_path.read_text()); config, cases = settings(protocol)
    source_path = root/'snapshots'/(key+'.json')
    snapshot = json.loads(source_path.read_text())
    out = root/'phenotype'/key
    if (out/'result.json').exists() or (out/'progress.json').exists():
        raise FileExistsError('An existing source job is not overwritten')
    out.mkdir(parents=True, exist_ok=True)
    initial_hashes = {str(protocol_path): sha(protocol_path), str(source_path): sha(source_path)}
    verify(protocol)
    start = time.monotonic(); count = 0; report = {}; errors = []; baseline = {}; canonicals = {}
    expected = len(cases)*len(MODES)*len(VARIANTS)
    common_observations = []
    for intervention in cases:
        phases = intervention.get('segments', [])
        phase_ends = np.cumsum([float(p['duration']) for p in phases]).tolist() if phases else [float(config['duration'])]
        common_observations.extend(phase_ends+[phase_ends[-1]-1.])
    source_info = snapshot.get('source', {})
    source = dict(history=source_info.get('source_history'), clock=source_info.get('source_clock'), time=float(snapshot['time']))
    def progress(case=None, mode=None, variant=None):
        write(out/'progress.json', dict(kind='phenotype', key=key, state='running', integrations=count,
              expected_integrations=expected, seconds=time.monotonic()-start, source=source,
              case=case, mode=mode, variant=variant))
    progress()
    for case in cases:
        name = case['name']
        if name != Path(name).name or name in ('.', '..'):
            raise ValueError('Case names must be simple path components')
        results = {mode: {} for mode in MODES}; records = {mode: {} for mode in MODES}
        cfg = deepcopy(config)
        duration = sum(float(p['duration']) for p in case.get('segments', [])) if case.get('segments') else float(config['duration'])
        cfg['extra_times'] = sorted(set(config.get('extra_times', []) + common_observations + [24.-float(snapshot['time']), duration-1.]))
        cfg['extra_times'] = [t for t in cfg['extra_times'] if 0 <= t <= duration]
        for mode in MODES:
            for variant in VARIANTS:
                progress(name, mode, variant); before = time.monotonic()
                try:
                    result = solve(snapshot, case, variant, mode, cfg)
                    checks = numerical_checks(result, snapshot, case, cfg)
                    result['metadata']['integration_seconds'] = time.monotonic()-before
                    records[mode][variant] = save_solution(out/name/mode, variant, result, checks)
                    results[mode][variant] = result
                except Exception as exc:
                    failure = dict(case=name, mode=mode, variant=variant, error=repr(exc), traceback=traceback.format_exc())
                    write(out/name/mode/(variant+'.failure.json'), failure)
                    errors.append(failure)
                    records[mode][variant] = dict(passed=False, failure=str(out/name/mode/(variant+'.failure.json')))
                count += 1
        comparisons = {mode: solver_comparisons(results[mode], cfg) for mode in MODES}
        numerical = all(len(results[mode]) == len(VARIANTS) for mode in MODES)
        numerical = numerical and all(r['checks']['passed'] for mode in MODES for r in records[mode].values())
        numerical = numerical and all(r['passed'] for mode in MODES for r in comparisons[mode])
        row = dict(passed=bool(numerical), solves=records, solver_comparisons=comparisons)
        if all('Radau_tighter' in results[mode] for mode in MODES):
            pair = {mode: results[mode]['Radau_tighter'] for mode in MODES}
            row['full_vs_quasisteady'] = scientific_comparison(pair['full'], pair['quasisteady'], case)
            canonicals[name] = pair
            if name in ('native', 'WT', 'wt'):
                baseline = pair
            original_time = 24.-float(snapshot['time'])
            row['original_moving_t24'] = {mode: observed(pair[mode], original_time) for mode in MODES}
            row['late_summary'] = {mode: late_summary(pair[mode]) for mode in MODES}
        report[name] = row
    if baseline:
        for name, pair in canonicals.items():
            report[name]['native_baseline'] = {mode: native_comparison(pair[mode], baseline[mode]) for mode in MODES}
            report[name]['last_unit_relative_to_native'] = {}
            for mode in MODES:
                target = late_summary(pair[mode])
                control = late_summary(baseline[mode], float(pair[mode]['times'][-1]))
                response = dict(available=bool(target['available'] and control['available']), native_window=control)
                if response['available']:
                    a = np.asarray(target['NG_time_weighted_mean']); b = np.asarray(control['NG_time_weighted_mean'])
                    response.update(NG_mean_comparison=compare(a, b), NG_mean_difference=(a-b).tolist(),
                        endpoint_category_disagreements={threshold: int(np.count_nonzero(
                            np.asarray(target['window_categories'][threshold]['endpoint_labels']) !=
                            np.asarray(control['window_categories'][threshold]['endpoint_labels'])))
                            for threshold in target['window_categories']})
                report[name]['last_unit_relative_to_native'][mode] = response
    verify(protocol)
    if any(sha(path) != expected_sha for path, expected_sha in initial_hashes.items()):
        raise ValueError('Protocol or source snapshot changed during the source job')
    saved_hashes = {str(path): sha(path) for path in out.rglob('*') if path.is_file() and path.name not in ('result.json', 'progress.json')}
    result = dict(kind='phenotype', key=key, complete=True, passed=all(r['passed'] for r in report.values()) and not errors,
                  integrations=count, expected_integrations=expected, source=source, seconds=time.monotonic()-start,
                  input_sha256=initial_hashes, saved_sha256=saved_hashes, cases=report, errors=errors)
    write(out/'result.json', result)
    write(out/'progress.json', dict(kind='phenotype', key=key, state='complete', passed=result['passed'],
                                  integrations=count, expected_integrations=expected, seconds=result['seconds']))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(); parser.add_argument('--root', required=True); parser.add_argument('--key', required=True)
    args = parser.parse_args()
    try:
        outcome = run(args.root, args.key)
    except Exception as exc:
        write(Path(args.root)/'phenotype'/args.key/'failure.json', dict(error=repr(exc), traceback=traceback.format_exc()))
        raise
    print(json.dumps(dict(key=args.key, complete=outcome['complete'], passed=outcome['passed'], integrations=outcome['integrations'])))
    sys.exit(0 if outcome['passed'] else 2)
