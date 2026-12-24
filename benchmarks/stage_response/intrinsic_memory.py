"""Run the finite isolated-cell memory matrix with bounded-memory readers."""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import shutil
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import scipy

from benchmarks.stage_response.source_snapshot import snapshot_sources
from embryo.intrinsic_memory import (Equations, clean, context_variants,
    extract_initial, initial_state, readouts, signal, solve_case, validate)

REPO = Path(__file__).resolve().parents[2]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write(path, value):
    path = Path(path); temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(clean(value), indent=2, allow_nan=False) + '\n')
    temporary.replace(path)


def source_names(cfg):
    """All new assay code and unchanged scientific dependencies, before outcomes."""
    return ['embryo/intrinsic_memory.py', 'benchmarks/stage_response/intrinsic_memory.py',
            'benchmarks/stage_response/intrinsic_memory_audit.py',
            'benchmarks/stage_response/intrinsic_memory_precheck.py',
            'benchmarks/stage_response/intrinsic_memory_plot.py',
            'tests/test_intrinsic_memory.py', 'tests/test_intrinsic_memory_audit.py',
            'docs/intrinsic_memory_protocol.json', 'docs/intrinsic_memory.md',
            'docs/intrinsic_memory_precheck.json',
            'embryo/tristable.py', 'embryo/noise_formation.py',
            'benchmarks/stage_response/source_snapshot.py']


def plan(cfg):
    return [dict(source_clock=ci, pi=pi, profile=profile, context=context,
                 variant=variant, solver=solver,
                 key=f'c{ci}-{pi:02d}-{profile}-{context}-{variant}-{solver}')
            for ci in range(2) for pi in range(cfg['populations'])
            for profile in cfg['profiles'] for context, variant in context_variants(cfg)
            for solver in cfg['solvers']]


class CaseStore:
    """Never retain the full 2,304-case adaptive trajectory collection."""
    def __init__(self, root):
        self.root = Path(root)

    def path(self, key):
        ci, pi, profile, context, variant, solver = key
        return self.root / 'cases' / f'c{ci}-{pi:02d}-{profile}-{context}-{variant}-{solver}.npz'

    def __getitem__(self, key):
        with np.load(self.path(key), allow_pickle=False) as data:
            return dict(data)

    def readout_case(self, key):
        names = ['window_GN', 'state', 'signal', 'root_state', 'root_qualified',
                 'settled', 'root_max_real', 'root_distance']
        with np.load(self.path(key), allow_pickle=False) as data:
            return {name: data[name] for name in names}


def worker(cfg, root, task):
    root = Path(root); started = time.perf_counter()
    with np.load(root / 'initial.npz', allow_pickle=False) as source:
        initial = dict(source)
    fields = ['source_clock', 'pi', 'profile', 'context', 'variant', 'solver']
    case, diagnostics = solve_case(cfg, initial, *[task[k] for k in fields])
    path = root / 'cases' / (task['key'] + '.npz')
    np.savez_compressed(path, **case)
    return dict(task, success=True, seconds=time.perf_counter() - started,
                **diagnostics, sha256=sha(path))


def _decision_disagreements(cfg, out):
    disagreements = 0
    for key in ['codes', 'root_qualified', 'settled', 'retained', 'turnover',
                'recovered', 'pair_merged', 'conditional_memory',
                'conditional_memory_with_response', 'GN_encoded_memory',
                'GN_encoded_memory_with_response']:
        values = np.asarray(out[key]); disagreements += np.count_nonzero(values[:, 0] != values[:, 1])
    for key in ['context_memory', 'native_attractor', 'mix_recovery',
                'RE_reset_recovery', 'context_GN_encoded_memory', 'pulse_recovery']:
        for values in out[key].values():
            values = np.asarray(values); disagreements += np.count_nonzero(values[:, 0] != values[:, 1])
    for values in out['pulse_contrast'].values():
        values = np.asarray(values) >= cfg['limits']['response_floor']
        disagreements += np.count_nonzero(values[:, 0] != values[:, 1])
    return int(disagreements)


def summary_rows(cfg, out):
    """Report counts by source/solver, never as independent cells or histories."""
    rows, robust_rows = [], []
    pairs = context_variants(cfg)
    for ci in range(2):
        for mi, solver in enumerate(cfg['solvers']):
            for context in cfg['contexts']:
                native = pairs.index((context, 'native'))
                row = dict(source_clock=ci, source_dt=out['source_dt'][ci],
                           solver=solver, context=context,
                           preparations=cfg['populations'],
                           memory_count=int(np.asarray(out['context_memory'][context])[ci, mi].sum()),
                           native_attractor_count=int(np.asarray(out['native_attractor'][context])[ci, mi].sum()),
                           mix_recovery_count=int(np.asarray(out['mix_recovery'][context])[ci, mi].sum()),
                           native_pair_merged_count=int(np.asarray(out['pair_merged'])[ci, mi, native].sum()),
                           native_retained_counts=np.asarray(out['retained'])[ci, mi, native].sum(0),
                           native_settled_counts=np.asarray(out['settled'])[ci, mi, native].sum(0))
                if context in out['RE_reset_recovery']:
                    row['RE_reset_recovery_count'] = int(np.asarray(out['RE_reset_recovery'][context])[ci, mi].sum())
                    row['GN_encoded_memory_count'] = int(np.asarray(out['context_GN_encoded_memory'][context])[ci, mi].sum())
                if context in out['pulse_contrast']:
                    row['pulse_resolved_count'] = int((np.asarray(out['pulse_contrast'][context])[ci, mi] >= cfg['limits']['response_floor']).sum())
                    row['pulse_recovery_count'] = int(np.asarray(out['pulse_recovery'][context])[ci, mi].sum())
                if context == 'common':
                    row['memory_with_response_count'] = int(np.asarray(out['conditional_memory_with_response'])[ci, mi].sum())
                    row['GN_encoded_memory_with_response_count'] = int(np.asarray(out['GN_encoded_memory_with_response'])[ci, mi].sum())
                rows.append(row)
    for mi, solver in enumerate(cfg['solvers']):
        for context in cfg['contexts']:
            native = pairs.index((context, 'native'))
            row = dict(solver=solver, context=context, all_preparations=cfg['populations'],
                       memory_both_count=int(np.asarray(out['robust']['context_memory'][context])[mi].sum()),
                       native_attractor_both_count=int(np.asarray(out['robust']['native_attractor'][context])[mi].sum()),
                       mix_recovery_both_count=int(np.asarray(out['robust']['mix_recovery'][context])[mi].sum()),
                       native_pair_merged_both_count=int(np.asarray(out['robust']['pair_merged'])[mi, native].sum()))
            if context in out['RE_reset_recovery']:
                row['RE_reset_recovery_both_count'] = int(np.asarray(out['robust']['RE_reset_recovery'][context])[mi].sum())
                row['GN_encoded_memory_both_count'] = int(np.asarray(out['robust']['context_GN_encoded_memory'][context])[mi].sum())
            if context in out['pulse_contrast']:
                row['pulse_resolved_both_count'] = int(np.asarray(out['robust']['pulse_resolved'][context])[mi].sum())
                row['pulse_recovery_both_count'] = int(np.asarray(out['robust']['pulse_recovery'][context])[mi].sum())
            if context == 'common':
                row['memory_with_response_both_count'] = int(np.asarray(out['robust']['conditional_memory_with_response'])[mi].sum())
                row['GN_encoded_memory_with_response_both_count'] = int(np.asarray(out['robust']['GN_encoded_memory_with_response'])[mi].sum())
            robust_rows.append(row)
    return clean(rows), clean(robust_rows)


def summarize(cfg, initial, cache):
    checks = []; lim = cfg['limits']
    maxima = {key: 0. for key in ['source_equality', 'physical_box', 'gene_budget',
        'ligand_budget', 'window_reconstruction', 'boundary_continuity',
        'prefix_equality', 'internal_prefix_equality', 'solver_path', 'solver_window',
        'rhs_reconstruction', 'signal_reconstruction', 'root_reconstruction']}

    def check(name, value, limit=0.):
        checks.append(dict(name=name, value=float(value), limit=float(limit),
                           passed=bool(np.isfinite(value) and value <= limit)))

    times = np.arange(round(cfg['duration'] / cfg['sample_interval']) + 1) * cfg['sample_interval']
    for ci in range(2):
        for pi in range(cfg['populations']):
            for fi, profile in enumerate(cfg['profiles']):
                V = initial['capacities'][pi, fi]
                for context, variants in cfg['variants'].items():
                    eq = Equations(cfg, context, V)
                    group = {(variant, solver): cache[(ci, pi, profile, context, variant, solver)]
                             for variant in variants for solver in cfg['solvers']}
                    for (variant, solver), case in group.items():
                        suffix = f'{ci}/{pi}/{profile}/{context}/{variant}/{solver}'
                        y, z = case['state'], case['internal_state']
                        expected = initial_state(cfg, initial, ci, pi, profile, variant)
                        maxima['source_equality'] = max(maxima['source_equality'],
                            float(not np.array_equal(y[0], expected)),
                            float(not np.array_equal(case['initial'], expected)))
                        check('times/' + suffix, not np.array_equal(times, case['times']))
                        check('finite/' + suffix, not (np.isfinite(y).all() and np.isfinite(z).all()))
                        check('internal_clock/' + suffix, not (
                            np.isfinite(case['internal_times']).all() and
                            case['internal_times'][0] == 0 and
                            case['internal_times'][-1] == cfg['duration'] and
                            (np.diff(case['internal_times']) > 0).all()))
                        for values in [y, z]:
                            scaled = values[:, :5] / eq.physical_bounds
                            maxima['physical_box'] = max(maxima['physical_box'],
                                float((-scaled).max()), float((scaled - 1).max()))
                            production, loss = values[:, 7:11], values[:, 11:15]
                            origin = V * expected[:4]
                            denominator = np.maximum.reduce([np.broadcast_to(origin, production.shape),
                                abs(production), abs(loss), np.full(production.shape, 1e-12)])
                            maxima['gene_budget'] = max(maxima['gene_budget'], float(
                                (abs(V * (values[:, :4] - expected[:4]) - production + loss) /
                                 denominator).max()))
                            P, D = values[:, 15], values[:, 16]
                            denominator = np.maximum.reduce([np.full(len(P), V * expected[4]), abs(P), abs(D)])
                            maxima['ligand_budget'] = max(maxima['ligand_budget'], float(
                                (abs(V * (values[:, 4] - expected[4]) - P + D) / denominator).max()))
                        maxima['boundary_continuity'] = max(maxima['boundary_continuity'],
                            float(abs(case['boundary_before'] - case['boundary_after']).max()))
                        for ti, t in enumerate(cfg['readout_times']):
                            hi, lo = [round(v / cfg['sample_interval']) for v in [t, t - cfg['readout_window']]]
                            mean = (y[hi, 5:7] - y[lo, 5:7]) / cfg['readout_window']
                            maxima['window_reconstruction'] = max(maxima['window_reconstruction'],
                                float(abs(mean - case['window_GN'][ti]).max()))
                        for j, t in enumerate(times):
                            S = signal(cfg, context, variant, t, y[j, 4])
                            maxima['signal_reconstruction'] = max(maxima['signal_reconstruction'],
                                float(abs(S - case['signal'][j])))
                            maxima['rhs_reconstruction'] = max(maxima['rhs_reconstruction'],
                                float(abs(eq.rhs(y[j], S) - case['rhs'][j]).max()))
                        maxima['root_reconstruction'] = max(maxima['root_reconstruction'],
                            float(abs(eq.physical_rhs(case['root_state']) - case['root_rhs']).max()),
                            float(abs(eq.physical_jacobian(case['root_state']) - case['root_jacobian']).max()))
                        if variant == 'pulse':
                            native = group[('native', solver)]
                            mask = times <= cfg['pulse']['start']
                            a = case['internal_times'] <= cfg['pulse']['start']
                            b = native['internal_times'] <= cfg['pulse']['start']
                            maxima['prefix_equality'] = max(maxima['prefix_equality'],
                                float(not np.array_equal(y[mask], native['state'][mask])))
                            maxima['internal_prefix_equality'] = max(maxima['internal_prefix_equality'],
                                float(not (np.array_equal(case['internal_times'][a], native['internal_times'][b]) and
                                    np.array_equal(z[a], native['internal_state'][b]))))
                        if solver == 'BDF':
                            other = group[(variant, 'Radau')]
                            maxima['solver_path'] = max(maxima['solver_path'],
                                float(abs((y[:, :5] - other['state'][:, :5]) / eq.scales).max()))
                            maxima['solver_window'] = max(maxima['solver_window'],
                                float(abs((case['window_GN'] - other['window_GN']) / eq.B[:2]).max()))
    limits = dict(source_equality=lim['source_equality'], physical_box=lim['physical_box'],
                  gene_budget=lim['relative_budget'], ligand_budget=lim['relative_budget'],
                  window_reconstruction=lim['independent_window'], boundary_continuity=0.,
                  prefix_equality=lim['prefix_equality'], internal_prefix_equality=lim['prefix_equality'],
                  solver_path=lim['normalized_solver_path'], solver_window=lim['solver_window'],
                  rhs_reconstruction=lim['independent_rhs'], signal_reconstruction=0.,
                  root_reconstruction=lim['independent_rhs'])
    for key, value in maxima.items():
        check(key, value, limits[key])
    out = readouts(cfg, initial, cache)
    check('solver_decision_disagreements', _decision_disagreements(cfg, out),
          lim['solver_decision_disagreements'])
    rows, robust_rows = summary_rows(cfg, out)
    return dict(version=cfg['version'], complete=True,
                numerical_pass=all(c['passed'] for c in checks), numerical_checks=checks,
                readouts=out, rows=rows, robust_rows=robust_rows,
                trajectory_count=len(plan(cfg)), solver_segments=3 * len(plan(cfg)),
                new_developmental_histories=0, scientific_unresolved_is_numerical_failure=False,
                source_clock_sensitivity_is_numerical_gate=False, scope=cfg['scope'])


def run(protocol, output):
    cfg = json.loads(Path(protocol).read_text()); validate(cfg)
    for key in ['source', 'uniform_source']:
        spec = cfg[key]
        for name, pin in spec['hashes'].items():
            if sha(Path(spec['root']) / name) != pin:
                raise ValueError('Changed pinned ' + key + '/' + name)
    source = Path(cfg['source']['root'])
    if not (json.loads((source / 'result.json').read_text())['numerical_pass'] and
            json.loads((source / 'independent_audit.json').read_text())['qualified']):
        raise ValueError('Unqualified source')
    source_cfg = json.loads((source / 'registration.json').read_text())
    for key in ['parameters', 'ligand_parameters', 'populations']:
        if cfg[key] != source_cfg[key]:
            raise ValueError('Changed fixed source ' + key)
    with np.load(source / 'initial.npz', allow_pickle=False) as data:
        source_initial = dict(data)
    with np.load(Path(cfg['uniform_source']['root']) / 'initial.npz', allow_pickle=False) as data:
        uniform_initial = dict(data)
    initial = extract_initial(cfg, source_initial, uniform_initial)
    precheck_path = REPO / 'docs/intrinsic_memory_precheck.json'
    precheck = json.loads(precheck_path.read_text())
    if not precheck.get('passed', precheck.get('qualified', False)):
        raise ValueError('Mathematical/source precheck failed')
    # The root freezes the complete precheck before this scientific execution.
    for path, pin in precheck.get('input_hashes', {}).items():
        if sha(REPO / path) != pin:
            raise ValueError('Changed precheck input ' + path)
    tasks = plan(cfg)
    if len(tasks) != cfg['maximum_integrations'] or 3 * len(tasks) != cfg['maximum_segments']:
        raise ValueError('Changed bounded task matrix')
    root = Path(output); root.mkdir(parents=True, exist_ok=False); (root / 'cases').mkdir()
    shutil.copyfile(protocol, root / 'registration.json')
    shutil.copyfile(precheck_path, root / 'precheck.json')
    names = source_names(cfg)
    pins = snapshot_sources([REPO / name for name in names], REPO, root / 'source')
    write(root / 'sources.json', pins); np.savez_compressed(root / 'initial.npz', **initial)
    write(root / 'launch.json', dict(tasks=tasks, protocol_sha256=sha(root / 'registration.json'),
        python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
        workers=cfg['workers'], threads_per_worker=1))
    started = time.perf_counter(); records = []
    with ProcessPoolExecutor(max_workers=cfg['workers'], mp_context=get_context('spawn')) as pool:
        futures = {pool.submit(worker, cfg, str(root), task): task for task in tasks}
        for future in as_completed(futures):
            try:
                records.append(future.result())
            except Exception as error:
                write(root / 'failure.json', dict(task=futures[future], error=repr(error), completed=len(records)))
                for pending in futures:
                    pending.cancel()
                raise
            write(root / 'progress.json', dict(phase='integrating', complete=False,
                completed=len(records), total=len(tasks), elapsed_seconds=time.perf_counter() - started))
    write(root / 'progress.json', dict(phase='summarizing', complete=False,
        completed=len(records), total=len(tasks), elapsed_seconds=time.perf_counter() - started))
    result = summarize(cfg, initial, CaseStore(root))
    if any(sha(REPO / name) != pin for name, pin in pins.items()):
        raise ValueError('Source changed during the scientific run')
    records.sort(key=lambda row: row['key'])
    result.update(cases=records, elapsed_seconds=time.perf_counter() - started,
                  protocol_sha256=sha(root / 'registration.json'),
                  artifact_hashes={path.name: sha(path) for path in root.iterdir()
                      if path.suffix in ['.json', '.npz'] and path.name != 'progress.json'})
    write(root / 'result.json', result)
    write(root / 'progress.json', dict(phase='complete_audit_pending', complete=False,
                                      elapsed_seconds=result['elapsed_seconds']))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protocol', default='docs/intrinsic_memory_protocol.json')
    parser.add_argument('--output', required=True)
    args = parser.parse_args(); result = run(args.protocol, args.output)
    print(json.dumps(dict(numerical_pass=result['numerical_pass'],
                          elapsed_seconds=result['elapsed_seconds'])))
