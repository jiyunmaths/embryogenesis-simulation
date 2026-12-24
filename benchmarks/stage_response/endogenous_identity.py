"""Bounded all-cell restoration of endogenous reception and neighbor challenge."""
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


REPO = Path(__file__).resolve().parents[2]


def clean(value):
    if isinstance(value, np.ndarray):
        return clean(value.tolist())
    if isinstance(value, np.generic):
        return clean(value.item())
    if isinstance(value, dict):
        return {key: clean(item) for key, item in value.items()}
    if isinstance(value, (tuple, list)):
        return [clean(item) for item in value]
    if isinstance(value, float) and not np.isfinite(value):
        raise ValueError('Nonfinite producer output must not become a missing observation')
    return value


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def write(path, value):
    path = Path(path)
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(clean(value), indent=2, allow_nan=False) + '\n')
    temporary.replace(path)


def source_names(cfg):
    return [
        'embryo/endogenous_identity.py', 'benchmarks/stage_response/endogenous_identity.py',
        'benchmarks/stage_response/endogenous_identity_readouts.py',
        'benchmarks/stage_response/endogenous_identity_audit.py',
        'benchmarks/stage_response/endogenous_identity_precheck.py',
        'benchmarks/stage_response/endogenous_identity_plot.py',
        'tests/test_endogenous_identity.py', 'tests/test_endogenous_identity_readouts.py',
        'tests/test_endogenous_identity_audit.py', 'tests/test_endogenous_identity_runner.py',
        'docs/endogenous_identity_protocol.json', 'docs/endogenous_identity.md',
        'docs/endogenous_identity_precheck.json', 'embryo/identity_common_garden.py',
        'embryo/growing_local_transport.py', 'embryo/noise_formation.py', 'embryo/tristable.py',
        'benchmarks/stage_response/fresh_identity_audit.py',
        'benchmarks/stage_response/source_snapshot.py']


def plan(cfg):
    tasks = [dict(source_clock=ci, pi=pi, context=context, count=count, solver=solver,
                  naive=False, key=f'c{ci}-{pi:02d}-{context}-{count}-{solver}')
        for ci in range(2) for pi in range(cfg['populations']) for context in cfg['contexts']
        for count in cfg['counts'] for solver in cfg['solvers']]
    tasks.extend(dict(source_clock=0, pi=0, context=context, count=count, solver=solver,
                      naive=True, key=f'naive-{context}-{count}-{solver}')
        for context in cfg['contexts'] for count in cfg['counts'] for solver in cfg['solvers'])
    return tasks


def verify_source(cfg):
    """Stream the complete immutable parent inventory, not just summary pins."""
    root = Path(cfg['source']['root'])
    for name, pin in cfg['source']['hashes'].items():
        if sha(root / name) != pin:
            raise ValueError('Changed registered parent: ' + name)
    manifest = json.loads((root / 'manifest.json').read_text())['files']
    for name, value in manifest.items():
        pin = value['sha256'] if isinstance(value, dict) else value
        if sha(root / name) != pin:
            raise ValueError('Changed parent manifest artifact: ' + name)
    result = json.loads((root / 'result.json').read_text())
    audit = json.loads((root / 'independent_audit.json').read_text())
    verification = json.loads((root / 'verification.json').read_text())
    if not (result['complete'] and result['numerical_pass'] and audit['qualified'] and verification['passed']):
        raise ValueError('An independently qualified, verified completed parent is required')
    return len(manifest)


def worker(cfg, root, task):
    from embryo.endogenous_identity import solve_case
    root = Path(root)
    started = time.perf_counter()
    filename = 'naive_initial.npz' if task['naive'] else 'initial.npz'
    with np.load(root / filename, allow_pickle=False) as data:
        initial = dict(data)
    fields = ['source_clock', 'pi', 'context', 'count', 'solver']
    case, diagnostics = solve_case(cfg, initial, *[task[name] for name in fields])
    path = root / 'cases' / (task['key'] + '.npz')
    np.savez_compressed(path, **case)
    return dict(task, success=True, seconds=time.perf_counter() - started,
                **diagnostics, sha256=sha(path))


def load_case(root, key):
    with np.load(Path(root) / 'cases' / (key + '.npz'), allow_pickle=False) as data:
        return dict(data)


def common_reference(cfg, case, key):
    """Compare physical samples/windows with the qualified old common path.

    Extra segmentation at 75 changes the adaptive solve, so this is a bounded
    numerical replay rather than a bitwise identity requirement. No old solve
    is repeated. The old phase at a birth is chosen from the new phase interior.
    """
    path = Path(cfg['source']['root']) / 'cases' / (key + '.npz')
    maxima = dict(path=0., window=0.)
    with np.load(path, allow_pickle=False) as parent:
        old = json.loads((Path(cfg['source']['root']) / 'registration.json').read_text())['garden']
        for phase, (start, end) in enumerate(zip(cfg['segments'][:-1], cfg['segments'][1:])):
            prefix = f'phase{phase}_'
            previous = int(np.searchsorted(old['segments'][1:], (start + end) / 2, side='left'))
            pp = f'phase{previous}_'
            times = case[prefix + 'times']
            indices = np.rint((times - old['segments'][previous]) / old['sample_interval']).astype(int)
            if not np.array_equal(parent[pp + 'times'][indices], times):
                raise ValueError('Parent replay clocks differ: ' + key)
            n = len(case[prefix + 'capacities'])
            B = np.asarray([(cfg['parameters']['vsg1'] + cfg['parameters']['vsg2']) / cfg['parameters']['kdg'],
                (cfg['parameters']['vsn1'] + cfg['parameters']['vsn2']) / cfg['parameters']['kdn'],
                (cfg['parameters']['vsfr1'] + cfg['parameters']['vsfr2']) / cfg['parameters']['kdfr'], 1.])
            scale = np.r_[np.tile(B, n), np.full(n, cfg['common_signal'])]
            maxima['path'] = max(maxima['path'], float(abs((case[prefix + 'state'][:, :5*n]
                - parent[pp + 'state'][indices, :5*n]) / scale).max()))
        for wi, time in enumerate(cfg['readout_times']):
            oldwi = old['readout_times'].index(time)
            maxima['window'] = max(maxima['window'], float(abs((case[f'w{wi}_GN']
                - parent[f'w{oldwi}_GN']) / B[:2]).max()))
    return maxima


def physical_checks(cfg, initial, naive, root, *, compare_parent=True):
    """Bounded case groups; inspect accepted as well as sampled physical states."""
    from embryo.endogenous_identity import (Equations, divide, initialize,
        invariant_bounds, physical_scales)
    checks = []
    maxima = {key: 0. for key in ['source_equality', 'physical_box', 'gene_budget', 'ligand_budget',
        'full_history_ligand', 'transport_sum', 'transport_rate_sum', 'shared_spread',
        'rhs', 'signal', 'flow', 'transport_rate', 'geometry', 'event_mapping',
        'event_conservation', 'boundary', 'count_prefix', 'rewire_prefix', 'window',
        'solver_path', 'solver_window', 'reference_path', 'reference_window']}
    def update(name, value):
        value = float(value)
        if not np.isfinite(value):
            raise FloatingPointError('Nonfinite diagnostic: ' + name)
        maxima[name] = max(maxima[name], value)
    def check(name, value, limit=0.):
        value, limit = float(value), float(limit)
        checks.append(dict(name=name, value=value, limit=limit,
                           passed=bool(np.isfinite(value) and value <= limit)))
    groups = [(False, ci, pi, initial) for ci in range(2) for pi in range(cfg['populations'])]
    groups.append((True, 0, 0, naive))
    for is_naive, ci, pi, source in groups:
      for context in cfg['contexts']:
        key = lambda count, solver: (f'naive-{context}-{count}-{solver}' if is_naive else
                                     f'c{ci}-{pi:02d}-{context}-{count}-{solver}')
        group = {(count, solver): load_case(root, key(count, solver))
                 for count in cfg['counts'] for solver in cfg['solvers']}
        for (count, solver), case in group.items():
            suffix = key(count, solver)
            y0, meta0 = initialize(source['x'][ci, pi], source['F'][ci, pi], source['capacities'])
            update('source_equality', not np.array_equal(case['phase0_state'][0], y0))
            update('source_equality', not np.array_equal(case['source_GNRE'], source['x'][ci, pi]))
            update('source_equality', not np.array_equal(case['source_F'], source['F'][ci, pi]))
            update('source_equality', not np.array_equal(case['source_capacities'], source['capacities']))
            last_y, last_meta, previous_eq = None, None, None
            for phase, (start, end) in enumerate(zip(cfg['segments'][:-1], cfg['segments'][1:])):
                pre = f'phase{phase}_'
                y, z = case[pre + 'state'], case[pre + 'internal_state']
                times, it = case[pre + 'times'], case[pre + 'internal_times']
                if phase:
                    birth = count == 'divided' and start in cfg['division_times']
                    expected, meta = divide(cfg, last_y, last_meta) if birth else (
                        last_y.copy(), {name: value.copy() for name, value in last_meta.items()})
                    boundary = f'boundary{phase-1}_'
                    update('event_mapping', not np.array_equal(expected, y[0]))
                    update('event_mapping', not np.array_equal(case[boundary + 'state_before'], last_y))
                    update('event_mapping', not np.array_equal(case[boundary + 'state_after'], expected))
                    update('event_mapping', float(case[boundary + 'time']) != start)
                    kind = ('division' if birth else 'rewire_start' if context == 'rewired' and start == cfg['rewire_start']
                            else 'rewire_end' if context == 'rewired' and start == cfg['rewire_end'] else 'identity')
                    update('event_mapping', str(case[boundary + 'kind']) != kind)
                    for name, value in last_meta.items():
                        update('event_mapping', not np.array_equal(case[boundary + name + '_before'], value))
                    for name, value in meta.items():
                        update('event_mapping', not np.array_equal(case[boundary + name + '_after'], value))
                    if birth:
                        n0, n1 = len(last_meta['capacities']), len(meta['capacities'])
                        a = last_meta['capacities'][:, None] * last_y[:4*n0].reshape(n0, 4)[:, :3]
                        b = (meta['capacities'][:, None] * expected[:4*n1].reshape(n1, 4)[:, :3]).reshape(n0, 2, 3).sum(1)
                        f0 = last_meta['capacities'] * last_y[4*n0:5*n0]
                        f1 = (meta['capacities'] * expected[4*n1:5*n1]).reshape(n0, 2).sum(1)
                        update('event_conservation', max(abs(a-b).max(), abs(f0-f1).max(),
                            abs(last_meta['capacities'].sum()-meta['capacities'].sum()),
                            abs(last_y[15*n0:16*n0].sum()-expected[15*n1:16*n1].sum())))
                    else:
                        update('boundary', abs(expected-last_y).max())
                else:
                    meta = meta0
                for name, value in meta.items():
                    update('source_equality', not np.array_equal(case[pre + name], value))
                eq = Equations(cfg, meta, context, (start+end)/2)
                n = eq.n
                expected_times = np.arange(round(start/cfg['sample_interval']),
                    round(end/cfg['sample_interval'])+1)*cfg['sample_interval']
                check('sample_clock/' + suffix + '/' + str(phase), not np.array_equal(times, expected_times))
                check('finite/' + suffix + '/' + str(phase), not (np.isfinite(y).all() and np.isfinite(z).all()))
                check('adaptive_clock/' + suffix + '/' + str(phase), not (np.isfinite(it).all()
                    and it[0] == start and it[-1] == end and (np.diff(it) > 0).all()))
                check('shape/' + suffix + '/' + str(phase), y.shape[1:] != (16*n,) or z.shape[1:] != (16*n,))
                upper = invariant_bounds(eq, y[0])
                update('source_equality', not np.array_equal(case[pre + 'physical_upper'], upper))
                update('source_equality', not np.array_equal(case[pre + 'initial'], y[0]))
                for name, value in eq.geometry.items():
                    update('geometry', not np.array_equal(case[pre + 'geometry_' + name], value))
                update('geometry', abs(eq.V @ eq.L).max())
                update('geometry', abs(eq.L.sum(1)).max())
                update('geometry', abs(eq.V[:, None]*eq.L-(eq.V[:, None]*eq.L).T).max())
                for values in [y, z]:
                    update('physical_box', max(0., float((-values[:, :5*n]/upper).max()),
                        float((values[:, :5*n]/upper-1).max())))
                    x = values[:, :4*n].reshape(len(values), n, 4)
                    P = values[:, 7*n:10*n].reshape(len(values), n, 3)
                    D = values[:, 10*n:13*n].reshape(len(values), n, 3)
                    origin = meta['GNR_origin']
                    denominator = np.maximum.reduce([np.broadcast_to(origin, P.shape), abs(P), abs(D)])
                    update('gene_budget', (abs(meta['capacities'][None, :, None]*x[:, :, :3]-origin-P+D)/denominator).max())
                    FP, FD, T = values[:, 13*n:14*n], values[:, 14*n:15*n], values[:, 15*n:16*n]
                    originF = meta['F_origin']
                    denominatorF = np.maximum.reduce([np.broadcast_to(originF, FP.shape), abs(FP), abs(FD), abs(T)])
                    update('ligand_budget', (abs(eq.V*values[:, 4*n:5*n]-originF-FP+FD-T)/denominatorF).max())
                    update('transport_sum', abs(T.sum(-1)).max())
                    Q = values[:, 4*n:5*n] @ eq.V
                    sourceP, sourceD = source['production'][ci, pi], source['degradation'][ci, pi]
                    originQ = source['initial_total'][pi]
                    fullP, fullD = sourceP+FP.sum(-1), sourceD+FD.sum(-1)
                    scale = np.maximum.reduce([np.full_like(fullP, originQ), abs(fullP), abs(fullD)])
                    update('full_history_ligand', (abs(Q-originQ-fullP+fullD)/scale).max())
                    if context == 'shared':
                        update('shared_spread', np.ptp(values[:, 4*n:5*n], axis=-1).max())
                rhs = np.stack([eq.rhs(t, row) for t, row in zip(times, y)])
                signals = np.stack([eq.signal(row) for row in y])
                flows = np.stack([eq.flow(row) for row in y])
                rates = flows * eq.V[None, :]
                update('rhs', abs(rhs-case[pre + 'rhs']).max())
                update('signal', abs(signals-case[pre + 'signal']).max())
                update('flow', abs(flows-case[pre + 'flow']).max())
                update('transport_rate', abs(rates-case[pre + 'transport_rate']).max())
                update('transport_rate_sum', abs(rates.sum(-1)).max())
                if phase:
                    update('signal', abs(case[boundary + 'signal_before']-previous_eq.signal(last_y)).max())
                    update('signal', abs(case[boundary + 'signal_after']-eq.signal(y[0])).max())
                    update('flow', abs(case[boundary + 'flow_before']-previous_eq.flow(last_y)).max())
                    update('flow', abs(case[boundary + 'flow_after']-eq.flow(y[0])).max())
                if bool(case[pre + 'jacobian_probe_present']):
                    update('rhs', abs(case[pre + 'physical_jacobian']
                        - eq.jacobian(start, y[0])[:5*n, :5*n].toarray()).max())
                if solver == 'BDF':
                    other = group[(count, 'Radau')]
                    update('solver_path', abs((y[:, :5*n]-other[pre + 'state'][:, :5*n])/physical_scales(eq)).max())
                last_y, last_meta, previous_eq = y[-1].copy(), meta, eq
            base = group[('undivided', solver)]
            for field in ['times', 'state', 'internal_times', 'internal_state']:
                update('count_prefix', not np.array_equal(case['phase0_' + field], base['phase0_' + field]))
            if context == 'rewired':
                localkey = (f'naive-local-{count}-{solver}' if is_naive else f'c{ci}-{pi:02d}-local-{count}-{solver}')
                local = load_case(root, localkey)
                for phase in [0, 1]:
                    for field in ['times', 'state', 'internal_times', 'internal_state']:
                        update('rewire_prefix', not np.array_equal(case[f'phase{phase}_' + field], local[f'phase{phase}_' + field]))
                del local
            if context == 'common' and compare_parent:
                reference = common_reference(cfg, case, suffix)
                update('reference_path', reference['path'])
                update('reference_window', reference['window'])
            for wi, time in enumerate(cfg['readout_times']):
                phase = int(np.searchsorted(cfg['segments'][1:], time, side='left'))
                pre = f'phase{phase}_'
                n = len(case[pre + 'capacities'])
                hi = round((time-cfg['segments'][phase])/cfg['sample_interval'])
                lo = round((time-cfg['readout_window']-cfg['segments'][phase])/cfg['sample_interval'])
                y = case[pre + 'state']
                GN = ((y[hi, 5*n:7*n]-y[lo, 5*n:7*n])/cfg['readout_window']).reshape(n, 2)
                update('window', abs(GN-case[f'w{wi}_GN']).max())
                update('window', abs(y[hi, :4*n].reshape(n, 4)-case[f'w{wi}_GNRE']).max())
                update('window', abs(y[hi, 4*n:5*n]-case[f'w{wi}_F']).max())
                update('window', abs(case[pre + 'signal'][hi]-case[f'w{wi}_signal']).max())
                update('event_mapping', not np.array_equal(y[hi], case[f'w{wi}_state']))
                update('event_mapping', float(case[f'w{wi}_time']) != time)
                update('event_mapping', int(case[f'w{wi}_phase_index']) != phase)
                for name in meta0:
                    update('event_mapping', not np.array_equal(case[pre + name], case[f'w{wi}_' + name]))
                if solver == 'BDF':
                    update('solver_window', abs((case[f'w{wi}_GN']-group[(count, 'Radau')][f'w{wi}_GN'])/eq.B[:2]).max())
    lim = cfg['limits']
    limits = dict(source_equality=lim['source_equality'], physical_box=lim['physical_box'],
        gene_budget=lim['relative_gene_budget'], ligand_budget=lim['relative_ligand_budget'],
        full_history_ligand=lim['relative_ligand_budget'], transport_sum=lim['transport_conservation'],
        transport_rate_sum=lim['transport_conservation'], shared_spread=lim['shared_spread'],
        rhs=lim['independent_rhs'], signal=0., flow=0., transport_rate=0., geometry=lim['transport_conservation'],
        event_mapping=lim['event_mapping'], event_conservation=lim['event_conservation'], boundary=0.,
        count_prefix=lim['prefix_equality'], rewire_prefix=lim['prefix_equality'], window=lim['independent_window'],
        solver_path=lim['solver_path'], solver_window=lim['solver_window'],
        reference_path=lim['reference_replay'], reference_window=lim['reference_replay'])
    for name, value in maxima.items():
        check(name, value, limits[name])
    return checks


def run(protocol, output):
    from embryo.endogenous_identity import validate
    from benchmarks.stage_response.endogenous_identity_readouts import extract_initial, naive_initial, readouts
    cfg = json.loads(Path(protocol).read_text())
    validate(cfg)
    tasks = plan(cfg)
    phases = len(cfg['segments']) - 1
    if len(tasks) != cfg['maximum_case_paths'] or phases * len(tasks) != cfg['maximum_segments']:
        raise ValueError('Changed bounded trajectory or segment count')
    receipt = REPO / 'docs/endogenous_identity_precheck.json'
    precheck = json.loads(receipt.read_text())
    if not (precheck['passed'] and precheck['new_trajectory_integrations'] == precheck['new_root_searches'] == 0):
        raise ValueError('Qualified source-only precheck required')
    if precheck['protocol_sha256'] != sha(protocol) or precheck['generator_sha256'] != sha(
            REPO / 'benchmarks/stage_response/endogenous_identity_precheck.py'):
        raise ValueError('Changed protocol or source-only precheck generator')
    parent_count = verify_source(cfg)
    if precheck['source_manifest_file_count'] != parent_count:
        raise ValueError('Parent inventory size changed after source-only precheck')
    parent = Path(cfg['source']['root'])
    with np.load(parent / 'initial.npz', allow_pickle=False) as data:
        source_initial = dict(data)
    initial = extract_initial(cfg, source_initial)
    if set(initial) != set(source_initial) or any(not np.array_equal(initial[k], v) for k, v in source_initial.items()):
        raise ValueError('All raw source fields must be copied unchanged without selection')
    naive = naive_initial(cfg)
    root = Path(output)
    root.mkdir(parents=True, exist_ok=False)
    (root / 'cases').mkdir()
    started = time.perf_counter()
    shutil.copyfile(protocol, root / 'registration.json')
    shutil.copyfile(receipt, root / 'precheck.json')
    pins = snapshot_sources([REPO / name for name in source_names(cfg)], REPO, root / 'source')
    write(root / 'sources.json', pins)
    np.savez_compressed(root / 'initial.npz', **initial)
    np.savez_compressed(root / 'naive_initial.npz', **naive)
    write(root / 'launch.json', dict(tasks=tasks, protocol_sha256=sha(root / 'registration.json'),
        python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
        workers=cfg['workers'], threads_per_worker=1, parent_manifest_files=parent_count))
    records = []
    write(root / 'progress.json', dict(phase='continuation', complete=False, completed=0,
        total=len(tasks), elapsed_seconds=time.perf_counter() - started))
    with ProcessPoolExecutor(max_workers=cfg['workers'], mp_context=get_context('spawn')) as pool:
        futures = {pool.submit(worker, cfg, str(root), task): task for task in tasks}
        for future in as_completed(futures):
            try:
                records.append(future.result())
            except Exception as error:
                write(root / 'failure.json', dict(stage='continuation', task=futures[future],
                    error=repr(error), completed=len(records)))
                for pending in futures:
                    pending.cancel()
                raise
            write(root / 'progress.json', dict(phase='continuation', complete=False,
                completed=len(records), total=len(tasks), elapsed_seconds=time.perf_counter() - started))
    continuation_seconds = time.perf_counter() - started
    write(root / 'progress.json', dict(phase='summarizing', complete=False, completed=len(records),
        total=len(tasks), elapsed_seconds=time.perf_counter() - started))
    try:
        checks = physical_checks(cfg, initial, naive, root)
        classified = readouts(cfg, initial, root, precheck)
    except Exception as error:
        write(root / 'failure.json', dict(stage='summarizing', error=repr(error),
            completed=len(records), elapsed_seconds=time.perf_counter() - started))
        raise
    disagreements = classified['solver_decision_disagreements']
    limit = cfg['limits']['solver_decision_disagreements']
    checks.append(dict(name='solver_decision_disagreements', value=int(disagreements),
                       limit=limit, passed=bool(disagreements <= limit)))
    if any(sha(REPO / name) != pin for name, pin in pins.items()):
        raise ValueError('Frozen scientific source changed during execution')
    if verify_source(cfg) != parent_count:
        raise ValueError('Parent source inventory changed during execution')
    result = dict(version=cfg['version'], complete=True, numerical_pass=all(c['passed'] for c in checks),
        checks=checks, numerical_checks=checks, cases=sorted(records, key=lambda r: r['key']),
        trajectory_count=len(tasks), segments=phases * len(tasks), solver_segments=phases * len(tasks),
        elapsed_seconds=time.perf_counter() - started, continuation_seconds=continuation_seconds,
        summary_seconds=time.perf_counter() - started - continuation_seconds,
        source_chemical_preparations=cfg['populations'], new_chemical_preparations=0,
        new_developmental_histories=0, canonical_naive_paths=sum(t['naive'] for t in tasks),
        parent_manifest_files=parent_count, protocol_sha256=sha(root / 'registration.json'))
    result.update(classified)
    result['artifact_hashes'] = {p.name: sha(p) for p in root.iterdir()
        if p.suffix in ['.json', '.npz'] and p.name not in ['progress.json', 'result.json']}
    write(root / 'result.json', result)
    write(root / 'progress.json', dict(phase='complete_audit_pending', complete=False,
        completed=len(records), total=len(tasks), elapsed_seconds=result['elapsed_seconds']))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protocol', default='docs/endogenous_identity_protocol.json')
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    result = run(args.protocol, args.output)
    print(json.dumps(dict(complete=result['complete'], numerical_pass=result['numerical_pass'],
                         elapsed_seconds=result['elapsed_seconds'])))
    raise SystemExit(0 if result['numerical_pass'] else 1)
