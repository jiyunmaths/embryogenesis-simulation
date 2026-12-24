"""Bounded reception-only interventions on every fresh formation endpoint.

This stage does not register or freeze itself: the combined study orchestrator
owns global provenance. It writes only its declared stage directory, preserves
all source cells, and never makes a successful preparation into a new sample.
"""
from __future__ import annotations

import hashlib
import json
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from multiprocessing import get_context
from pathlib import Path

import numpy as np

from embryo.ligand_context_mechanism import MODES
from embryo.noise_formation import activity_bands
from embryo.tristable import TristableCircuit


def clean(value):
    if isinstance(value, np.ndarray): return clean(value.tolist())
    if isinstance(value, np.generic): return clean(value.item())
    if isinstance(value, dict): return {k: clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)): return [clean(v) for v in value]
    if isinstance(value, float) and not np.isfinite(value): raise ValueError('Nonfinite result')
    return value


def write(path, value):
    path = Path(path); temporary = path.with_suffix(path.suffix+'.tmp')
    temporary.write_text(json.dumps(clean(value), indent=2, allow_nan=False)+'\n')
    temporary.replace(path)


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8*1024*1024), b''): digest.update(block)
    return digest.hexdigest()


def plan(cfg):
    return [dict(source_clock=ci, pi=pi, context=mode, count='undivided', solver=solver,
                 key=f'c{ci}-{pi:02d}-{mode}-undivided-{solver}')
            for ci in range(2) for pi in range(cfg['populations'])
            for mode in cfg['mechanism_modes'] for solver in cfg['solvers']]


def worker(cfg, root, task):
    from embryo.ligand_context_mechanism import solve_case
    started = time.perf_counter(); root = Path(root)
    with np.load(root/'initial.npz', allow_pickle=False) as data: initial = dict(data)
    out, diagnostics = solve_case(cfg, initial, task['source_clock'], task['pi'],
                                  task['context'], task['count'], task['solver'])
    path = root/'cases'/(task['key']+'.npz'); np.savez_compressed(path, **out)
    return dict(task, success=True, seconds=time.perf_counter()-started,
                sha256=sha(path), **diagnostics)


def load_case(root, key):
    with np.load(Path(root)/'cases'/(key+'.npz'), allow_pickle=False) as data: return dict(data)


def observations(cfg, initial, root):
    """All-cell observations and source-stable conditional rescue, never targets."""
    P, solvers = cfg['populations'], list(cfg['solvers'])
    B = TristableCircuit(cfg['parameters'], cfg['common_signal']).upper_bounds
    production_floor = cfg['limits']['new_production_ratio']
    records, rows = {}, []
    flags = np.zeros((2, len(solvers), len(MODES), P), bool)
    for ci in range(2):
      for si, solver in enumerate(solvers):
       for pi in range(P):
        group = {mode: load_case(root, f'c{ci}-{pi:02d}-{mode}-undivided-{solver}') for mode in MODES}
        stable = initial['stable_codes'][ci, pi]
        source_codes = initial['source_codes'][ci, -1, pi]
        source_gate = bool(initial['formation_opposing'][ci, pi] and (stable == 0).sum() >= 2 and (stable == 1).sum() >= 2)
        local_bands = [activity_bands(group['local_replay'][f'w{wi}_GN'][:, 0],
                                       group['local_replay'][f'w{wi}_GN'][:, 1], B[:2]) for wi in range(4)]
        native_retained = np.array([all(local_bands[w][a] == stable[a] for w in (1, 2, 3))
                                    if stable[a] in (0, 1) else False for a in range(cfg['cells'])])
        for xi, mode in enumerate(MODES):
            case = group[mode]; n = cfg['cells']
            bands = np.stack([activity_bands(case[f'w{w}_GN'][:, 0], case[f'w{w}_GN'][:, 1], B[:2]) for w in range(4)])
            eligible = (stable == 0) | (stable == 1)
            retained = eligible & (bands[1:] == stable[None, :]).all(0)
            late = eligible & (bands[2:] == stable[None, :]).all(0)
            final = eligible & (bands[3] == stable)
            marker = np.where(stable == 0, 1, 0)
            origin = case['w3_GNR_origin']; production = case['w3_state'][7*n:10*n].reshape(n, 3)
            ratio = production[np.arange(n), marker]/origin[np.arange(n), marker]
            regenerated = retained & (ratio >= production_floor)
            post = case['phase4_state']; start_amount = case['phase4_capacities']*post[0, :4*n].reshape(n, 4)[np.arange(n), marker]
            actual_ratio = (post[-1, 7*n:10*n].reshape(n, 3)-post[0, 7*n:10*n].reshape(n, 3))[np.arange(n), marker]/start_amount
            transition = np.array([[np.sum((source_codes == a) & (bands[-1] == b)) for b in range(4)] for a in range(4)])
            name = f'c{ci}-{pi:02d}-{mode}-undivided-{solver}'
            records[name] = dict(source_clock=ci, preparation=pi, solver=solver, context=mode,
                count='undivided', stable_codes=stable, source_codes=source_codes, eligible=eligible,
                bands_by_window=bands, band_retention=retained, late_profile=late,
                final_profile=final, regenerated_retention=regenerated,
                native_retention=native_retained, retained_rescue=eligible & ~native_retained & retained,
                late_rescue=eligible & ~native_retained & late,
                marker_production_ratio=[float(ratio[a]) if eligible[a] else None for a in range(n)],
                actual_last75_production_ratio=[float(actual_ratio[a]) if eligible[a] else None for a in range(n)],
                endpoint_transition_matrix=transition,
                all_cell_band_counts=np.stack([[(b == a).sum() for a in range(4)] for b in bands]),
                source_formation_gate=source_gate,
                preparation_qualified=bool(source_gate and regenerated[eligible].all()))
            flags[ci, si, xi, pi] = records[name]['preparation_qualified']
       for mode in MODES:
        group = [records[f'c{ci}-{pi:02d}-{mode}-undivided-{solver}'] for pi in range(P)]
        row = dict(source_clock=ci, solver=solver, context=mode, count='undivided', all_preparations=P,
                   all_source_cells=P*cfg['cells'], preparation_qualified=sum(g['preparation_qualified'] for g in group))
        for code, label in ((0, 'N'), (1, 'G')):
            row[label+'_stable_origins'] = sum(int((g['stable_codes'] == code).sum()) for g in group)
            for field in ('band_retention', 'late_profile', 'final_profile', 'regenerated_retention', 'native_retention', 'retained_rescue', 'late_rescue'):
                row[label+'_'+field] = sum(int(g[field][g['stable_codes'] == code].sum()) for g in group)
        row['endpoint_transition_matrix'] = sum((g['endpoint_transition_matrix'] for g in group), np.zeros((4, 4), int))
        rows.append(row)
    robust_rows = [dict(context=mode, all_preparations=P,
                        both_source_and_solver_count=int(flags[:, :, xi].all((0, 1)).sum()),
                        both_source_and_solver_ids=np.flatnonzero(flags[:, :, xi].all((0, 1))).tolist())
                   for xi, mode in enumerate(MODES)]
    disagreements, source_disagreements = [], []
    for ci in range(2):
      for pi in range(P):
       for mode in MODES:
        pair = [records[f'c{ci}-{pi:02d}-{mode}-undivided-{s}'] for s in solvers]
        for field in ('bands_by_window', 'band_retention', 'late_profile', 'regenerated_retention'):
            if not np.array_equal(pair[0][field], pair[1][field]):
                disagreements.append(dict(source_clock=ci, preparation=pi, context=mode, field=field))
    for solver in solvers:
      for pi in range(P):
       for mode in MODES:
        pair = [records[f'c{ci}-{pi:02d}-{mode}-undivided-{solver}'] for ci in range(2)]
        for field in ('stable_codes', 'bands_by_window', 'band_retention', 'late_profile', 'regenerated_retention'):
            if not np.array_equal(pair[0][field], pair[1][field]):
                source_disagreements.append(dict(solver=solver, preparation=pi, context=mode, field=field))
    effects = paired_contrasts(flags, solvers, P)
    return dict(records=records, rows=rows, robust_rows=robust_rows,
                solver_decision_disagreements=len(disagreements), solver_mismatches=disagreements,
                source_decision_disagreements=len(source_disagreements), source_mismatches=source_disagreements,
                **effects)


def paired_contrasts(flags, solvers, populations):
    """Prespecified preparation-level effect criterion; replicas do not add n."""
    flags = np.asarray(flags, bool)
    if flags.shape != (2, len(solvers), len(MODES), populations) or populations < 2:
        raise ValueError('Both clocks/solvers and every preparation required')
    rows, robust, disagreements = [], [], []
    for intervention in ('local_mean_replay', 'local_floor_replay'):
        contrast = intervention+'-local_replay'; group = []
        for ci in range(2):
          for si, solver in enumerate(solvers):
            a = flags[ci, si, MODES.index(intervention)]
            b = flags[ci, si, MODES.index('local_replay')]
            delta = a.astype(float)-b
            mean = float(delta.mean()); se = float(delta.std(ddof=1)/np.sqrt(populations))
            resolved = bool(abs(mean) >= .25 and abs(mean) > 2*se)
            row = dict(contrast=contrast, source_clock=ci, solver=solver, all_preparations=populations,
                       intervention_ids=np.flatnonzero(a).tolist(), reference_ids=np.flatnonzero(b).tolist(),
                       gained_ids=np.flatnonzero(a & ~b).tolist(), lost_ids=np.flatnonzero(~a & b).tolist(),
                       paired_mean=mean, paired_SE=se, resolved=resolved,
                       direction=int(np.sign(mean)), decision=int(np.sign(mean)) if resolved else 0)
            rows.append(row); group.append(row)
        agrees = len({(g['direction'], g['decision']) for g in group}) == 1
        if not agrees: disagreements.append(contrast)
        robust.append(dict(contrast=contrast, all_preparations=populations,
                           source_solver_agreement=agrees,
                           resolved=agrees and all(g['resolved'] for g in group),
                           direction=group[0]['direction'] if agrees else None))
    return dict(paired_contrasts=rows, robust_paired_contrasts=robust,
                paired_effect_decision_disagreements=len(disagreements),
                paired_effect_mismatches=disagreements)


def physical_checks(cfg, initial, root):
    """Producer checks; independent audit separately rebuilds rates and budgets."""
    from embryo.ligand_context_mechanism import Equations, initialize
    maxima = {k: 0. for k in ('source', 'finite', 'physical_box', 'gene_budget', 'ligand_budget',
        'global_history_ligand', 'exchange_sum', 'rhs', 'signal', 'identity_event', 'solver_path',
        'solver_window', 'native_replay', 'shared_replay', 'parent_replay', 'parent_window')}
    def update(name, value):
        value = float(value)
        if not np.isfinite(value): raise ValueError('Nonfinite numerical diagnostic '+name)
        maxima[name] = max(maxima[name], value)
    B = TristableCircuit(cfg['parameters'], cfg['common_signal']).upper_bounds
    n = cfg['cells']; scales = np.r_[np.tile(B, n), np.full(n, cfg['common_signal'])]
    for ci in range(2):
      for pi in range(cfg['populations']):
       y0, meta = initialize(initial['x'][ci, pi], initial['F'][ci, pi], initial['capacities'])
       for mode in MODES:
        group = {s: load_case(root, f'c{ci}-{pi:02d}-{mode}-undivided-{s}') for s in cfg['solvers']}
        for solver, case in group.items():
            eq = Equations(cfg, meta, mode)
            for label, offset in (('', eq.block), ('donor_', 0)):
                update('source', not np.array_equal(case[label+'phase0_state'][0], y0[offset:offset+eq.block]))
            reference = None
            if cfg.get('source', {}).get('root'):
                context = 'shared' if mode == 'shared_replay' else 'local'
                reference = load_case(cfg['source']['root'], f'c{ci}-{pi:02d}-{context}-undivided-{solver}')
            for phase in range(len(cfg['segments'])-1):
                pre = f'phase{phase}_'; times = case[pre+'times']
                paired = np.c_[case['donor_'+pre+'state'], case[pre+'state']]
                expected_rhs = np.stack([eq.rhs(t, row) for t, row in zip(times, paired)])
                update('rhs', abs(expected_rhs-np.c_[case['donor_'+pre+'rhs'], case[pre+'rhs']]).max())
                update('signal', abs(np.stack([eq.signal(row) for row in paired])-case[pre+'signal']).max())
                for label in ('', 'donor_'):
                    for field in ('state', 'internal_state'):
                        z = case[label+pre+field]
                        update('finite', not np.isfinite(z).all())
                        upper = case[label+pre+'physical_upper']
                        update('physical_box', max(0., float((-z[:, :5*n]/upper).max()), float((z[:, :5*n]/upper-1).max())))
                        x = z[:, :4*n].reshape(len(z), n, 4)
                        P, D = z[:, 7*n:10*n].reshape(len(z), n, 3), z[:, 10*n:13*n].reshape(len(z), n, 3)
                        den = np.maximum.reduce([np.broadcast_to(meta['GNR_origin'], P.shape), abs(P), abs(D)])
                        update('gene_budget', (abs(meta['capacities'][None, :, None]*x[:, :, :3]-meta['GNR_origin']-P+D)/den).max())
                        FP, FD, T = z[:, 13*n:14*n], z[:, 14*n:15*n], z[:, 15*n:16*n]
                        fden = np.maximum.reduce([np.broadcast_to(meta['F_origin'], FP.shape), abs(FP), abs(FD), abs(T)])
                        update('ligand_budget', (abs(meta['capacities']*z[:, 4*n:5*n]-meta['F_origin']-FP+FD-T)/fden).max())
                        update('exchange_sum', abs(T.sum(-1)).max())
                        Q = z[:, 4*n:5*n]@meta['capacities']; Q0 = initial['initial_total'][pi]
                        totalP, totalD = initial['production'][ci, pi]+FP.sum(-1), initial['degradation'][ci, pi]+FD.sum(-1)
                        den = np.maximum.reduce([np.full_like(totalP, Q0), abs(totalP), abs(totalD)])
                        update('global_history_ligand', (abs(Q-Q0-totalP+totalD)/den).max())
                    if phase:
                        update('identity_event', not np.array_equal(case[label+f'boundary{phase-1}_state_before'], case[label+f'boundary{phase-1}_state_after']))
                    if solver == 'BDF': update('solver_path', abs((case[label+pre+'state'][:, :5*n]-group['Radau'][label+pre+'state'][:, :5*n])/scales).max())
                if mode == 'local_replay': update('native_replay', abs((case[pre+'state'][:, :5*n]-case['donor_'+pre+'state'][:, :5*n])/scales).max())
                if mode == 'shared_replay': update('shared_replay', abs((case[pre+'state'][:, :4*n]-case['donor_'+pre+'state'][:, :4*n])/scales[:4*n]).max())
                if reference is not None: update('parent_replay', abs((case['donor_'+pre+'state'][:, :5*n]-reference[pre+'state'][:, :5*n])/scales).max())
            if solver == 'BDF':
                for w in range(4):
                    for label in ('', 'donor_'): update('solver_window', abs((case[label+f'w{w}_GN']-group['Radau'][label+f'w{w}_GN'])/B[:2]).max())
            if reference is not None:
                for w in range(4): update('parent_window', abs((case[f'donor_w{w}_GN']-reference[f'w{w}_GN'])/B[:2]).max())
    lim = cfg['limits']
    limits = dict(source=lim['source_equality'], finite=0., physical_box=lim['physical_box'],
                  gene_budget=lim['relative_gene_budget'], ligand_budget=lim['relative_ligand_budget'],
                  global_history_ligand=lim['relative_ligand_budget'], exchange_sum=lim['transport_conservation'],
                  rhs=lim['independent_rhs'], signal=lim['independent_rhs'], identity_event=lim['event_mapping'],
                  solver_path=lim['solver_path'], solver_window=lim['solver_window'],
                  native_replay=lim['reference_replay'], shared_replay=lim['reference_replay'],
                  parent_replay=lim['parent_path'], parent_window=lim['parent_window'])
    checks = [dict(name=k, value=v, limit=limits[k], passed=bool(v <= limits[k])) for k, v in maxima.items()]
    return dict(maxima=maxima, checks=checks, passed=all(c['passed'] for c in checks))


def produce_stage(cfg, root, initial, progress=None):
    """Run one frozen stage without touching global registration/source files."""
    from embryo.ligand_context_mechanism import validate
    validate(cfg); root = Path(root); root.mkdir(parents=True, exist_ok=True)
    if (root/'result.json').exists() or (root/'cases').exists(): raise FileExistsError('Stage already exists')
    (root/'cases').mkdir(); np.savez_compressed(root/'initial.npz', **initial)
    tasks, finished = plan(cfg), []; started = time.perf_counter()
    with ProcessPoolExecutor(max_workers=cfg['workers'], mp_context=get_context('spawn')) as pool:
        jobs = {pool.submit(worker, cfg, str(root), task): task for task in tasks}
        for future in as_completed(jobs):
            finished.append(future.result())
            if progress is not None: progress('causal', len(finished), len(tasks))
    integration_seconds = time.perf_counter()-started
    numerical = physical_checks(cfg, initial, root)
    obs = observations(cfg, initial, root)
    categorical = [dict(name=name, value=obs[name], limit=cfg['limits'][name],
                         passed=obs[name] <= cfg['limits'][name])
                   for name in ('solver_decision_disagreements', 'paired_effect_decision_disagreements')]
    numerical['checks'].extend(categorical)
    numerical['passed'] = all(c['passed'] for c in numerical['checks'])
    result = dict(complete=len(finished) == len(tasks), numerical_pass=numerical['passed'],
        case_count=len(tasks), segment_count=len(tasks)*(len(cfg['segments'])-1),
        cases=sorted(finished, key=lambda x: x['key']), numerical=numerical,
        integration_seconds=integration_seconds, **obs)
    result['wall_seconds'] = time.perf_counter()-started
    write(root/'result.json', result)
    return result


def run(cfg, root, initial=None, progress=None):
    if initial is None:
        with np.load(Path(cfg['source']['root'])/'initial.npz', allow_pickle=False) as data: initial = dict(data)
    return produce_stage(cfg, root, initial, progress)
