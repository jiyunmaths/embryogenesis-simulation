"""Registered all-preparation factorial recovery after a neighbor challenge."""
from __future__ import annotations

import hashlib
import json
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from multiprocessing import get_context
from pathlib import Path

import numpy as np

from embryo.neighbor_recovery_factorial import CONTEXTS, prechallenge_window, source_context
from embryo.noise_formation import activity_bands
from embryo.tristable import TristableCircuit


def clean(value):
    if isinstance(value, np.ndarray): return clean(value.tolist())
    if isinstance(value, np.generic): return clean(value.item())
    if isinstance(value, dict): return {k: clean(v) for k, v in value.items()}
    if isinstance(value, (tuple, list)): return [clean(v) for v in value]
    if isinstance(value, float) and not np.isfinite(value): raise ValueError('Nonfinite result')
    return value


def write(path, value):
    path = Path(path); temp = path.with_suffix(path.suffix+'.tmp')
    temp.write_text(json.dumps(clean(value), indent=2, allow_nan=False)+'\n'); temp.replace(path)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8*1024*1024), b''): h.update(block)
    return h.hexdigest()


def load(path):
    with np.load(path, allow_pickle=False) as data: return dict(data)


def plan(cfg):
    return [dict(source_clock=ci, pi=pi, context=context, solver=solver,
                 key=f'c{ci}-{pi:02d}-{context}-{solver}')
            for ci in range(2) for pi in range(cfg['populations'])
            for context in cfg['contexts'] for solver in cfg['solvers']]


def parent_path(cfg, task, context=None):
    ctx = source_context(task['context']) if context is None else context
    return Path(cfg['references']['endogenous']['root'])/'cases'/f'c{task["source_clock"]}-{task["pi"]:02d}-{ctx}-divided-{task["solver"]}.npz'


def prefix_observations(cfg, stable, challenged, native):
    """Freeze risk before future recovery outcomes; never select old successes."""
    B = TristableCircuit(cfg['parameters'], cfg['common_signal']).upper_bounds
    if not (np.array_equal(challenged['w1_ancestor'], native['w1_ancestor']) and
            np.array_equal(challenged['w1_path'], native['w1_path'])):
        raise ValueError('A physical lineage-matched native prefix is required')
    ancestor = native['w1_ancestor']; n = len(stable)
    codes75 = activity_bands(*prechallenge_window(native).T, B[:2])
    code_native = activity_bands(*native['w1_GN'].T, B[:2])
    code_challenge = activity_bands(*challenged['w1_GN'].T, B[:2])
    displacement = np.sqrt(np.mean(((challenged['w1_GN']-native['w1_GN'])/B[:2])**2, axis=-1))
    stable = np.asarray(stable)
    flags = {key: np.zeros(n, bool) for key in ('stable_origin', 'prechallenge_native_original',
        'native100_original', 'effective_challenge', 'loss_any', 'loss_all', 'eligible', 'eligible_all_loss')}
    minimum_displacement = np.zeros(n)
    for a, code in enumerate(stable):
        take = ancestor == a
        if not take.any(): raise ValueError('Every original ancestor must be present')
        minimum_displacement[a] = displacement[take].min()
        if code not in (0, 1): continue
        flags['stable_origin'][a] = True
        flags['prechallenge_native_original'][a] = bool((codes75[take] == code).all())
        flags['native100_original'][a] = bool((code_native[take] == code).all())
        flags['effective_challenge'][a] = bool((displacement[take] >= cfg['limits']['response_floor']).all())
        flags['loss_any'][a] = bool((code_challenge[take] != code).any())
        flags['loss_all'][a] = bool((code_challenge[take] != code).all())
        base = flags['prechallenge_native_original'][a] and flags['native100_original'][a] and flags['effective_challenge'][a]
        flags['eligible'][a] = base and flags['loss_any'][a]
        flags['eligible_all_loss'][a] = base and flags['loss_all'][a]
    return dict(source_codes=stable.copy(), **flags, minimum_GN_RMS_displacement=minimum_displacement,
                native65_75_codes=codes75, native100_codes=code_native, challenged100_codes=code_challenge)


def worker(cfg, root, task):
    from embryo.neighbor_recovery_factorial import solve_case
    started = time.perf_counter(); path = parent_path(cfg, task); source = load(path)
    out, diagnostics = solve_case(cfg, source, task['context'], task['solver'],
                                  probe=task['source_clock'] == 0 and task['pi'] == 0)
    destination = Path(root)/'cases'/(task['key']+'.npz'); np.savez_compressed(destination, **out)
    return dict(task, success=True, seconds=time.perf_counter()-started, parent_path=str(path),
                parent_sha256=sha(path), sha256=sha(destination), **diagnostics)


def paired_effects(flags, risk, solvers, P):
    rows, robust, mismatches = [], [], []
    terms = [('restore_birth-maintain_birth', {'restore_birth': 1, 'maintain_birth': -1}),
             ('restore_no_birth-maintain_no_birth', {'restore_no_birth': 1, 'maintain_no_birth': -1}),
             ('restore_birth-restore_no_birth', {'restore_birth': 1, 'restore_no_birth': -1}),
             ('maintain_birth-maintain_no_birth', {'maintain_birth': 1, 'maintain_no_birth': -1}),
             ('restoration_x_birth', {'restore_birth': 1, 'maintain_birth': -1,
                                      'restore_no_birth': -1, 'maintain_no_birth': 1})]
    for scope in ('prefix_risk_primary', 'all24_secondary'):
     for name, weights in terms:
        group = []
        for ci in range(2):
          for si, solver in enumerate(solvers):
            mask = risk[ci, si] if scope == 'prefix_risk_primary' else np.ones(P, bool)
            delta = sum(weight*flags[ci, si, CONTEXTS.index(ctx)].astype(float) for ctx, weight in weights.items())[mask]
            estimable = len(delta) >= 2
            mean = float(delta.mean()) if estimable else None
            se = float(delta.std(ddof=1)/np.sqrt(len(delta))) if estimable else None
            resolved = bool(estimable and abs(mean) >= .25 and abs(mean) > 2*se)
            direction = int(np.sign(mean)) if estimable else None
            row = dict(contrast=name, analysis=scope, source_clock=ci, solver=solver, all_preparations=P,
                effect_units=len(delta), effect_preparation_ids=np.flatnonzero(mask), estimable=estimable,
                paired_differences=delta, paired_mean=mean, paired_SE=se, resolved=resolved,
                direction=direction, decision=direction if resolved else (0 if estimable else None))
            rows.append(row); group.append(row)
        agrees = len({(r['direction'], r['decision']) for r in group}) == 1
        if not agrees: mismatches.append(scope+'/'+name)
        robust.append(dict(contrast=name, analysis=scope, source_solver_agreement=agrees,
            resolved=agrees and all(r['resolved'] for r in group),
            direction=group[0]['direction'] if agrees else None, all_preparations=P))
    return dict(paired_effects=rows, robust_paired_effects=robust,
                paired_effect_decision_disagreements=len(mismatches), paired_effect_mismatches=mismatches)


def observations(cfg, initial, root):
    P, n0, solvers, lim = cfg['populations'], cfg['cells'], list(cfg['solvers']), cfg['limits']
    B = TristableCircuit(cfg['parameters'], cfg['common_signal']).upper_bounds
    records, prefix_records, rows = {}, {}, []
    prep_flags = {label: np.zeros((2, len(solvers), len(CONTEXTS), P), bool) for label in ('G', 'N', 'all')}
    risk_preparations = {label: np.zeros((2, len(solvers), P), bool) for label in ('G', 'N')}
    for ci in range(2):
      for si, solver in enumerate(solvers):
       for pi in range(P):
        task = dict(source_clock=ci, pi=pi, context='restore_birth', solver=solver)
        challenged, native = [load(parent_path(cfg, task, context)) for context in ('rewired', 'local')]
        source = initial['stable_codes'][ci, pi]
        prefix = prefix_observations(cfg, source, challenged, native)
        prefix_records[f'c{ci}-{pi:02d}-{solver}'] = prefix
        for label, code in (('G', 1), ('N', 0)):
            risk_preparations[label][ci, si, pi] = bool((prefix['eligible'] & (source == code)).any())
        group = {ctx: load(Path(root)/'cases'/f'c{ci}-{pi:02d}-{ctx}-{solver}.npz') for ctx in CONTEXTS}
        for xi, ctx in enumerate(CONTEXTS):
            case = group[ctx]; sham = group['native_birth' if ctx.endswith('_birth') and not ctx.endswith('_no_birth') else 'native_no_birth']
            bands = [activity_bands(*case[f'w{wi}_GN'].T, B[:2]) for wi in range(3)]
            sham_bands = [activity_bands(*sham[f'w{wi}_GN'].T, B[:2]) for wi in range(3)]
            n = len(case['w2_capacities']); state = case['w2_state']; Pfinal = state[7*n:10*n].reshape(n, 3)
            start = case['phase4_state'][0]
            ratio100 = np.zeros(n0); ratio125 = np.zeros(n0); distance = np.zeros(n0)
            flags = {k: np.zeros(n0, bool) for k in ('own_band_late', 'native_sham_late', 'proximity',
                'return_to_native', 'regeneration100', 'regeneration125', 'regenerated_return',
                'eligible_band_recovery', 'eligible_return', 'eligible_regenerated_return',
                'late_sham_failure', 'retained_through_challenge')}
            for a, code in enumerate(source):
                ds = []
                for wi in (1, 2):
                    if not (np.array_equal(case[f'w{wi}_ancestor'], sham[f'w{wi}_ancestor']) and
                            np.array_equal(case[f'w{wi}_path'], sham[f'w{wi}_path'])):
                        raise ValueError('Count-matched native lineages required')
                    take = case[f'w{wi}_ancestor'] == a
                    ds.extend(np.sqrt(np.mean(((case[f'w{wi}_GNRE'][take]-sham[f'w{wi}_GNRE'][take])/B)**2, axis=-1)))
                distance[a] = max(ds)
                if code not in (0, 1): continue
                marker = 1 if code == 0 else 0; take = case['w2_ancestor'] == a
                ratio100[a] = ((Pfinal-case['w2_recovery_P_origin'])[take, marker]/
                               case['w2_recovery_GNR_origin'][take, marker]).min()
                P125 = start[7*n:10*n].reshape(n, 3)
                amount125 = case['phase4_capacities']*start[:4*n].reshape(n, 4)[:, marker]
                ratio125[a] = ((Pfinal-P125)[take, marker]/amount125[take]).min()
                flags['own_band_late'][a] = all((bands[wi][case[f'w{wi}_ancestor'] == a] == code).all() for wi in (1, 2))
                flags['native_sham_late'][a] = all((sham_bands[wi][sham[f'w{wi}_ancestor'] == a] == code).all() for wi in (1, 2))
                flags['proximity'][a] = distance[a] <= lim['return_distance']
                flags['return_to_native'][a] = flags['own_band_late'][a] and flags['native_sham_late'][a] and flags['proximity'][a]
                flags['regeneration100'][a] = ratio100[a] >= lim['new_production_ratio']
                flags['regeneration125'][a] = ratio125[a] >= lim['new_production_ratio']
                flags['regenerated_return'][a] = flags['return_to_native'][a] and flags['regeneration100'][a] and flags['regeneration125'][a]
                flags['eligible_band_recovery'][a] = prefix['eligible'][a] and flags['own_band_late'][a]
                flags['eligible_return'][a] = prefix['eligible'][a] and flags['return_to_native'][a]
                flags['eligible_regenerated_return'][a] = prefix['eligible'][a] and flags['regenerated_return'][a]
                flags['late_sham_failure'][a] = prefix['eligible'][a] and not flags['native_sham_late'][a]
                flags['retained_through_challenge'][a] = bool((bands[0][case['w0_ancestor'] == a] == code).all())
            key = f'c{ci}-{pi:02d}-{ctx}-{solver}'
            rec = dict(source_clock=ci, preparation=pi, solver=solver, context=ctx, source_codes=source,
                eligible=prefix['eligible'], eligible_all_loss=prefix['eligible_all_loss'], **flags,
                max_descendant_GNRE_RMS=distance,
                min_post100_production_ratio=[float(ratio100[a]) if source[a] in (0, 1) else None for a in range(n0)],
                min_post125_production_ratio=[float(ratio125[a]) if source[a] in (0, 1) else None for a in range(n0)],
                bands_by_window=bands, all_cell_band_counts=[[(c == code).sum() for code in range(4)] for c in bands])
            for label, code in (('N', 0), ('G', 1), ('all', None)):
                risk = prefix['eligible'] & (np.isin(source, [0, 1]) if code is None else source == code)
                flag = bool(risk.any() and flags['regenerated_return'][risk].all())
                prep_flags[label][ci, si, xi, pi] = flag
                rec[label+'_risk_count'] = int(risk.sum()); rec[label+'_preparation_flag'] = flag
            records[key] = rec
       for ctx in CONTEXTS:
        group = [records[f'c{ci}-{pi:02d}-{ctx}-{solver}'] for pi in range(P)]
        row = dict(source_clock=ci, solver=solver, context=ctx, all_preparations=P)
        for code, label in ((0, 'N'), (1, 'G')):
            row[label+'_source_origins'] = sum(int((r['source_codes'] == code).sum()) for r in group)
            for field in ('eligible', 'eligible_all_loss', *flags):
                row[label+'_'+field] = sum(int(r[field][r['source_codes'] == code].sum()) for r in group)
            row[label+'_risk_preparation_count'] = sum(r[label+'_risk_count'] > 0 for r in group)
            row[label+'_preparation_count'] = sum(r[label+'_preparation_flag'] for r in group)
        row['all_cell_counts_by_window'] = [sum((np.asarray(r['all_cell_band_counts'][wi]) for r in group), np.zeros(4, int)) for wi in range(3)]
        rows.append(row)
    robust = [dict(context=ctx, profile=label, all_preparations=P,
        both_source_solver_count=int(prep_flags[label][:, :, xi].all((0, 1)).sum()),
        both_source_solver_ids=np.flatnonzero(prep_flags[label][:, :, xi].all((0, 1))).tolist())
        for xi, ctx in enumerate(CONTEXTS) for label in ('G', 'N', 'all')]
    mismatches = []
    for ci in range(2):
      for pi in range(P):
       for ctx in CONTEXTS:
        pair = [records[f'c{ci}-{pi:02d}-{ctx}-{solver}'] for solver in solvers]
        for field in ('eligible', 'eligible_all_loss', 'own_band_late', 'return_to_native', 'regenerated_return', 'bands_by_window'):
            arrays = pair[0][field], pair[1][field]
            equal = all(np.array_equal(a, b) for a, b in zip(*arrays)) if field == 'bands_by_window' else np.array_equal(*arrays)
            if not equal: mismatches.append(dict(source_clock=ci, preparation=pi, context=ctx, field=field))
    return dict(records=records, prefix_records=prefix_records, rows=rows, robust_rows=robust,
        preparation_flags=prep_flags, solver_decision_disagreements=len(mismatches), solver_mismatches=mismatches,
        risk_preparations=risk_preparations,
        N_effect_status=dict(estimable=bool((risk_preparations['N'].sum(-1) >= 2).all()),
            prefix_risk_counts=risk_preparations['N'].sum(-1),
            paired_mean=None, paired_SE=None, reason='No estimable N risk contrast; no eligible N preparation is not evidence of no N effect.'),
        **paired_effects(prep_flags['G'], risk_preparations['G'], solvers, P))


def physical_checks(cfg, root):
    from embryo.neighbor_recovery_factorial import equations
    maxima = {k: 0. for k in ('checkpoint', 'finite', 'physical_box', 'gene_budget', 'ligand_budget', 'transport_sum',
        'solver_path', 'solver_window', 'parent_path', 'parent_window', 'parent_full_state')}
    def update(key, value):
        value = float(value)
        if not np.isfinite(value): raise ValueError('Nonfinite gate '+key)
        maxima[key] = max(maxima[key], value)
    B = TristableCircuit(cfg['parameters'], cfg['common_signal']).upper_bounds
    for ci in range(2):
      for pi in range(cfg['populations']):
       for ctx in CONTEXTS:
        group = {s: load(Path(root)/'cases'/f'c{ci}-{pi:02d}-{ctx}-{s}.npz') for s in cfg['solvers']}
        for solver, case in group.items():
            task = dict(source_clock=ci, pi=pi, context=ctx, solver=solver)
            old = load(parent_path(cfg, task))
            update('checkpoint', not np.array_equal(case['checkpoint_state'], old['phase2_state'][-1]))
            for phase in (3, 4):
                pre = f'phase{phase}_'; n = len(case[pre+'capacities']); V = case[pre+'capacities']
                scale = np.r_[np.tile(B, n), np.full(n, cfg['common_signal'])]
                for field in ('state', 'internal_state'):
                    y = case[pre+field]; upper = case[pre+'physical_upper']
                    update('finite', not np.isfinite(y).all())
                    update('physical_box', max(0., (-y[:, :5*n]/upper).max(), (y[:, :5*n]/upper-1).max()))
                    x = y[:, :4*n].reshape(len(y), n, 4)
                    P, D = [y[:, a*n:b*n].reshape(len(y), n, 3) for a, b in ((7, 10), (10, 13))]
                    origin = case[pre+'GNR_origin']; den = np.maximum.reduce([np.broadcast_to(origin, P.shape), abs(P), abs(D)])
                    update('gene_budget', abs((V[None, :, None]*x[:, :, :3]-origin-P+D)/den).max())
                    FP, FD, T = [y[:, a*n:b*n] for a, b in ((13, 14), (14, 15), (15, 16))]
                    originF = case[pre+'F_origin']; denF = np.maximum.reduce([np.broadcast_to(originF, FP.shape), abs(FP), abs(FD), abs(T)])
                    update('ligand_budget', abs((V*y[:, 4*n:5*n]-originF-FP+FD-T)/denF).max())
                    update('transport_sum', abs(T.sum(-1)).max())
                if solver == 'BDF': update('solver_path', abs((case[pre+'state'][:, :5*n]-group['Radau'][pre+'state'][:, :5*n])/scale).max())
                if ctx in ('restore_birth', 'native_birth'):
                    update('parent_path', abs((case[pre+'state'][:, :5*n]-old[pre+'state'][:, :5*n])/scale).max())
                    update('parent_full_state', abs((case[pre+'state']-old[pre+'state'])/np.maximum(1., abs(old[pre+'state']))).max())
            for wi, oldwi in ((1, 2), (2, 3)):
                if solver == 'BDF': update('solver_window', abs((case[f'w{wi}_GN']-group['Radau'][f'w{wi}_GN'])/B[:2]).max())
                if ctx in ('restore_birth', 'native_birth'): update('parent_window', abs((case[f'w{wi}_GN']-old[f'w{oldwi}_GN'])/B[:2]).max())
    lim = cfg['limits']; limits = dict(checkpoint=lim['checkpoint_equality'], finite=0., physical_box=lim['physical_box'],
        gene_budget=lim['relative_gene_budget'], ligand_budget=lim['relative_ligand_budget'], transport_sum=lim['transport_conservation'],
        solver_path=lim['solver_path'], solver_window=lim['solver_window'], parent_path=lim['parent_path'],
        parent_window=lim['parent_window'], parent_full_state=lim['reference_replay'])
    checks = [dict(name=k, value=v, limit=limits[k], passed=v <= limits[k]) for k, v in maxima.items()]
    return dict(maxima=maxima, checks=checks, passed=all(r['passed'] for r in checks))


def produce_stage(cfg, root, progress=None):
    """Write only the supplied stage root; the caller owns global freezing."""
    from embryo.neighbor_recovery_factorial import validate
    validate(cfg); root = Path(root)
    if root.exists(): raise FileExistsError(root)
    (root/'cases').mkdir(parents=True)
    initial = load(Path(cfg['references']['endogenous']['root'])/'initial.npz')
    np.savez_compressed(root/'initial.npz', **initial)
    tasks, finished = plan(cfg), []; started = time.perf_counter()
    with ProcessPoolExecutor(max_workers=cfg['workers'], mp_context=get_context('spawn')) as pool:
        pending = [pool.submit(worker, cfg, str(root), task) for task in tasks]
        for future in as_completed(pending):
            finished.append(future.result())
            if progress: progress('recovery', len(finished), len(tasks))
    integration_seconds = time.perf_counter()-started
    numerical, obs = physical_checks(cfg, root), observations(cfg, initial, root)
    for name in ('solver_decision_disagreements', 'paired_effect_decision_disagreements'):
        numerical['checks'].append(dict(name=name, value=obs[name], limit=cfg['limits'][name], passed=obs[name] <= cfg['limits'][name]))
    numerical['passed'] = all(r['passed'] for r in numerical['checks'])
    result = dict(complete=len(finished) == len(tasks), numerical_pass=numerical['passed'],
        case_count=len(tasks), segment_count=2*len(tasks), cases=sorted(finished, key=lambda r: r['key']),
        numerical=numerical, integration_seconds=integration_seconds, **obs,
        elapsed_seconds=time.perf_counter()-started, new_independent_preparations=0)
    write(root/'result.json', result)
    return result
