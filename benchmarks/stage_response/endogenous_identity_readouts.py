"""Fixed observations for closed-population identity continuations.

Every mother and descendant is retained. Conditional stable-origin fractions
never replace the preparation denominator or enter the kinetic equations.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from embryo.noise_formation import activity_bands
from embryo.tristable import TristableCircuit


FLAGS = ['band_retention', 'regenerated_retention', 'inheritance',
         'local_reference_stable', 'return_to_local', 'effective_context_challenge']


def bounds(cfg):
    return TristableCircuit(cfg['parameters'], cfg['common_signal']).upper_bounds


def extract_initial(cfg, source_initial, source_result=None):
    """Copy the entire raw parent inventory, without reselecting any cell."""
    initial = {name: np.asarray(value).copy() for name, value in source_initial.items()}
    n, P = cfg['cells'], cfg['populations']
    expected = {'x': (2, P, n, 4), 'F': (2, P, n), 'stable_codes': (2, P, n),
                'formation_opposing': (2, P), 'capacities': (n,)}
    if any(initial[name].shape != shape for name, shape in expected.items()):
        raise ValueError('Both complete raw source clocks and all ancestors required')
    return initial


def naive_initial(cfg):
    n = cfg['cells']
    return dict(x=np.broadcast_to(cfg['initial_cell'], (2, 1, n, 4)).copy(),
        F=np.full((2, 1, n), cfg['common_signal']), capacities=np.ones(n),
        ids=np.array([0]), source_dt=np.array([0., 0.]),
        source_windows=np.broadcast_to(np.asarray(cfg['initial_cell'])[:2],
                                       (2, 3, 1, n, 2)).copy(),
        source_codes=np.full((2, 3, 1, n), 2, dtype=np.int64),
        stable_codes=np.full((2, 1, n), -1, dtype=np.int64),
        formation_opposing=np.zeros((2, 1), bool),
        production=np.zeros((2, 1)), degradation=np.zeros((2, 1)),
        initial_total=np.array([n * cfg['common_signal']]))


def key(ci, pi, context, count, solver):
    return f'c{ci}-{pi:02d}-{context}-{count}-{solver}'


def load_case(root, name):
    with np.load(Path(root) / 'cases' / (name + '.npz'), allow_pickle=False) as data:
        # Phase4 is the final75-unit constant-dimension interval. Its entry
        # counters permit subtraction of pre-birth inherited production.
        return {name: data[name] for name in data.files
                if name.startswith('w') or name in ['phase4_state', 'phase4_capacities']}


def family_observations(cfg, source_codes, case, undivided, local):
    B, lim = bounds(cfg), cfg['limits']
    source_codes = np.asarray(source_codes)
    m = len(source_codes)
    eligible = (source_codes == 0) | (source_codes == 1)
    flags = {name: np.zeros(m, bool) for name in FLAGS}
    all_codes = [activity_bands(case[f'w{wi}_GN'][:, 0],
                               case[f'w{wi}_GN'][:, 1], B[:2]) for wi in range(4)]
    ud_codes = [activity_bands(undivided[f'w{wi}_GN'][:, 0],
                              undivided[f'w{wi}_GN'][:, 1], B[:2]) for wi in range(4)]
    local_codes = [activity_bands(local[f'w{wi}_GN'][:, 0],
                                 local[f'w{wi}_GN'][:, 1], B[:2]) for wi in range(4)]
    ratio = [None] * m
    post_birth_ratio = [None] * m
    mother_distance, return_distance, displacement = [np.zeros(m) for _ in range(3)]
    signal_displacement = np.zeros(m)
    n = len(case['w3_capacities'])
    state = case['w3_state']
    production = state[7*n:10*n].reshape(n, 3)
    origin = case['w3_GNR_origin']
    gn_delta = np.abs((case['w1_GN'] - local['w1_GN']) / B[:2]).max(-1)
    signal_delta = np.abs(case['w1_signal'] - local['w1_signal']) / cfg['common_signal']
    phase = case['phase4_state']
    entry_x = phase[0, :4*n].reshape(n, 4)
    entry_P = phase[0, 7*n:10*n].reshape(n, 3)
    final_P = phase[-1, 7*n:10*n].reshape(n, 3)
    for a in range(m):
        cue = case['w1_ancestor'] == a
        displacement[a] = gn_delta[cue].min()
        signal_displacement[a] = signal_delta[cue].min()
        md, rd = [], []
        for wi in [2, 3]:
            take = case[f'w{wi}_ancestor'] == a
            ud = undivided[f'w{wi}_GN'][undivided[f'w{wi}_ancestor'] == a]
            if len(ud) != 1:
                raise ValueError('Each undivided ancestor must be present exactly once')
            md.extend(np.sqrt(np.mean(((case[f'w{wi}_GN'][take] - ud[0]) / B[:2])**2,
                                      axis=-1)).tolist())
            if not np.array_equal(case[f'w{wi}_ancestor'], local[f'w{wi}_ancestor']):
                raise ValueError('Rewiring may not reindex state or ancestry')
            rd.extend(np.abs((case[f'w{wi}_GNRE'][take] -
                              local[f'w{wi}_GNRE'][take]) / B).max(-1).tolist())
        mother_distance[a], return_distance[a] = max(md), max(rd)
        if not eligible[a]:
            continue
        code, marker = int(source_codes[a]), 1 if source_codes[a] == 0 else 0
        final = case['w3_ancestor'] == a
        ratio[a] = float((production[final, marker] / origin[final, marker]).min())
        start_amount = case['phase4_capacities'][final] * entry_x[final, marker]
        post_birth_ratio[a] = float(((final_P[final, marker] - entry_P[final, marker]) /
                                    start_amount).min())
        retained = all(bool((all_codes[wi][case[f'w{wi}_ancestor'] == a] == code).all())
                       for wi in [1, 2, 3])
        ud_stable = all(bool((ud_codes[wi][undivided[f'w{wi}_ancestor'] == a] == code).all())
                        for wi in [1, 2, 3])
        local_stable = all(bool((local_codes[wi][local[f'w{wi}_ancestor'] == a] == code).all())
                           for wi in [1, 2, 3])
        regenerated = retained and ratio[a] >= lim['new_production_ratio']
        flags['band_retention'][a] = retained
        flags['regenerated_retention'][a] = regenerated
        flags['inheritance'][a] = regenerated and ud_stable and mother_distance[a] <= lim['division_GN_distance']
        flags['local_reference_stable'][a] = local_stable
        flags['return_to_local'][a] = regenerated and local_stable and return_distance[a] <= lim['return_distance']
        flags['effective_context_challenge'][a] = displacement[a] >= lim['response_floor']
    return dict(eligible=eligible, source_codes=source_codes, **flags,
        min_marker_production_ratio=ratio, min_actual_last_window_production_ratio=post_birth_ratio,
        max_mother_GN_RMS=mother_distance, max_return_GNRE=return_distance,
        min_context_displacement=displacement, min_normalized_signal_displacement=signal_displacement,
        bands_by_window=all_codes,
        all_cell_band_counts=[[(codes == k).sum() for k in range(4)] for codes in all_codes])


def readouts(cfg, initial, root, precheck=None):
    """Evaluate one frozen battery; no profile feeds back into its equations."""
    P, contexts, solvers = cfg['populations'], cfg['contexts'], list(cfg['solvers'])
    records, rows = {}, []
    strong = np.zeros((2, len(solvers), len(contexts), P), bool)
    challenge = np.zeros((2, len(solvers), P), bool)
    for ci in range(2):
        for mi, solver in enumerate(solvers):
            for pi in range(P):
                group = {(ctx, count): load_case(root, key(ci, pi, ctx, count, solver))
                         for ctx in contexts for count in cfg['counts']}
                source = initial['stable_codes'][ci, pi]
                eligible = (source == 0) | (source == 1)
                origin_gate = bool(initial['formation_opposing'][ci, pi] and
                                   (source == 0).sum() >= 2 and (source == 1).sum() >= 2)
                challenge_ok = origin_gate
                for xi, ctx in enumerate(contexts):
                    ok = origin_gate
                    for count in cfg['counts']:
                        obs = family_observations(cfg, source, group[ctx, count],
                                                  group[ctx, 'undivided'], group['local', count])
                        name = key(ci, pi, ctx, count, solver)
                        records[name] = dict(source_clock=ci, preparation=pi, solver=solver,
                                             context=ctx, count=count, **obs)
                        ok = ok and bool(obs['regenerated_retention'][eligible].all())
                        ok = ok and bool(obs['inheritance'][eligible].all())
                        if ctx == 'rewired':
                            for flag in ['regenerated_retention', 'inheritance', 'return_to_local',
                                         'effective_context_challenge']:
                                challenge_ok = challenge_ok and bool(obs[flag][eligible].all())
                    strong[ci, mi, xi, pi] = ok
                challenge[ci, mi, pi] = (challenge_ok and strong[ci, mi, contexts.index('local'), pi]
                                         and strong[ci, mi, contexts.index('rewired'), pi])
            for ctx in contexts:
                for count in cfg['counts']:
                    group = [records[key(ci, pi, ctx, count, solver)] for pi in range(P)]
                    row = dict(source_clock=ci, source_dt=float(initial['source_dt'][ci]),
                        solver=solver, context=ctx, count=count, all_preparations=P,
                        all_source_ancestors=P*cfg['cells'])
                    for code, profile in [(0, 'N'), (1, 'G')]:
                        row[profile+'_stable_source_origins'] = sum(int((g['source_codes'] == code).sum()) for g in group)
                        for flag in FLAGS:
                            row[profile+'_'+flag+'_count'] = sum(int(g[flag][g['source_codes'] == code].sum()) for g in group)
                    rows.append(row)
    robust = strong.all(0)
    robust_rows = [dict(solver=solver, context=ctx, all_preparations=P,
        context_both_source_count=int(robust[mi, xi].sum()),
        context_both_source_ids=np.flatnonzero(robust[mi, xi]).tolist(),
        evidence_floor_met=bool(robust[mi, xi].sum() >= cfg['limits']['evidence_preparations']))
        for mi, solver in enumerate(solvers) for xi, ctx in enumerate(contexts)]
    robust_challenge = challenge.all(0)
    challenge_rows = [dict(solver=solver, all_preparations=P,
        rewire_challenge_both_source_count=int(robust_challenge[mi].sum()),
        rewire_challenge_both_source_ids=np.flatnonzero(robust_challenge[mi]).tolist(),
        evidence_floor_met=bool(robust_challenge[mi].sum() >= cfg['limits']['evidence_preparations']))
        for mi, solver in enumerate(solvers)]
    solver_mismatches, source_mismatches = [], []
    for ci in range(2):
        for pi in range(P):
            for ctx in contexts:
                for count in cfg['counts']:
                    pair = [records[key(ci, pi, ctx, count, solver)] for solver in solvers]
                    for flag in FLAGS:
                        bad = np.flatnonzero(pair[0][flag] != pair[1][flag])
                        if len(bad): solver_mismatches.append(dict(source_clock=ci, preparation=pi,
                            context=ctx, count=count, flag=flag, ancestors=bad.tolist()))
                    for wi in range(4):
                        bad = np.flatnonzero(pair[0]['bands_by_window'][wi] != pair[1]['bands_by_window'][wi])
                        if len(bad): solver_mismatches.append(dict(source_clock=ci, preparation=pi,
                            context=ctx, count=count, flag=f'all_cell_bands_{wi}', descendants=bad.tolist()))
    for solver in solvers:
        for pi in range(P):
            for ctx in contexts:
                for count in cfg['counts']:
                    pair = [records[key(ci, pi, ctx, count, solver)] for ci in range(2)]
                    for flag in ['source_codes', *FLAGS]:
                        bad = np.flatnonzero(pair[0][flag] != pair[1][flag])
                        if len(bad): source_mismatches.append(dict(solver=solver, preparation=pi,
                            context=ctx, count=count, flag=flag, ancestors=bad.tolist()))
                    for wi in range(4):
                        bad = np.flatnonzero(pair[0]['bands_by_window'][wi] != pair[1]['bands_by_window'][wi])
                        if len(bad): source_mismatches.append(dict(solver=solver, preparation=pi,
                            context=ctx, count=count, flag=f'all_cell_bands_{wi}', descendants=bad.tolist()))
    strong_mismatches = [dict(solver=solvers[mi], context=contexts[xi], preparation=int(pi))
        for mi, xi, pi in np.argwhere(strong[0] != strong[1])]
    challenge_mismatches = [dict(solver=solvers[mi], preparation=int(pi))
        for mi, pi in np.argwhere(challenge[0] != challenge[1])]
    controls = {}
    B = bounds(cfg)
    for solver in solvers:
        for ctx in contexts:
            for count in cfg['counts']:
                name = f'naive-{ctx}-{count}-{solver}'
                case = load_case(root, name)
                codes = [activity_bands(case[f'w{wi}_GN'][:, 0], case[f'w{wi}_GN'][:, 1], B[:2])
                         for wi in range(4)]
                controls[name] = dict(solver=solver, context=ctx, count=count,
                    bands_by_window=codes,
                    all_cell_band_counts=[[(a == k).sum() for k in range(4)] for a in codes])
    for ctx in contexts:
        for count in cfg['counts']:
            pair = [controls[f'naive-{ctx}-{count}-{solver}'] for solver in solvers]
            for wi in range(4):
                bad = np.flatnonzero(pair[0]['bands_by_window'][wi] != pair[1]['bands_by_window'][wi])
                if len(bad): solver_mismatches.append(dict(naive=True, context=ctx,
                    count=count, flag=f'all_cell_bands_{wi}', descendants=bad.tolist()))
    return dict(records=records, rows=rows, robust_rows=robust_rows, strong_flags=strong,
        rewire_challenge_flags=challenge, rewire_challenge_robust_rows=challenge_rows,
        solver_decision_disagreements=len(solver_mismatches), solver_mismatches=solver_mismatches,
        source_family_mismatches=source_mismatches, source_strong_mismatches=strong_mismatches,
        source_challenge_mismatches=challenge_mismatches,
        canonical_naive=controls, all_preparations=P,
        interpretation='Regenerated state-choice memory with endogenous population support is distinct '
        'from closed-cell independence. Rewiring challenges require measured efficacy; no changed '
        'neighbor order alone establishes opposing instruction or physical movement.')
