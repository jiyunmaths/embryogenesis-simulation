import copy
import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response.endogenous_identity_readouts import (
    extract_initial, family_observations, naive_initial, readouts)


REPO = Path(__file__).resolve().parents[1]


def config():
    cfg = json.loads((REPO/'docs/endogenous_identity_protocol.json').read_text())
    cfg.update(cells=4, populations=2, permutation=[1, 3, 0, 2])
    return cfg


def roots():
    cert = json.loads((REPO/'docs/fresh_identity_precheck.json').read_text())
    return {p: np.asarray(cert['root_certificates']['common/'+p]['state'])
            for p in ['G', 'N', 'C']}


def initial(cfg):
    x = np.array([roots()[p] for p in ['G', 'G', 'N', 'N']])
    data = dict(x=np.broadcast_to(x, (2, 2, 4, 4)).copy(), F=np.full((2, 2, 4), cfg['common_signal']),
        capacities=np.ones(4), ids=np.arange(2), source_dt=np.array([.000625, .00125]),
        source_windows=np.broadcast_to(x[:, :2], (2, 3, 2, 4, 2)).copy(),
        source_codes=np.broadcast_to([1, 1, 0, 0], (2, 3, 2, 4)).copy(),
        stable_codes=np.broadcast_to([1, 1, 0, 0], (2, 2, 4)).copy(),
        formation_opposing=np.ones((2, 2), bool), production=np.zeros((2, 2)),
        degradation=np.zeros((2, 2)), initial_total=np.full(2, 4*cfg['common_signal']))
    return extract_initial(cfg, data)


def case(cfg, count, context='local', naive=False):
    refs = roots()
    source = np.array([refs[p] for p in (['C']*4 if naive else ['G', 'G', 'N', 'N'])])
    out = {}
    for wi in range(4):
        generation = (0 if wi == 0 else 1 if wi == 1 else 2) if count == 'divided' else 0
        r = 2**generation
        anc = np.repeat(np.arange(4), r)
        V = np.ones(4) if r == 1 else np.tile([.45, .55], 4) if r == 2 else np.tile([.45**2, .45*.55, .55*.45, .55**2], 4)
        x = source[anc].copy()
        if context == 'rewired' and wi == 1:
            # Both origins receive a resolved response and then return;
            # perturb the dominant marker without leaving the source band.
            for j, a in enumerate(anc):
                marker = 0 if a < 2 else 1
                x[j, marker] += .025 * [2.202, 1.856][marker]
        n = len(anc)
        G0 = source[anc, :3]/r
        state = np.zeros(16*n)
        state[:4*n] = x.ravel()
        state[7*n:10*n] = (20*G0).ravel()
        out.update({f'w{wi}_GN': x[:, :2].copy(), f'w{wi}_GNRE': x,
                    f'w{wi}_F': np.full(n, cfg['common_signal']),
                    f'w{wi}_signal': np.full(n, cfg['common_signal']),
                    f'w{wi}_ancestor': anc, f'w{wi}_capacities': V,
                    f'w{wi}_GNR_origin': G0, f'w{wi}_state': state})
    n = len(out['w3_ancestor'])
    entry = out['w3_state'].copy()
    # Registered cumulative count is20origin; only5origin was made after125.
    entry[7*n:10*n] *= .75
    out['phase4_state'] = np.stack([entry, out['w3_state']])
    out['phase4_capacities'] = out['w3_capacities']
    return out


def save_cases(root, cfg):
    (root/'cases').mkdir()
    for solver in cfg['solvers']:
        for ctx in cfg['contexts']:
            for count in cfg['counts']:
                np.savez(root/'cases'/f'naive-{ctx}-{count}-{solver}.npz', **case(cfg, count, ctx, True))
                for ci in range(2):
                    for pi in range(cfg['populations']):
                        np.savez(root/'cases'/f'c{ci}-{pi:02d}-{ctx}-{count}-{solver}.npz', **case(cfg, count, ctx))


def test_copy_every_source_and_naive_has_no_prescribed_strict_origin():
    cfg = config()
    src = initial(cfg)
    src['x'][1, 1, 3, 0] += .004
    out = extract_initial(cfg, src)
    assert all(np.array_equal(out[k], v) for k, v in src.items())
    out['x'][1, 1, 3, 0] += .002
    assert not np.array_equal(src['x'], out['x'])
    assert naive_initial(cfg)['x'].shape == (2, 1, 4, 4)
    assert (naive_initial(cfg)['stable_codes'] == -1).all()


def test_one_failed_descendant_cannot_be_hidden_by_mean():
    cfg = config(); source = np.array([1, 1, 0, 0])
    divided, ud = case(cfg, 'divided'), case(cfg, 'undivided')
    obs = family_observations(cfg, source, divided, ud, divided)
    assert obs['inheritance'].all()
    divided['w2_GN'][0] = roots()['N'][:2]
    bad = family_observations(cfg, source, divided, ud, case(cfg, 'divided'))
    assert not bad['inheritance'][0]
    assert bad['inheritance'][1:].all()


def test_ineffective_neighbor_change_is_not_resistance():
    cfg = config(); source = np.array([1, 1, 0, 0])
    c, ud = case(cfg, 'divided'), case(cfg, 'undivided')
    quiet = family_observations(cfg, source, c, ud, c)
    assert quiet['return_to_local'].all()
    assert not quiet['effective_context_challenge'].any()
    challenged = family_observations(cfg, source, case(cfg, 'divided', 'rewired'),
                                    case(cfg, 'undivided', 'rewired'), c)
    assert challenged['effective_context_challenge'].all()
    assert challenged['return_to_local'].all()


def test_actual_last_window_production_subtracts_inherited_counters():
    cfg = config(); c = case(cfg, 'divided')
    obs = family_observations(cfg, np.array([1, 1, 0, 0]), c,
                              case(cfg, 'undivided'), c)
    assert np.allclose(obs['min_marker_production_ratio'], 20)
    assert not np.allclose(obs['min_actual_last_window_production_ratio'], 20)
    n = len(c['w3_ancestor']); a = 0; take = c['w3_ancestor'] == a
    expected = ((c['phase4_state'][-1, 7*n:10*n].reshape(n, 3)[take, 0] -
                 c['phase4_state'][0, 7*n:10*n].reshape(n, 3)[take, 0]) /
                (c['phase4_capacities'][take]*c['phase4_state'][0, :4*n].reshape(n, 4)[take, 0])).min()
    assert obs['min_actual_last_window_production_ratio'][0] == expected


def test_all_preparations_and_effective_challenges_remain_in_denominator(tmp_path):
    cfg = config(); src = initial(cfg); save_cases(tmp_path, cfg)
    obs = readouts(cfg, src, tmp_path)
    assert obs['strong_flags'].all()
    assert obs['rewire_challenge_flags'].all()
    assert obs['robust_rows'][0]['context_both_source_count'] == 2
    assert obs['robust_rows'][0]['all_preparations'] == 2
    assert not obs['robust_rows'][0]['evidence_floor_met']
    src['formation_opposing'][:, 1] = False
    obs = readouts(cfg, src, tmp_path)
    assert all(row['context_both_source_count'] == 1 for row in obs['robust_rows'])
    for solver in cfg['solvers']:
        for ci in range(2):
            for count in cfg['counts']:
                np.savez(tmp_path/'cases'/f'c{ci}-00-rewired-{count}-{solver}.npz', **case(cfg, count))
    obs = readouts(cfg, src, tmp_path)
    assert all(row['context_both_source_count'] == 1 for row in obs['robust_rows'])
    assert not obs['rewire_challenge_flags'].any()


def test_noneligible_source_and_solver_band_changes_are_visible(tmp_path):
    cfg = config(); src = initial(cfg); src['stable_codes'][:, 0, 3] = -1
    save_cases(tmp_path, cfg)
    c = case(cfg, 'divided'); c['w2_GN'][12] = roots()['G'][:2]
    np.savez(tmp_path/'cases/c0-00-local-divided-BDF.npz', **c)
    obs = readouts(cfg, src, tmp_path)
    assert obs['solver_decision_disagreements'] > 0
    assert any(r['flag'] == 'all_cell_bands_2' for r in obs['solver_mismatches'])
    assert any(r['flag'] == 'all_cell_bands_2' for r in obs['source_family_mismatches'])


def test_canonical_naive_solver_band_changes_are_also_reported(tmp_path):
    cfg = config(); src = initial(cfg); save_cases(tmp_path, cfg)
    c = case(cfg, 'divided', 'local', naive=True)
    c['w2_GN'][3] = roots()['G'][:2]
    np.savez(tmp_path/'cases/naive-local-divided-BDF.npz', **c)
    obs = readouts(cfg, src, tmp_path)
    assert any(r.get('naive') and r['flag'] == 'all_cell_bands_2' for r in obs['solver_mismatches'])
