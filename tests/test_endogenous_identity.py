"""Manufactured-only qualification of endogenous ligand and lineage algebra."""
from copy import deepcopy
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.sparse import issparse

from embryo import identity_common_garden as garden
from embryo.endogenous_identity import (Equations, divide, geometry, initialize,
    invariant_bounds, physical_scales, slices, solve_case, validate)
from embryo.growing_local_transport import ring_geometry
from embryo.noise_formation import ligand_production


@pytest.fixture
def cfg():
    c = json.loads(Path('docs/endogenous_identity_protocol.json').read_text())
    c.update(cells=4, populations=1, duration=.4, division_times=[.1, .3],
             rewire_start=.15, rewire_end=.2, permutation=[2, 0, 3, 1],
             segments=[0., .1, .15, .2, .3, .4], sample_interval=.01,
             readout_times=[.04, .2, .35, .4], readout_window=.02)
    return c


@pytest.fixture
def source():
    x = np.array([[.73, 1.11, 2.1, .21], [1.4, .41, 3.2, .35],
                  [.15, 1.7, 1.1, .09], [1.7, .18, 4.2, .48]])
    return dict(x=np.stack([x[None], (x*np.array([1.01, .99, 1., 1.]))[None]]),
                F=np.full((2, 1, 4), .071), capacities=np.ones(4))


def test_validation_and_preserved_source_without_wash(cfg, source):
    validate(cfg)
    x = source['x'][0, 0].copy(); x[0, 0] = 2.4
    F = np.array([.003, .07, .2, .04])
    y, meta = initialize(x, F)
    assert y.shape == (64,)
    np.testing.assert_array_equal(y[:16].reshape(4, 4), x)
    np.testing.assert_array_equal(y[16:20], F)
    assert np.array_equal(y[20:], np.zeros(44))
    eq = Equations(cfg, meta, 'local')
    upper = invariant_bounds(eq, y)
    assert np.ptp(upper[16:20]) == 0 and min(upper[16:20]) >= max(F)
    assert upper[0] == 2.4
    assert slices(4)['transport'] == slice(60, 64)
    bad = deepcopy(cfg); bad['permutation'] = [0, 0, 1, 2]
    with pytest.raises(ValueError, match='permutation'): validate(bad)
    bad = deepcopy(cfg); bad['readout_times'][1] = .16
    with pytest.raises(ValueError, match='cross'): validate(bad)
    bad_source = deepcopy(source); bad_source['F'][0, 0, 0] += .01
    with pytest.raises(ValueError, match='uniform-F'): solve_case(cfg, bad_source, 0, 0, 'shared', 'undivided', 'Radau')


def test_two_births_partition_signed_exchange_and_all_amounts(cfg, source):
    y, meta = initialize(source['x'][0, 0], source['F'][0, 0])
    y[20:] = np.linspace(.01, .3, 44)
    y[60:64] = [-.3, .2, -.1, .2]
    for generation in [1, 2]:
        n = len(meta['capacities']); old = y.copy(); oldmeta = deepcopy(meta)
        y, meta = divide(cfg, y, meta); V = meta['capacities']
        np.testing.assert_allclose((V[:, None]*y[:8*n].reshape(2*n, 4)[:, :3]).reshape(n, 2, 3).sum(1),
            oldmeta['capacities'][:, None]*old[:4*n].reshape(n, 4)[:, :3], rtol=0, atol=1e-15)
        np.testing.assert_array_equal(y[30*n:32*n], np.repeat(old[15*n:16*n], 2)*np.tile([.45, .55], n))
        np.testing.assert_allclose(y[30*n:32*n].reshape(n, 2).sum(1), old[15*n:16*n], rtol=0, atol=1e-16)
        assert np.all(meta['generation'] == generation)
        np.testing.assert_array_equal(meta['GNR_origin'], np.repeat(oldmeta['GNR_origin'], 2, axis=0)*.5)
        np.testing.assert_array_equal(meta['F_origin'], np.repeat(oldmeta['F_origin'], 2)*np.tile([.45, .55], n))
        for start, stop, width, fractions in [(7, 10, 3, [.5, .5]), (10, 13, 3, [.5, .5]),
                                             (13, 14, 1, [.45, .55]), (14, 15, 1, [.45, .55])]:
            expected = np.repeat(old[start*n:stop*n].reshape(n, width), 2, axis=0)*np.tile(fractions, n)[:, None]
            np.testing.assert_array_equal(y[2*start*n:2*stop*n].reshape(2*n, width), expected)
    assert meta['path'].tolist() == ['00', '01', '10', '11']*4
    assert meta['ancestor'].tolist() == np.repeat(np.arange(4), 4).tolist()


@pytest.mark.parametrize('context', ['common', 'shared', 'local', 'rewired'])
def test_full_sparse_analytic_jacobian_and_derivative_budgets(cfg, source, context):
    y, meta = initialize(source['x'][0, 0], [.071, .083, .041, .11], [.45, .55, .7, .3])
    eq = Equations(cfg, meta, context, .17)
    J = eq.jacobian(.17, y)
    assert issparse(J) and J.shape == (64, 64)
    finite = np.column_stack([(eq.rhs(.17, y+np.eye(64)[i]*1e-7)-eq.rhs(.17, y-np.eye(64)[i]*1e-7))/(2e-7)
                              for i in range(64)])
    np.testing.assert_allclose(J.toarray(), finite, rtol=3e-7, atol=2e-8)
    assert not J[:, 20:].count_nonzero()  # No counters/lineage drive kinetics.
    dy = eq.rhs(.17, y); V = meta['capacities']; n = eq.n
    np.testing.assert_allclose(V[:, None]*dy[:4*n].reshape(n, 4)[:, :3]
        -dy[7*n:10*n].reshape(n, 3)+dy[10*n:13*n].reshape(n, 3), 0, atol=1e-15)
    np.testing.assert_allclose(V*dy[4*n:5*n]-dy[13*n:14*n]+dy[14*n:15*n]-dy[15*n:16*n], 0, atol=1e-17)
    assert abs(dy[15*n:16*n].sum()) < 1e-16
    if context == 'common':
        assert not J[:16, 16:20].count_nonzero()
    else:
        assert J[:16, 16:20].count_nonzero() == 4


def test_shared_capacity_weighting_and_global_upper_after_birth(cfg, source):
    y, meta = initialize(source['x'][0, 0], source['F'][0, 0])
    y, meta = divide(cfg, y, meta)
    eq = Equations(cfg, meta, 'shared', .12); n = eq.n
    x = y[:4*n].reshape(n, 4); q = ligand_production(eq.l, x[:, 1])
    expected = (meta['capacities']@q)/meta['capacities'].sum()
    assert abs(expected-q.mean()) > 1e-6  # Reject an unweighted post-birth pool.
    dy = eq.rhs(.12, y)
    np.testing.assert_allclose(dy[4*n:5*n], expected-eq.l['kdf']*y[4*n:5*n], rtol=0, atol=1e-17)
    np.testing.assert_allclose(dy[15*n:16*n], eq.V*(expected-q), rtol=0, atol=0)
    assert np.ptp(invariant_bounds(eq, y)[4*n:5*n]) == 0
    assert np.max(abs(dy[15*n:16*n])) > 0  # Redistribution is not physical production.


def test_rewiring_moves_only_adjacency_and_maps_back_ancestral_blocks(cfg, source):
    y, meta = initialize(source['x'][0, 0], [.071, .083, .041, .11])
    y, meta = divide(cfg, y, meta); original = y.copy(); n = len(meta['capacities'])
    order = np.concatenate([np.flatnonzero(meta['ancestor'] == a) for a in cfg['permutation']])
    g = geometry(cfg, meta, 'rewired', .17)
    np.testing.assert_array_equal(g['order'], order)
    expected = ring_geometry(meta['capacities'][order], cfg['diffusivity'])
    np.testing.assert_array_equal(g['K'][np.ix_(order, order)], expected['K'])
    local = Equations(cfg, meta, 'local', .17); rewired = Equations(cfg, meta, 'rewired', .17)
    assert not np.array_equal(local.L, rewired.L)
    np.testing.assert_allclose(g['K'], g['K'].T, rtol=0, atol=0)
    np.testing.assert_allclose(meta['capacities']@g['laplacian'], 0, atol=1e-16)
    np.testing.assert_array_equal(geometry(cfg, meta, 'rewired', .2)['laplacian'], local.L)
    np.testing.assert_array_equal(geometry(cfg, meta, 'rewired', .149)['laplacian'], local.L)
    np.testing.assert_array_equal(y, original)


def test_manufactured_solver_events_windows_budgets_and_common_replay(cfg, source, tmp_path):
    cases = {}
    for context in cfg['contexts']:
        for solver in cfg['solvers']:
            case, diag = solve_case(cfg, source, 0, 0, context, 'divided', solver)
            cases[context, solver] = case
            assert len(diag['segments']) == 5 and all(d['success'] and d['reached_end'] for d in diag['segments'])
            for phase in range(5):
                prefix = f'phase{phase}_'; V = case[prefix+'capacities']; n = len(V)
                for y in [case[prefix+'state'], case[prefix+'internal_state']]:
                    P, D = y[:, 7*n:10*n].reshape(-1, n, 3), y[:, 10*n:13*n].reshape(-1, n, 3)
                    origin = case[prefix+'GNR_origin']
                    amount = y[:, :4*n].reshape(-1, n, 4)[..., :3]*V[None, :, None]
                    scale = np.maximum(np.maximum(P, D), origin[None])
                    assert np.max(abs(amount-origin[None]-P+D)/scale) < 1e-9
                    FP, FD, T = y[:, 13*n:14*n], y[:, 14*n:15*n], y[:, 15*n:16*n]
                    F0 = case[prefix+'F_origin']; scale = np.maximum(np.maximum(FP, FD), F0[None])
                    assert np.max(abs(V[None]*y[:, 4*n:5*n]-F0[None]-FP+FD-T)/scale) < 1e-9
                    assert np.max(abs(T.sum(1))) < 1e-12
                    assert np.min(y[:, :5*n]) >= 0
                    assert np.max(y[:, :5*n]/case[prefix+'physical_upper']) < 1+1e-9
                    if context == 'shared': assert np.max(np.ptp(y[:, 4*n:5*n], axis=1)) < 1e-12
                assert bool(case[prefix+'jacobian_probe_present'])
                assert case[prefix+'physical_jacobian'].shape == (5*n, 5*n)
                meta = {k: case[prefix+k] for k in ['capacities', 'ancestor', 'path', 'parent_index', 'generation', 'GNR_origin', 'F_origin']}
                eq = Equations(cfg, meta, context, np.mean(cfg['segments'][phase:phase+2]))
                assert physical_scales(eq).shape == (5*n,)
                for t, y, dy in zip(case[prefix+'times'], case[prefix+'state'], case[prefix+'rhs']):
                    np.testing.assert_array_equal(dy, eq.rhs(t, y))
            for boundary in [1, 2]:
                np.testing.assert_array_equal(case[f'boundary{boundary}_state_before'], case[f'boundary{boundary}_state_after'])
            if context == 'rewired':
                assert case['boundary1_kind'] == 'rewire_start' and case['boundary2_kind'] == 'rewire_end'
                assert not np.array_equal(case['boundary1_flow_before'], case['boundary1_flow_after'])
            for wi, time in enumerate(cfg['readout_times']):
                phase = int(case[f'w{wi}_phase_index']); prefix = f'phase{phase}_'; n = len(case[prefix+'capacities'])
                times = case[prefix+'times']; hi = round((time-times[0])/cfg['sample_interval'])
                lo = round((time-cfg['readout_window']-times[0])/cfg['sample_interval'])
                GN = ((case[prefix+'state'][hi, 5*n:7*n]-case[prefix+'state'][lo, 5*n:7*n])/cfg['readout_window']).reshape(n, 2)
                np.testing.assert_array_equal(GN, case[f'w{wi}_GN'])
            path = tmp_path/f'{context}-{solver}.npz'; np.savez_compressed(path, **case)
            with np.load(path, allow_pickle=False) as z: assert z['phase4_state'].shape[1] == 16*16
        for phase in range(5):
            a, b = (cases[context, s][f'phase{phase}_state'] for s in ['BDF', 'Radau'])
            n = len(cases[context, 'BDF'][f'phase{phase}_capacities'])
            assert np.max(abs(a[:, :5*n]-b[:, :5*n])) < 1e-8
    for solver in cfg['solvers']:
        for phase in [0, 1]:
            np.testing.assert_array_equal(cases['local', solver][f'phase{phase}_state'], cases['rewired', solver][f'phase{phase}_state'])
        oldcfg = deepcopy(cfg)
        oldcfg.update(contexts=['common', 'low', 'high'], garden_signals=dict(common=cfg['common_signal'], low=.056, high=.1),
                      input_restore=.2, segments=[0., .1, .2, .3, .4])
        old, _ = garden.solve_case(oldcfg, source, 0, 0, 'common', 'divided', solver)
        new = cases['common', solver]
        for phase in range(5):
            n = len(new[f'phase{phase}_capacities'])
            t = new[f'phase{phase}_times']
            oldphase = int(np.searchsorted(oldcfg['segments'][1:], np.mean(t), side='left'))
            indices = np.rint((t-old[f'phase{oldphase}_times'][0])/cfg['sample_interval']).astype(int)
            np.testing.assert_allclose(new[f'phase{phase}_state'][:, :5*n], old[f'phase{oldphase}_state'][indices, :5*n], rtol=0, atol=1e-8)
    assert [len(cases['local', 'Radau'][f'w{i}_ancestor']) for i in range(4)] == [4, 8, 16, 16]
