"""Small, synthetic crossover checks; no production arrays or jobs are changed."""
import copy
import json
from pathlib import Path

import numpy as np
import pytest
from numpy.testing import assert_allclose

from embryo.progenitor_formation import production_bounds, reference_equations
from embryo.progenitor_transport_crossover import (
    drift, extract_initial, readouts, reference, simulate,
)


CFG = json.loads((Path(__file__).parents[1] /
                  'docs/progenitor_transport_crossover_protocol.json').read_text())


def small():
    cfg = copy.deepcopy(CFG)
    cfg.update(populations=2, duration=.2, fine_step=.005,
               sample_interval=.02, readout_window=.04, readout_times=[.1, .2])
    return cfg


def synthetic_initial(cfg):
    """Nonuniform chemistry with a uniform finite ligand and inherited counters."""
    x = np.broadcast_to([.9603980642291029, 1.5007110837952593,
                         2.541108470348332, .21148545980175185],
                        (cfg['populations'], cfg['cells'], 4)).copy()
    direction = np.linspace(-1., 1., cfg['cells'])
    x[..., 0] += .12 * direction
    x[..., 1] -= .15 * direction
    x[..., 2] += .09 * direction
    x[1, :, :3] = x[1, ::-1, :3]
    F = np.full(x.shape[:-1], cfg['initial_ligand'])
    inherited = np.arange(1, cfg['populations'] + 1) * .2
    return dict(x=x, F=F, production=inherited.copy(),
                degradation=inherited.copy(), initial_total=F.sum(-1),
                donor_GN=x[..., :2].copy(), ids=np.array([101, 104]))


def synthetic_readout(cfg, donor_normalized):
    initial = synthetic_initial(cfg)
    B = production_bounds(cfg['parameters'])
    initial['donor_GN'] = np.asarray(donor_normalized) * B[:2]
    initial['x'][..., :2] = initial['donor_GN']
    S = round(cfg['duration'] / cfg['sample_interval'])
    T = len(cfg['readout_times'])
    window = np.broadcast_to(initial['donor_GN'],
                             (2, T, 3) + initial['donor_GN'].shape).copy()
    state = np.broadcast_to(initial['x'], (2, S, 3) + initial['x'].shape).copy()
    return initial, dict(window_GN=window, state=state)


def sync_raw_readouts(cfg, data):
    indexes = [round(t / cfg['sample_interval']) - 1 for t in cfg['readout_times']]
    data['state'][:, indexes, ..., :2] = data['window_GN']


def test_source_extraction_uses_raw_fine_snapshot_and_separate_donor_window():
    cfg = small()
    cfg['source'].update(time=.1)
    shape = (2, 10, 3, 3, 3, 2, 16)
    raw = np.arange(np.prod(shape) * 4, dtype=float).reshape(shape + (4,))
    ligand = np.arange(np.prod(shape), dtype=float).reshape(shape) / 1000
    amounts = np.arange(np.prod(shape[:-1]), dtype=float).reshape(shape[:-1])
    windows = np.full((2, 2, 3, 3, 3, 2, 16, 2), -123.)
    parent = dict(state=raw, ligand=ligand, production=amounts,
                  degradation=amounts + 7., window_GN=windows,
                  ids=np.array([101, 104]))
    initial = extract_initial(cfg, parent)
    ix = (0, 4, 0, 2, 0)
    assert np.array_equal(initial['x'], raw[ix])
    assert np.array_equal(initial['F'], ligand[ix])
    assert np.array_equal(initial['production'], amounts[ix])
    assert np.array_equal(initial['degradation'], amounts[ix] + 7.)
    assert (initial['donor_GN'] == -123.).all()
    assert initial['ids'].tolist() == [101, 104]
    assert_allclose(initial['initial_total'], cfg['cells'] * cfg['initial_ligand'])
    for key in ('x', 'F', 'production', 'degradation', 'donor_GN', 'ids'):
        initial[key][...] = 0
    assert np.array_equal(parent['state'][ix], raw[ix]) and raw[ix].any()
    assert parent['window_GN'].min() == -123.
    assert parent['ids'].tolist() == [101, 104]


def test_drift_matches_independent_cell_circuit_and_conserves_transport():
    cfg = small()
    initial = synthetic_initial(cfg)
    x = np.broadcast_to(initial['x'], (3,) + initial['x'].shape).copy()
    F = np.broadcast_to(initial['F'], (3,) + initial['F'].shape).copy()
    F[1:] *= np.linspace(.8, 1.2, cfg['cells'])
    dx, dF, q, flow = drift(cfg, x, F)
    for ci, context in enumerate(cfg['contexts']):
        for pi in range(cfg['populations']):
            y = np.r_[x[ci, pi].ravel(), F[ci, pi]]
            expected = reference_equations(cfg, context, y)[0]
            assert_allclose(np.r_[dx[ci, pi].ravel(), dF[ci, pi]], expected,
                            atol=2e-15, rtol=2e-13)
    assert not np.allclose(flow[1], 0.)
    assert_allclose(flow.sum(-1), 0., atol=1e-17)
    assert_allclose(dF.sum(-1), q.sum(-1) -
                    cfg['ligand_parameters']['kdf'] * F.sum(-1), atol=2e-17)
    assert_allclose(dF[0], np.broadcast_to(dF[0, :, :1], dF[0].shape))


def test_short_simulation_has_exact_budget_and_independent_window_accounting():
    cfg = small()
    initial = synthetic_initial(cfg)
    data = simulate(cfg, initial)
    assert data['all_physical'].all()
    assert data['correction'].sum() == 0.
    assert data['max_budget'].max() < 1e-12
    assert data['max_transport'].max() < 1e-16
    assert data['max_shared'].max() == 0.
    budget = (data['ligand'].sum(-1) - initial['initial_total'] -
              data['production'] + data['degradation'])
    assert_allclose(budget, 0., atol=1e-15)
    for ti, time in enumerate(cfg['readout_times']):
        end = round(time / cfg['sample_interval'])
        length = round(cfg['readout_window'] / cfg['sample_interval'])
        assert_allclose(data['window_GN'][:, ti],
                        data['block_GN'][:, end-length:end].mean(1), atol=2e-15)
        for ri, dt in enumerate(data['dt']):
            oldx = data['old_state'][ri, ti]
            oldF = data['old_ligand'][ri, ti]
            dx, dF, _, _ = drift(cfg, oldx, oldF)
            assert_allclose(data['state'][ri, end-1], oldx + dt * dx, atol=1e-15)
            assert_allclose(data['ligand'][ri, end-1], oldF + dt * dF, atol=1e-15)
    # Nonuniform secretion creates local ligand structure; it is not frozen.
    assert np.ptp(data['ligand'][0, -1, 1], axis=-1).min() > 0.
    assert np.ptp(data['ligand'][0, :, 0], axis=-1).max() == 0.


def test_both_steps_and_all_contexts_start_from_the_same_unmodified_raw_state():
    cfg = small()
    cfg.update(sample_interval=.01)
    initial = synthetic_initial(cfg)
    before = {k: v.copy() for k, v in initial.items()}
    data = simulate(cfg, initial)
    h = cfg['fine_step']
    startx = np.broadcast_to(initial['x'], (3,) + initial['x'].shape).copy()
    startF = np.broadcast_to(initial['F'], (3,) + initial['F'].shape).copy()
    dx, dF, _, _ = drift(cfg, startx, startF)
    # First coarse sample is exactly one step from the common donor.
    assert_allclose(data['state'][1, 0], startx + 2*h*dx, atol=1e-15)
    assert_allclose(data['ligand'][1, 0], startF + 2*h*dF, atol=1e-15)
    midx, midF = startx + h*dx, startF + h*dF
    nextdx, nextdF, _, _ = drift(cfg, midx, midF)
    assert_allclose(data['state'][0, 0], midx + h*nextdx, atol=1e-15)
    assert_allclose(data['ligand'][0, 0], midF + h*nextdF, atol=1e-15)
    for key in initial:
        assert np.array_equal(initial[key], before[key])
    repeat = simulate(cfg, initial)
    assert np.array_equal(data['state'], repeat['state'])


def test_misaligned_clock_is_rejected():
    cfg = small()
    cfg['duration'] = .205  # 41 fine steps cannot share a coarse final time.
    with pytest.raises(ValueError, match='Clocks'):
        simulate(cfg, synthetic_initial(cfg))


def test_augmented_reference_tracks_window_quadratures_and_inherited_budget():
    cfg = small()
    initial = synthetic_initial(cfg)
    results = [reference(cfg, initial, 0, 'ring', method)
               for method in ('BDF', 'Radau')]
    assert all(row['success'] for row in results)
    bdf, radau = [np.asarray(row['state']) for row in results]
    n = cfg['cells']
    d = 5*n
    assert_allclose(bdf, radau, atol=3e-9, rtol=1e-8)
    assert_allclose(bdf[:, 4*n:d].sum(-1) - initial['initial_total'][0] -
                    bdf[:, -2] + bdf[:, -1], 0., atol=2e-15)
    assert np.array_equal(bdf[0, :4*n], initial['x'][0].ravel())
    assert np.array_equal(bdf[0, -2:],
                          [initial['production'][0], initial['degradation'][0]])
    assert_allclose(bdf[0, d:d+2*n], 0.)
    data = simulate(cfg, initial)
    for ti, time in enumerate(cfg['readout_times']):
        end = round(time/cfg['sample_interval'])
        begin = round((time-cfg['readout_window'])/cfg['sample_interval'])
        window = ((bdf[end, d:d+2*n] - bdf[begin, d:d+2*n]) /
                  cfg['readout_window']).reshape(n, 2)
        assert_allclose(data['window_GN'][0, ti, 1, 0], window, atol=3e-4)


def test_population_retention_is_separate_from_cell_switching_and_late_formation():
    cfg = small()
    opposing = np.array([[.01, .99]]*8 + [[.90, .01]]*8)
    donor = np.stack([opposing, np.full((16, 2), .5)])
    initial, data = synthetic_readout(cfg, donor)
    B = production_bounds(cfg['parameters'])
    # Source0 keeps an opposing population but every cell changes its band.
    data['window_GN'][:, -1, :, 0] = opposing[::-1] * B[:2]
    # Source1 forms only late; it must not enter the retained count.
    data['window_GN'][:, -1, :, 1] = opposing * B[:2]
    sync_raw_readouts(cfg, data)
    result = readouts(cfg, initial, data)
    assert result['source_opposing_count'] == 1
    assert result['source_opposing_ids'] == [101]
    assert result['eligible_group_ids'] == [101]
    for row in result['rows']:
        for step in row['steps']:
            assert step['retained_count'] == 1
            assert step['late_formation_count'] == 1
            assert step['opposing_counts'] == [1, 2]
            assert step['transitions'][0][0][1] == 8
            assert step['transitions'][0][1][0] == 8
    assert np.asarray(result['retained']).tolist() == [[[True, False]]*3]*2
    separation = np.asarray(result['fixed_group_separation'])
    assert (separation[:, 0, :, 0, 0] > 0).all()
    assert (separation[:, -1, :, 0, 0] < 0).all()


def test_g_to_other_band_crossing_does_not_erase_the_continuous_profile():
    cfg = small()
    opposing = np.array([[.01, .99]]*8 + [[.81, .09]]*8)
    donor = np.broadcast_to(opposing, (2, 16, 2)).copy()
    initial, data = synthetic_readout(cfg, donor)
    B = production_bounds(cfg['parameters'])
    data['window_GN'][:, :, 1, :, 8:] = np.array([.79, .11]) * B[:2]
    sync_raw_readouts(cfg, data)
    result = readouts(cfg, initial, data)
    shared, ring = result['rows'][:2]
    assert shared['steps'][0]['retained_count'] == 2
    assert ring['steps'][0]['retained_count'] == 0
    assert ring['steps'][0]['transitions'][0][1][3] == 8
    distance = np.asarray(result['gn_to_shared'])[:, :, 1]
    assert_allclose(distance, np.sqrt(.0002), atol=1e-15)
    assert not any(e['resolved'] for s in ring['steps'] for e in s['context_effect'])
    # Same donor groups retain their signed G versus N separation despite the cut.
    separation = np.asarray(result['fixed_group_separation'])[:, :, 1]
    assert (separation[..., 0] > .7).all()
    assert (separation[..., 1] < -.8).all()


def test_full_state_displacement_is_not_conflated_with_marker_distance():
    cfg = small()
    donor = np.full((2, 16, 2), .5)
    initial, data = synthetic_readout(cfg, donor)
    data['state'][:, :, 1, ..., 2] += .56
    result = readouts(cfg, initial, data)
    assert np.asarray(result['gn_to_shared']).max() == 0.
    assert_allclose(np.asarray(result['full_to_shared'])[:, :, 1], .05, atol=1e-15)
    assert result['eligible_group_ids'] == []
