"""Manufactured instruction/withdrawal tests; no scientific outcomes are read."""
import copy
import json
from pathlib import Path

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.integrate import solve_ivp

from embryo.formed_profile_challenge import (
    Equations, extract_initial, readouts, reception, response_rows, solve_case,
    validate,
)
from embryo.progenitor_formation import production_bounds


CFG = json.loads((Path(__file__).parents[1] /
                  'docs/formed_profile_challenge_protocol.json').read_text())


def small(cells=4):
    cfg = copy.deepcopy(CFG)
    cfg.update(cells=cells, populations=2, duration=.3, pulse_end=.1,
               readout_times=[.1, .2, .3], sample_interval=.01,
               readout_window=.05)
    return cfg


def initial_state(cfg):
    x = np.broadcast_to([.9603980642291029, 1.5007110837952593,
                         2.541108470348332, .21148545980175185],
                        (cfg['populations'], cfg['cells'], 4)).copy()
    z = np.linspace(-1., 1., cfg['cells'])
    x[..., 0] += .12*z
    x[..., 1] -= .10*z
    x[..., 2] += .09*z
    x[1] = x[1, ::-1]
    F = np.full(x.shape[:-1], cfg['initial_ligand'])
    inherited = np.arange(1, cfg['populations']+1)*.2
    return dict(x=x, F=F, production=inherited.copy(),
                degradation=inherited.copy(), initial_total=F.sum(-1),
                donor_GN=x[..., :2].copy(), ids=np.array([101, 104]))


def augmented(cfg, initial, pi=0):
    return np.r_[initial['x'][pi].ravel(), initial['F'][pi],
                 np.zeros(2*cfg['cells']), initial['production'][pi],
                 initial['degradation'][pi]]


def test_registered_and_toy_clocks_validate():
    validate(CFG)
    validate(small())


def test_arm_and_solver_schema_changes_are_rejected():
    cfg = small()
    cfg['arms'] = cfg['arms'][::-1]
    with pytest.raises(ValueError, match='five arms'):
        validate(cfg)
    cfg = small()
    cfg['solvers'] = dict(reversed(list(cfg['solvers'].items())))
    with pytest.raises(ValueError, match='two solver'):
        validate(cfg)


def test_misaligned_or_invalid_clocks_are_rejected_before_solving():
    for updates in [dict(sample_interval=0.), dict(duration=.305),
                    dict(pulse_end=.105), dict(readout_window=.055),
                    dict(readout_window=.11),
                    dict(readout_times=[.1, .1, .3]),
                    dict(readout_times=[.1, .2, .29])]:
        cfg = small()
        cfg.update(updates)
        with pytest.raises(ValueError):
            solve_case(cfg, initial_state(cfg), 0, 'sham', 'Radau')


def test_source_extraction_exact_raw_copy_with_separate_marker_window():
    cfg = small()
    cfg['source'].update(sample_index=3, readout_index=2)
    shape = (2, 4, 1, 3, 1, 2, cfg['cells'])
    raw = np.arange(np.prod(shape)*4, dtype=float).reshape(shape+(4,))
    ligand = np.arange(np.prod(shape), dtype=float).reshape(shape)/1000
    amounts = np.arange(np.prod(shape[:-1]), dtype=float).reshape(shape[:-1])
    windows = np.full((2, 3, 1, 3, 1, 2, cfg['cells'], 2), -123.)
    parent = dict(state=raw, ligand=ligand, production=amounts,
                  degradation=amounts+7., window_GN=windows,
                  ids=np.array([101, 104]))
    before = {key: value.copy() for key, value in parent.items()}
    result = extract_initial(cfg, parent)
    ix = (0, 3, 0, 2, 0)
    assert np.array_equal(result['x'], raw[ix])
    assert np.array_equal(result['F'], ligand[ix])
    assert np.array_equal(result['production'], amounts[ix])
    assert np.array_equal(result['degradation'], amounts[ix]+7.)
    assert (result['donor_GN'] == -123.).all()
    assert result['ids'].tolist() == [101, 104]
    assert_allclose(result['initial_total'], cfg['cells']*cfg['initial_ligand'])
    for value in result.values():
        value[...] = 0
    for key, value in parent.items():
        assert np.array_equal(value, before[key])


def test_affine_reception_is_right_continuous_without_state_intervention():
    cfg = small()
    for time in [0., .099999999, .1, .3]:
        assert reception(cfg, 'sham', time) == (1., 0.)
        assert reception(cfg, 'low_hold', time) == (.25, 0.)
        assert reception(cfg, 'high_hold', time) == (1., .12)
    for arm, active in [('low_withdraw', (.25, 0.)),
                        ('high_withdraw', (1., .12))]:
        assert reception(cfg, arm, .099999999) == active
        assert reception(cfg, arm, .1) == (1., 0.)
        assert reception(cfg, arm, .3) == (1., 0.)
        # A first integration uses the pre-withdrawal RHS at its endpoint.
        assert reception(cfg, arm, .1, first_segment=True) == active
    with pytest.raises(ValueError, match='Unknown arm'):
        reception(cfg, 'invented', 0.)


@pytest.mark.parametrize('gain,offset', [(1., 0.), (.25, 0.), (1., .12)])
def test_analytic_augmented_jacobian_matches_centered_differences(gain, offset):
    cfg = small()
    eq = Equations(cfg)
    y = augmented(cfg, initial_state(cfg))
    f, jac = eq.evaluate(y, gain, offset)
    numerical = np.empty_like(jac)
    for j in range(len(y)):
        h = 1e-6*max(1., abs(y[j]))
        plus, minus = y.copy(), y.copy()
        plus[j] += h
        minus[j] -= h
        numerical[:, j] = (eq.evaluate(plus, gain, offset)[0] -
                           eq.evaluate(minus, gain, offset)[0])/(2*h)
    assert_allclose(jac, numerical, atol=8e-10, rtol=2e-7)
    assert f.shape == (7*cfg['cells']+2,)


def test_endogenous_amount_and_quadratures_are_unchanged_by_reception():
    cfg = small()
    n = cfg['cells']
    initial = initial_state(cfg)
    y = augmented(cfg, initial)
    # Conservation is valid even away from exact shared-pool uniformity.
    y[4*n:5*n] *= np.linspace(.8, 1.2, n)
    eq = Equations(cfg)
    native, _ = eq.evaluate(y, 1., 0.)
    q = eq.model.source(initial['x'][0, :, 1])
    k = cfg['ligand_parameters']['kdf']
    assert_allclose(native[4*n:5*n], q.mean()-k*y[4*n:5*n], atol=1e-16)
    assert_allclose(native[4*n:5*n].sum(), native[-2]-native[-1], atol=2e-17)
    assert_allclose(native[5*n:7*n], initial['x'][0, :, :2].ravel())
    allowed = np.zeros(len(native), bool)
    allowed[3:4*n:4] = True
    for gain, offset in [(.25, 0.), (1., .12)]:
        stimulated, _ = eq.evaluate(y, gain, offset)
        assert np.array_equal(stimulated[~allowed], native[~allowed])
        assert (abs(stimulated[allowed]-native[allowed]) > 0).all()
        assert_allclose(stimulated[4*n:5*n].sum(),
                        stimulated[-2]-stimulated[-1], atol=2e-17)


@pytest.fixture(scope='module')
def short_solutions():
    cfg = small()
    initial = initial_state(cfg)
    before = {key: value.copy() for key, value in initial.items()}
    cache = {}
    for arm in cfg['arms']:
        for solver in cfg['solvers']:
            result, counts = solve_case(cfg, initial, 0, arm, solver)
            assert len(counts) == 2
            assert all(c['nfev'] > 0 for c in counts)
            cache[(arm, solver)] = result
    for key in initial:
        assert np.array_equal(initial[key], before[key])
    return cfg, initial, cache


def test_short_bdf_radau_agree_and_preserve_inherited_ligand_budget(short_solutions):
    cfg, initial, cache = short_solutions
    n = cfg['cells']
    for arm in cfg['arms']:
        bdf, radau = [cache[(arm, s)] for s in cfg['solvers']]
        assert_allclose(bdf['state'], radau['state'], atol=4e-8, rtol=4e-8)
        assert_allclose(bdf['window_GN'], radau['window_GN'],
                        atol=4e-8, rtol=4e-8)
        for data in [bdf, radau]:
            assert np.array_equal(data['state'][0], augmented(cfg, initial))
            assert np.array_equal(data['boundary_before'], data['boundary_after'])
            assert_allclose(data['state'][:, 4*n:5*n].sum(-1) -
                            initial['initial_total'][0] - data['state'][:, -2] +
                            data['state'][:, -1], 0., atol=3e-15)
            assert np.ptp(data['state'][:, 4*n:5*n], axis=-1).max() < 1e-15
            for ti, time in enumerate(cfg['readout_times']):
                hi = round(time/cfg['sample_interval'])
                lo = round((time-cfg['readout_window'])/cfg['sample_interval'])
                expected = ((data['state'][hi, 5*n:7*n] -
                             data['state'][lo, 5*n:7*n])/cfg['readout_window'])
                assert_allclose(data['window_GN'][ti], expected.reshape(n, 2),
                                atol=1e-15)


def test_pulse_hold_share_exact_prefix_and_boundary_rhs_restores_native(short_solutions):
    cfg, _, cache = short_solutions
    n = cfg['cells']
    for solver in cfg['solvers']:
        for direction in ['low', 'high']:
            pulse = cache[(direction+'_withdraw', solver)]
            hold = cache[(direction+'_hold', solver)]
            prefix = pulse['times'] <= cfg['pulse_end']
            assert np.array_equal(pulse['state'][prefix], hold['state'][prefix])
            imask = pulse['internal_times'] <= cfg['pulse_end']
            hmask = hold['internal_times'] <= cfg['pulse_end']
            assert np.array_equal(pulse['internal_times'][imask],
                                  hold['internal_times'][hmask])
            assert np.array_equal(pulse['internal_state'][imask],
                                  hold['internal_state'][hmask])
            boundary = round(cfg['pulse_end']/cfg['sample_interval'])
            assert np.array_equal(pulse['signal'][boundary],
                                  pulse['state'][boundary, 4*n:5*n])
            expected, _ = Equations(cfg).evaluate(pulse['state'][boundary], 1., 0.)
            assert np.array_equal(pulse['rhs'][boundary], expected)
            assert not np.array_equal(pulse['signal'][boundary],
                                      hold['signal'][boundary])


def test_split_sham_agrees_with_independent_unsplit_integration(short_solutions):
    cfg, initial, cache = short_solutions
    eq = Equations(cfg)
    v = cfg['solvers']['Radau']
    split = cache[('sham', 'Radau')]
    reference = solve_ivp(lambda t, y: eq.evaluate(y, 1., 0.)[0],
                          (0., cfg['duration']), augmented(cfg, initial),
                          method='Radau', rtol=v['rtol'], atol=v['atol'],
                          jac=lambda t, y: eq.evaluate(y, 1., 0.)[1],
                          t_eval=split['times'])
    assert reference.success
    assert_allclose(split['state'], reference.y.T, atol=3e-9, rtol=3e-9)


def synthetic_readouts():
    cfg = small(cells=10)
    initial = initial_state(cfg)
    B = production_bounds(cfg['parameters'])
    donor = np.array([[.9, .02]]*4 + [[.02, .9]]*4 +
                     [[.5, .5], [.20, .20]])
    initial['donor_GN'] = np.broadcast_to(donor*B[:2], (2, 10, 2)).copy()
    initial['x'][..., :2] = initial['donor_GN']
    cache = {}
    for solver in cfg['solvers']:
        for arm in cfg['arms']:
            for pi in range(cfg['populations']):
                windows = np.broadcast_to(donor, (3, 10, 2)).copy()
                if arm.startswith('low'):
                    windows[:, :4] = [.02, .9]
                if arm.startswith('high'):
                    windows[:, 4:8] = [.9, .02]
                if arm.endswith('_withdraw'):
                    targets = [0, 1, 2, 3] if arm.startswith('low') else [4, 5, 6, 7]
                    windows[1:, targets[0]] = donor[targets[0]]  # recovery
                    # target1 retains the opposite profile at both later times.
                    windows[1:, targets[2]] = [.5, .5]  # unresolved coexpression
                    # Losing a strict source band is insufficient for efficacy.
                    windows[:, targets[3]] = [.75, .15] if arm.startswith('low') else [.15, .75]
                states = np.broadcast_to(augmented(cfg, initial, pi),
                                         (31, 7*cfg['cells']+2)).copy()
                indices = [round(t/cfg['sample_interval']) for t in cfg['readout_times']]
                for ti, index in enumerate(indices):
                    states[index, :4*cfg['cells']].reshape(-1, 4)[:, :2] = windows[ti]*B[:2]
                cache[(pi, arm, solver)] = dict(window_GN=windows*B[:2], state=states)
    return cfg, initial, cache


def test_positive_switch_recovery_persistence_and_unresolved_are_separate():
    cfg, initial, cache = synthetic_readouts()
    result = readouts(cfg, initial, cache)
    # Each direction has four fixed targets per preparation: one recovery,
    # one persistence, one coexpression, and one ineffective band exit.
    for key, expected in [('effective', [True, True, True, False]),
                          ('recovered', [True, False, False, False]),
                          ('persisted', [False, True, False, False]),
                          ('unresolved', [False, False, True, False]),
                          ('ineffective', [False, False, False, True])]:
        values = np.array(result[key])
        for direction, indices in enumerate([slice(0, 4), slice(4, 8)]):
            assert (values[:, direction, :, indices] == expected).all()
    assert (np.array(result['held_effective']).sum(-1) == 4).all()
    assert (np.array(result['held_sustained']).sum(-1) == 4).all()
    # The ineffective band exit passes BOTH directional-change cuts, so it
    # fails specifically because Other is not the required opposite band.
    directed = np.array(result['directed'])
    assert (directed[:, 0, 0, :, 3] > .1).all()
    assert (directed[:, 0, 1, :, 7] > .1).all()
    assert np.array(result['targets'])[:, :, 8:].sum() == 0
    for row in response_rows(cfg, result):
        assert row['eligible_ids'] == [0, 1]
        assert row['target_cells'] == 8
        assert row['totals'] == dict(effective=6, recovered=2, persisted=2,
                                     unresolved=2, ineffective=2,
                                     held_effective=8, held_sustained=8)


def test_returning_only_once_or_remaining_far_from_sham_is_not_recovery():
    cfg, initial, cache = synthetic_readouts()
    B = production_bounds(cfg['parameters'])
    for (pi, arm, solver), data in cache.items():
        if arm == 'low_withdraw':
            # First target returns at100 but coexpresses at150.
            data['window_GN'][-1, 0] = np.array([.5, .5])*B[:2]
            # Second target is in original G band, but >.05 RMS from sham.
            data['window_GN'][1:, 1] = np.array([.8, .1])*B[:2]
    result = readouts(cfg, initial, cache)
    assert not np.array(result['recovered'])[:, 0, :, :2].any()
    assert np.array(result['unresolved'])[:, 0, :, :2].all()


def test_persistence_does_not_require_nearness_to_maintained_cue():
    cfg, initial, cache = synthetic_readouts()
    B = production_bounds(cfg['parameters'])
    for (pi, arm, solver), data in cache.items():
        if arm == 'low_hold':
            data['window_GN'][1:, 1] = np.array([.1, .8])*B[:2]
    result = readouts(cfg, initial, cache)
    assert np.array(result['persisted'])[:, 0, :, 1].all()
    assert (np.array(result['cell_rms_vs_held'])[:, 1:, 0, :, 1] > .05).all()


def test_full_state_response_is_separate_from_marker_response():
    cfg, initial, cache = synthetic_readouts()
    baseline = readouts(cfg, initial, cache)
    for (pi, arm, solver), data in cache.items():
        if arm == 'high_hold':
            # Perturb receptor activity alone; marker windows are unchanged.
            data['state'][:, 2:4*cfg['cells']:4] += .56
    changed = readouts(cfg, initial, cache)
    assert np.array_equal(changed['population_rms_vs_sham'],
                          baseline['population_rms_vs_sham'])
    assert (np.array(changed['raw_full_rms_vs_sham'])[:, :, 4] >
            np.array(baseline['raw_full_rms_vs_sham'])[:, :, 4]).all()


def test_opposite_band_without_change_against_sham_is_not_effective_instruction():
    cfg, initial, cache = synthetic_readouts()
    B = production_bounds(cfg['parameters'])
    for (pi, arm, solver), data in cache.items():
        if arm == 'sham':
            # A source G cell reaches N even without instruction.
            data['window_GN'][0, 0] = np.array([.02, .9])*B[:2]
    result = readouts(cfg, initial, cache)
    assert not np.array(result['effective'])[:, 0, :, 0].any()
    assert np.array(result['ineffective'])[:, 0, :, 0].all()
    assert not np.array(result['recovered'])[:, 0, :, 0].any()
    assert not np.array(result['persisted'])[:, 0, :, 0].any()
