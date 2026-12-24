"""Manufactured checks for isolated-cell control, fluxes, roots and observations."""
import copy
import json
from pathlib import Path

import numpy as np
import pytest
from numpy.testing import assert_allclose

from embryo.intrinsic_memory import (Equations, context_variants, extract_initial,
    initial_state, readouts, signal, solve_case, validate)
from benchmarks.stage_response.intrinsic_memory import CaseStore, plan, summarize

ROOT = Path(__file__).parents[1]
CFG = json.loads((ROOT / 'docs/intrinsic_memory_protocol.json').read_text())


def small():
    cfg = copy.deepcopy(CFG)
    cfg.update(populations=1, duration=.2, segments=[0., .1, .11, .2],
               readout_times=[.1, .11, .15, .2], readout_window=.01,
               sample_interval=.001, maximum_integrations=96, maximum_segments=288)
    cfg['pulse'].update(start=.1, end=.11)
    x = np.array([[[[1.9, .02, 3., .6], [.02, 1.7, 1., .05]]]] * 2)
    x[1, ..., 0] *= 1.0001
    initial = dict(x=x, source_F=np.array([[[.03, .09]], [[.031, .091]]]),
                   targets=np.array([[0], [1]]), capacities=np.array([[.45, .55]]),
                   source_dt=np.array([.000625, .00125]), ids=np.array([0]),
                   uniform_state=np.array(cfg['uniform_state']), source_GN=x[..., :2].copy(),
                   source_codes=np.broadcast_to([1, 0], (2, 1, 2)).copy())
    initial['wash_amount'] = initial['capacities'][None] * (cfg['common_signal'] - initial['source_F'])
    return cfg, initial


def test_full_seventeen_variable_analytic_jacobian_all_contexts():
    cfg, _ = small(); y = np.r_[[.7, .8, 2., .2, .06], np.arange(12) * .1]
    for context in cfg['contexts']:
        eq = Equations(cfg, context, .45)
        for S in [cfg['common_signal'], cfg['common_signal'] * 1.1]:
            analytic = eq.jacobian(y, S)
            numeric = np.column_stack([(eq.rhs(y + np.eye(17)[j] * 1e-6, S) -
                                        eq.rhs(y - np.eye(17)[j] * 1e-6, S)) / 2e-6
                                       for j in range(17)])
            assert_allclose(analytic, numeric, atol=4e-9, rtol=2e-7)
        eq.jacobian = lambda *args: (_ for _ in ()).throw(RuntimeError('Jacobian in RHS'))
        assert np.isfinite(eq.rhs(y)).all()


def test_implicit_autocrine_input_and_explicit_common_input_are_distinct():
    cfg, _ = small(); y = np.r_[[.7, .8, 2., .2, .06], np.zeros(12)]
    common, auto, blocked = [Equations(cfg, c, .45) for c in ['common', 'autocrine', 'blocked']]
    y2 = y.copy(); y2[4] *= 1.5
    assert_allclose(common.rhs(y)[:4], common.rhs(y2)[:4], atol=0, rtol=0)
    assert auto.rhs(y)[3] != auto.rhs(y2)[3]
    assert blocked.rhs(y)[3] == blocked.rhs(y2)[3]
    assert common.rhs(y)[4] == auto.rhs(y)[4] == blocked.rhs(y)[4]
    for context in cfg['contexts']:
        eq = Equations(cfg, context, .45); rhs = eq.rhs(y)
        assert_allclose(.45 * rhs[:4], rhs[7:11] - rhs[11:15], atol=1e-15)
        assert_allclose(.45 * rhs[4], rhs[15] - rhs[16], atol=1e-16)


def test_no_auto_removes_only_declared_production_and_keeps_loss_and_ligand():
    cfg, _ = small(); y = np.r_[[.7, .8, 2., .2, .06], np.zeros(12)]
    full, ablated = [Equations(cfg, c, .45) for c in ['common', 'no_auto']]
    a, b = full.rhs(y), ablated.rhs(y)
    assert a[0] > b[0] and a[1] > b[1]
    assert_allclose(a[2:7], b[2:7], atol=0, rtol=0)
    assert_allclose(a[9:], b[9:], atol=0, rtol=0)


def test_extract_and_initialization_preserve_raw_sources_and_new_cell_budgets():
    cfg, initial = small()
    source = dict(x=initial['x'], F=initial['source_F'], targets=initial['targets'],
                  capacities=initial['capacities'][0], donor_GN=initial['source_GN'],
                  source_dt=initial['source_dt'], ids=initial['ids'])
    uniform = dict(x=np.broadcast_to(np.array(cfg['uniform_state']), (24, 16, 4)))
    result = extract_initial(cfg, source, uniform)
    assert np.array_equal(result['x'], initial['x'])
    assert not np.array_equal(result['x'][0], result['x'][1])
    assert np.array_equal(result['wash_amount'], initial['wash_amount'])
    native = initial_state(cfg, result, 0, 0, 'G', 'native')
    mixed = initial_state(cfg, result, 0, 0, 'G', 'mix10')
    reset = initial_state(cfg, result, 0, 0, 'G', 'RE_reset')
    assert_allclose(mixed[:4], .9 * native[:4] + .1 * result['uniform_state'], atol=0, rtol=0)
    assert np.array_equal(reset[:2], native[:2])
    assert np.array_equal(reset[2:4], result['uniform_state'][2:])
    for state in [native, mixed, reset]:
        assert state[4] == cfg['common_signal'] and not state[5:].any()


def test_pulse_prefix_right_continuity_and_all_species_budgets():
    cfg, initial = small()
    for solver in cfg['solvers']:
        native, _ = solve_case(cfg, initial, 0, 0, 'G', 'common', 'native', solver)
        pulse, _ = solve_case(cfg, initial, 0, 0, 'G', 'common', 'pulse', solver)
        mask = native['times'] <= cfg['pulse']['start']
        assert np.array_equal(native['state'][mask], pulse['state'][mask])
        a = native['internal_times'] <= cfg['pulse']['start']
        b = pulse['internal_times'] <= cfg['pulse']['start']
        assert np.array_equal(native['internal_times'][a], pulse['internal_times'][b])
        assert np.array_equal(native['internal_state'][a], pulse['internal_state'][b])
        assert np.array_equal(pulse['boundary_before'], pulse['boundary_after'])
        i, j = [round(t / cfg['sample_interval']) for t in [cfg['pulse']['start'], cfg['pulse']['end']]]
        assert pulse['signal'][i] == cfg['common_signal'] * 1.1
        assert pulse['signal'][j] == cfg['common_signal']
        for y in [pulse['state'], pulse['internal_state']]:
            assert abs(.45 * (y[:, :4] - y[0, :4]) - y[:, 7:11] + y[:, 11:15]).max() < 2e-14
            assert abs(.45 * (y[:, 4] - y[0, 4]) - y[:, 15] + y[:, 16]).max() < 2e-16


def test_exact_physical_root_and_secondary_solver_without_ode_integration():
    cfg, _ = small(); eq = Equations(cfg, 'common', .45)
    x = np.array(cfg['uniform_state']); F = float(eq.l['vsf'] * x[1]**4 /
        (eq.l['Kaf']**4 + x[1]**4) / eq.l['kdf'])
    result, messages = eq.equilibrium(np.r_[x, F])
    assert result['root_qualified'] and result['settled']
    assert result['root_residual'] < 1e-12 and result['root_match'] < 1e-10
    assert len(messages) == 2
    assert_allclose(result['root_state'], np.r_[x, F], rtol=1e-10, atol=1e-11)


def test_full_manufactured_matrix_has_exact_counts_and_bounded_store(tmp_path):
    cfg, initial = small(); cache = {}; (tmp_path / 'cases').mkdir()
    assert len(plan(cfg)) == 96 and len(context_variants(cfg)) == 12
    for task in plan(cfg):
        key = tuple(task[k] for k in ['source_clock', 'pi', 'profile', 'context', 'variant', 'solver'])
        case, _ = solve_case(cfg, initial, *key); cache[key] = case
        np.savez_compressed(tmp_path / 'cases' / (task['key'] + '.npz'), **case)
    result = summarize(cfg, initial, cache)
    assert result['numerical_pass'], [c for c in result['numerical_checks'] if not c['passed']]
    assert result['trajectory_count'] == 96 and result['solver_segments'] == 288
    assert not np.asarray(result['readouts']['settled']).any()
    assert not np.asarray(result['readouts']['conditional_memory']).any()
    assert len(result['rows']) == 16 and len(result['robust_rows']) == 8
    assert np.asarray(result['readouts']['GN']).shape == (2, 2, 12, 1, 2, 4, 2)
    store = CaseStore(tmp_path)
    assert 'internal_state' not in store.readout_case((0, 0, 'G', 'common', 'native', 'BDF'))
    assert readouts(cfg, initial, store) == result['readouts']


def test_invalid_schedule_or_unregistered_variant_is_rejected():
    cfg, _ = small(); cfg['segments'][1] = .101
    with pytest.raises(ValueError):
        validate(cfg)


def test_full_circuit_memory_is_distinct_from_GN_encoding_and_joint_sources():
    cfg, initial = small(); B = Equations(cfg, 'common', .45).B; cache = {}
    times = np.arange(201) * .001
    profiles = np.array([[.9, .01, .5, .4], [.01, .9, .2, .05]]) * B
    for task in plan(cfg):
        ci, pi, profile, context, variant, solver = [task[k] for k in
            ['source_clock', 'pi', 'profile', 'context', 'variant', 'solver']]
        fi = cfg['profiles'].index(profile); x = profiles[fi].copy()
        if context == 'no_auto':
            x = profiles[1].copy()
        state = np.zeros((201, 17)); state[:, :4] = x
        state[:, 4] = cfg['common_signal']
        state[:, 7 + fi] = 20 * initial['capacities'][pi, fi] * x[fi]
        windows = np.broadcast_to(x[:2], (4, 2)).copy()
        if context == 'common' and variant == 'pulse' and profile == 'G':
            windows[1, 0] += .02 * B[0]
        root_state = np.r_[x, cfg['common_signal']]
        if context == 'common' and variant == 'RE_reset' and ci == 1 and profile == 'G':
            root_state[:4] = profiles[1]
        key = (ci, pi, profile, context, variant, solver)
        cache[key] = dict(times=times, state=state, signal=np.full(201, cfg['common_signal']),
            window_GN=windows, root_state=root_state, root_qualified=np.array(True),
            settled=np.array(True), root_max_real=np.array(-.1), root_distance=np.array(0.))
    out = readouts(cfg, initial, cache)
    assert np.asarray(out['conditional_memory']).all()
    assert not np.asarray(out['robust']['GN_encoded_memory']).any()
    assert np.asarray(out['conditional_memory_with_response']).all()
    assert not np.asarray(out['GN_encoded_memory_with_response'])[1].any()
    assert out['source_sensitive']['context_GN_encoded_memory']['common']
    no_auto = context_variants(cfg).index(('no_auto', 'native'))
    assert np.asarray(out['pair_merged'])[:, :, no_auto].all()
    assert not np.asarray(out['context_memory']['no_auto']).any()
    cfg, _ = small(); cfg['variants']['common'].append('dose_search')
    with pytest.raises(ValueError):
        validate(cfg)
