"""Manufactured tests of interventions; no new scientific cohort is generated."""
import copy
import json
from pathlib import Path

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal
from scipy.optimize._numdiff import approx_derivative

from embryo import growing_identity_challenge as held
from embryo import identity_next as model


def config():
    cfg = json.loads(Path('docs/growing_identity_challenge_protocol.json').read_text())
    cfg['cells'] = 3
    return cfg


def fixture(time=200., context='local'):
    x = np.array([[.8, .5, 2., .2], [1.1, .4, 2.1, .3], [.6, .9, 1.8, .25]])
    F = np.full(3, .06) if context == 'shared' else np.array([.055, .065, .058])
    state, meta = held.initialize(x, F)
    meta['challenge_parent_index'] = np.arange(3)
    # Nonzero offsets prevent a reset from passing solely because counters are
    # zero. The physical origin is adjusted to retain the exact signed budget.
    meta['noise_amount'] = np.array([[.001, -.002, .003], [-.001, .002, -.003], [.002, -.001, .003]])
    meta['projection_amount'] = np.full((3, 3), .0001)
    meta['GNR_origin'] -= meta['noise_amount']+meta['projection_amount']
    model.mark_origin(state, meta, 150)
    return dict(time=time, state=state, accepted_state=state.copy(), meta=meta)


@pytest.mark.parametrize('context', ['shared', 'local'])
@pytest.mark.parametrize('kind', ['native', 'replay', 'donor'])
def test_sparse_jacobians_and_one_way_causality(context, kind):
    cfg = config(); source = fixture(context=context)
    y, meta = source['state'], source['meta']
    replay = None
    if kind == 'replay':
        replay = model.LigandReplay(np.array([200., 210.]), np.array([[.06]*3, [.08]*3]),
                                   np.full((2, 3), .002))
    eq = model.Equations(cfg, meta, context, replay=replay, gain=.75, offset=.12,
                         target_mask=np.array([True, False, False]))
    if kind == 'donor':
        donor = model.Equations(cfg, meta, context)
        eq = model.OneWayEquations(eq, donor)
        state = np.r_[y, y]
    else:
        state = y.copy()
    numerical = approx_derivative(lambda z: eq.rhs(205., z), state, method='3-point')
    assert_allclose(eq.jacobian(205., state).toarray(), numerical, atol=3e-8, rtol=2e-7)
    if kind == 'donor':
        size = len(y); J = eq.jacobian(205., state).toarray()
        assert_array_equal(J[size:, :size], np.zeros((size, size)))
        perturbed = state.copy(); perturbed[:size] *= 1.1
        assert_array_equal(eq.rhs(205., state)[size:], eq.rhs(205., perturbed)[size:])
        # The receiver's *own* ligand is no longer its receptor input, but its
        # physical ligand and counters remain state variables.
        receiver_reception = J[3:12:4, 12:15]
        assert_array_equal(receiver_reception, np.zeros((3, 3)))
        assert np.count_nonzero(J[3:12:4, size+12:size+15]) == 3


def test_three_births_preserve_amounts_all_origins_and_full_lineage_paths():
    cfg = config(); source = fixture(); state = source['state']; meta = source['meta']
    meta['replay_index'] = np.arange(3)
    original = copy.deepcopy(source)
    for time in (200, 225, 250):
        model.mark_origin(state, meta, time)
        before, old = state.copy(), copy.deepcopy(meta); n = len(meta['capacities'])
        state, meta = model.divide_concentrations(cfg, state, meta)
        s, d = held.slices(n), held.slices(2*n)
        assert_array_equal(state[d['x']].reshape(n, 2, 4), np.repeat(before[s['x']].reshape(n, 1, 4), 2, axis=1))
        for key, width in (('production', 3), ('degradation', 3), ('F_production', 1), ('F_degradation', 1), ('transport', 1)):
            assert_allclose(state[d[key]].reshape(n, 2, width).sum(1), before[s[key]].reshape(n, width), atol=2e-16)
        for key in meta:
            if model._amount_key(key):
                assert_allclose(meta[key].reshape((n, 2)+old[key].shape[1:]).sum(1), old[key], atol=2e-16)
        for residual in held.balance_residuals(state, meta): assert_allclose(residual, 0., atol=3e-16)
    assert_array_equal(meta['path'], np.tile(['000', '001', '010', '011', '100', '101', '110', '111'], 3))
    assert_array_equal(meta['replay_index'], np.repeat(np.arange(3), 8))
    assert_array_equal(meta['generation'], np.full(24, 3))
    assert_array_equal(source['state'], original['state'])


def test_replay_has_no_extrapolation_no_clipping_and_preserves_donor_knots():
    t = np.array([0., 1., 2.]); values = np.array([[1., 2.], [2., 3.], [3., 4.]])
    replay = model.LigandReplay(t, values, np.ones_like(values))
    for time, value in zip(t, values): assert_array_equal(replay(time), value)
    assert_allclose(replay(.5, np.array([1, 0, 1])), [2.5, 1.5, 2.5], atol=0.)
    assert_allclose(replay.coarsened()(.75), [1.75, 2.75], atol=0.)
    with pytest.raises(ValueError, match='extrapolation'): replay(2.0001)
    with pytest.raises(ValueError, match='negative'):
        model.LigandReplay(np.array([0., 1.]), np.ones((2, 1)), np.array([[-10.], [10.]]))
    with pytest.raises(ValueError, match='channel'): replay(.5, np.array([3]))
    with pytest.raises(ValueError): replay.values[0, 0] = 9.


@pytest.mark.parametrize('context', ['shared', 'local'])
@pytest.mark.parametrize('solver', ['BDF', 'Radau'])
def test_joint_self_replay_matches_native_and_conserves_both_full_budgets(context, solver):
    cfg = config(); source = fixture(context=context); original = copy.deepcopy(source)
    kwargs = dict(segments=[200., 205., 210.], context=context, solver=solver,
                  readout_times=[205., 210.], sample_interval=1., readout_window=2., marker_times=[200.])
    native, nd = model.solve_extension(cfg, source, **kwargs)
    replay, rd = model.solve_extension(cfg, source, donor=source, **kwargs)
    assert len(nd['segments']) == len(rd['segments']) == 2
    for phase in range(2):
        p = f'phase{phase}_'
        assert_allclose(replay[p+'state'], native[p+'state'], atol=2e-9, rtol=2e-9)
        assert_allclose(replay['d_'+p+'state'], native[p+'state'], atol=2e-9, rtol=2e-9)
        assert_allclose(replay[p+'signal'], replay['d_'+p+'natural_signal'], atol=0.)
        for prefix in (p, 'd_'+p):
            meta = {key: replay[prefix+key] for key in held.META_KEYS}
            for field in ('state', 'internal_state'):
                for residual in held.balance_residuals(replay[prefix+field], meta): assert_allclose(residual, 0., atol=2e-12)
            assert_allclose(replay[prefix+'transport_rate'].sum(1), 0., atol=1e-16)
    for key in ('state', 'accepted_state'): assert_array_equal(source[key], original[key])
    for key in source['meta']: assert_array_equal(source['meta'][key], original['meta'][key])
    extracted = model.checkpoint_from_case(replay, 205.)
    assert extracted['source_phase'] == 1
    assert_array_equal(extracted['state'], replay['phase1_initial'])
    with pytest.raises(ValueError, match='accepted phase endpoints'):
        model.checkpoint_from_case(replay, 206.)


@pytest.mark.parametrize('solver', ['BDF', 'Radau'])
def test_postestablishment_birth_maps_unchanged_donor_to_both_daughters(solver):
    cfg = config(); source = fixture(); saved = copy.deepcopy(source)
    output, diag = model.solve_extension(cfg, source, donor=source,
        segments=[200., 205., 215.], context='local', solver=solver,
        readout_times=[205., 215.], division_times=[205.], marker_times=[200., 205.],
        sample_interval=1., readout_window=2., target_parent=1, probe=True)
    assert [row['cells'] for row in diag['segments']] == [3, 6]
    assert output['phase1_state'].shape == (11, 96)
    assert output['d_phase1_state'].shape == (11, 48)
    assert output['phase1_path'].dtype.itemsize >= np.dtype('U1').itemsize
    assert_array_equal(output['phase1_replay_index'], np.repeat(np.arange(3), 2))
    assert_array_equal(output['phase1_signal'], np.repeat(output['d_phase1_natural_signal'], 2, axis=1))
    assert_array_equal(output['phase1_target'], np.repeat(np.arange(3) == 1, 2))
    assert_array_equal(output['d_boundary1_state_before'], output['d_boundary1_state_after'])
    assert_array_equal(output['w0_state'], output['boundary1_state_before'])
    after = model.checkpoint_from_case(output, 205.)
    assert after['state'].shape == (96,)
    assert after['source_phase'] == 1
    for p in ('phase1_', 'd_phase1_'):
        meta = {key: output[p+key] for key in held.META_KEYS}
        for residual in held.balance_residuals(output[p+'state'], meta): assert_allclose(residual, 0., atol=3e-12)
    assert_array_equal(source['state'], saved['state'])


def test_additive_reciprocal_cue_changes_reception_but_not_physical_ligand_rates():
    cfg = config(); source = fixture(time=100.)
    y, meta = source['state'], source['meta']; target = np.array([False, True, False])
    native = model.Equations(cfg, meta, 'local')
    cue = model.Equations(cfg, meta, 'local', offset=.12, target_mask=target)
    assert_array_equal(cue.signal(y), y[12:15]+.12*target)
    a, b = native.rhs(100., y), cue.rhs(100., y)
    for key in ('F', 'F_production', 'F_degradation', 'transport'):
        assert_array_equal(a[held.slices(3)[key]], b[held.slices(3)[key]])
    assert a[7] != b[7]
    output, _ = model.solve_extension(cfg, source, segments=[100., 105., 110.],
        context='local', solver='BDF', readout_times=[105., 110.],
        cue_interval=[100., 105.], cue_offset=.12, target_parent=1,
        sample_interval=1., readout_window=2.)
    assert_array_equal(output['phase0_beta'], .12*target)
    assert_array_equal(output['phase1_beta'], np.zeros(3))
    assert_array_equal(output['boundary1_state_before'], output['boundary1_state_after'])
    assert_array_equal(output['w1_signal'], output['w1_F'])


def test_reject_unknown_metadata_accepted_state_mismatch_and_unregistered_events():
    cfg = config(); source = fixture()
    wrong = copy.deepcopy(source); wrong['accepted_state'][0] += .001
    kwargs = dict(segments=[200., 210.], context='local', solver='BDF',
                  readout_times=[210.], readout_window=2.)
    with pytest.raises(ValueError, match='accepted'): model.solve_extension(cfg, wrong, **kwargs)
    wrong = copy.deepcopy(source); wrong['meta']['untracked_amount'] = np.zeros(3)
    with pytest.raises(ValueError, match='Unknown'): model.divide_concentrations(cfg, wrong['state'], wrong['meta'])
    with pytest.raises(ValueError, match='segment-start'): model.solve_extension(cfg, source, division_times=[205.], **kwargs)
    with pytest.raises(ValueError, match='overwritten'): model.mark_origin(source['state'], source['meta'], 150)
    with pytest.raises(ValueError, match='explicit segment'): model.solve_extension(cfg, source, cue_interval=[201., 209.], **kwargs)
