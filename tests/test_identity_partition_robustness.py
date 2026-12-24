"""Manufactured event/conservation tests, without new scientific preparations."""
import copy
import json
from pathlib import Path

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

from embryo import growing_identity_challenge as held
from embryo import identity_next as native
from embryo import identity_partition_robustness as model
from embryo.progenitor_formation import production_bounds


def config():
    return json.loads(Path('docs/identity_partition_robustness_protocol.json').read_text())


def fixture():
    cfg = config()
    x = np.array([[2., .01, 3., .4], [.01, 1.8, 2., .1], [.8, .5, 2., .2]])
    state, meta = held.initialize(x, [.06, .07, .065])
    for _ in range(2): state, meta = native.divide_concentrations(cfg, state, meta)
    n = len(meta['capacities']); V = meta['capacities']
    meta['noise_amount'] = V[:, None]*np.tile([.001, -.002, .003], (n, 1))
    meta['projection_amount'] = V[:, None]*np.full((n, 3), .0001)
    meta['GNR_origin'] -= meta['noise_amount']+meta['projection_amount']
    state[7*n:10*n] = (V[:, None]*np.full((n, 3), .2)).ravel()
    state[10*n:13*n] = (V[:, None]*np.full((n, 3), .1)).ravel()
    meta['GNR_origin'] -= V[:, None]*.1
    meta['challenge_parent_index'] = np.arange(n)
    for time in (100, 125, 150): native.mark_origin(state, meta, time)
    return dict(time=200., state=state, accepted_state=state.copy(), meta=meta)


def test_opposed_partition_conserves_every_gene_counter_and_inherited_amount():
    cfg = config(); source = fixture(); y, meta = source['state'], source['meta']
    native.mark_origin(y, meta, 200); n = len(meta['capacities']); saved = copy.deepcopy(source)
    z, children = model.divide_amounts(cfg, y, meta)
    V, W = meta['capacities'], children['capacities']
    xb, xa = y[:4*n].reshape(n, 4), z[:8*n].reshape(n, 2, 4)
    expected = np.array([[.35, .55, .45], [.65, .45, .55]])
    amounts = (W[:, None]*z[:8*n].reshape(2*n, 4)[:, :3]).reshape(n, 2, 3)
    assert_allclose(amounts, V[:, None, None]*xb[:, None, :3]*expected, atol=4e-16)
    assert_allclose(amounts.sum(1), V[:, None]*xb[:, :3], atol=4e-16)
    assert_array_equal(xa[:, :, 3], np.repeat(xb[:, 3, None], 2, axis=1))
    for name in ('production', 'degradation'):
        ss, dd = held.slices(n)[name], held.slices(2*n)[name]
        assert_allclose(z[dd].reshape(n, 2, 3), y[ss].reshape(n, 1, 3)*expected, atol=0.)
    for name in meta:
        if native._amount_key(name):
            old = np.asarray(meta[name]); after = children[name].reshape((n, 2)+old.shape[1:])
            assert_allclose(after.sum(1), old, atol=5e-16)
            if name != 'F_origin': assert_allclose(after, old[:, None]*expected, atol=0.)
    assert children['path'].dtype.itemsize >= np.dtype('U3').itemsize
    assert len({(a, p) for a, p in zip(children['ancestor'], children['path'])}) == 2*n
    for residual in held.balance_residuals(z, children): assert_allclose(residual, 0., atol=4e-16)
    assert_array_equal(y, saved['state'])
    for name in meta: assert_array_equal(meta[name], saved['meta'][name])


@pytest.mark.parametrize('context', ['shared', 'local'])
def test_raised_postbirth_envelope_is_inward_without_changing_original_scales(context):
    cfg = config(); B = production_bounds(cfg['parameters'])
    state, meta = held.initialize(np.tile(B*np.array([1., 1., 1., .5]), (3, 1)), .06)
    after, children = model.divide_amounts(cfg, state, meta)
    n = len(children['capacities']); eq = native.Equations(cfg, children, context)
    upper = held.invariant_bounds(eq, after)
    assert np.any(after[:4*n].reshape(n, 4)[:, :2] > B[:2])
    assert_array_equal(upper[:4*n].reshape(n, 4)[:, :3], np.maximum(B[:3], after[:4*n].reshape(n, 4)[:, :3]))
    at_upper = after.copy(); at_upper[:5*n] = upper
    assert np.max(eq.rhs(225., at_upper)[:4*n].reshape(n, 4)[:, :3]) <= 1e-14
    assert np.max(eq.rhs(225., at_upper)[4*n:5*n]) <= 1e-14
    at_zero = after.copy(); at_zero[:5*n] = 0.
    assert np.min(eq.rhs(225., at_zero)[:5*n]) >= 0.
    at_upper[:4*n].reshape(n, 4)[:, 3] = 1.
    assert np.max(eq.rhs(225., at_upper)[:4*n].reshape(n, 4)[:, 3]) <= 0.
    # The envelope is an invariant-state certificate, never a new error scale.
    assert_array_equal(production_bounds(cfg['parameters']), B)
    assert np.min(after[:5*n]) >= 0.


@pytest.mark.parametrize('solver', ['BDF', 'Radau'])
def test_copying_wrapper_exactly_matches_qualified_native_clock_and_no_birth_control(solver):
    cfg = config(); source = fixture()
    for arm, divisions in (('native_no_birth', []), ('copy_birth', [225.])):
        task = dict(context='local', solver=solver, target_parent=0, origin='sham', arm=arm)
        out, diagnostics = model.solve_case(cfg, source, task)
        reference, _ = native.solve_extension(cfg, source, segments=[200., 225., 300.],
            context='local', solver=solver, readout_times=[225., 250., 300.],
            target_parent=0, division_times=divisions, marker_times=[200., 225.])
        for phase in (0, 1):
            for name in ('state', 'internal_state', 'rhs', 'signal', 'natural_signal'):
                assert_array_equal(out[f'phase{phase}_{name}'], reference[f'phase{phase}_{name}'])
        for wi in range(3):
            for name in ('GN', 'GNRE', 'state'): assert_array_equal(out[f'w{wi}_{name}'], reference[f'w{wi}_{name}'])
        assert [row['phase'] for row in diagnostics['segments']] == [0, 1]
        assert_array_equal(out['w0_state'], out['boundary1_state_before'])


@pytest.mark.parametrize('solver', ['BDF', 'Radau'])
def test_biased_continuation_uses_actual_postevent_stock_and_retains_all_native_budgets(solver):
    cfg = config(); source = fixture(); saved = copy.deepcopy(source)
    out, diagnostics = model.solve_case(cfg, source, dict(context='local', solver=solver,
        target_parent=0, origin='sham', arm='biased_birth'), probe=True)
    assert len(diagnostics['segments']) == 2
    n = len(source['meta']['capacities']); nn = 2*n
    assert_allclose(out['boundary1_gene_amount_fractions'], [[.35, .55, .45], [.65, .45, .55]], atol=1e-16, rtol=0.)
    after = out['boundary1_state_after']; V = out['boundary1_capacities_after']
    assert_array_equal(out['phase1_marker_amount225'], V[:, None]*after[:4*nn].reshape(nn, 4)[:, :3])
    assert_array_equal(out['phase1_production_origin225'], after[7*nn:10*nn].reshape(nn, 3))
    for phase in (0, 1):
        p = f'phase{phase}_'; meta = model.phase_meta(out, phase)
        assert_array_equal(out[p+'signal'], out[p+'natural_signal'])
        for field in ('state', 'internal_state'):
            for residual in held.balance_residuals(out[p+field], meta): assert_allclose(residual, 0., atol=4e-12)
            assert np.max(out[p+field][:, :len(out[p+'physical_upper'])]-out[p+'physical_upper']) <= cfg['limits']['physical_box']
    assert_array_equal(source['state'], saved['state'])


def test_source_extraction_uses_original_checkpoint_not_already_added_marker200():
    source = fixture(); data = dict(checkpoint_time=np.array(200.), checkpoint_state=source['state'],
        checkpoint_accepted_state=source['state'].copy(), phase0_internal_state=source['state'][None].copy())
    for key, value in source['meta'].items(): data['checkpoint_'+key] = value
    data['phase0_marker_amount200'] = np.ones((len(source['meta']['capacities']), 3))
    recovered = model.source_checkpoint(data)
    assert 'marker_amount200' not in recovered['meta']
    assert_array_equal(recovered['state'], source['state'])
    bad = copy.deepcopy(data); bad['checkpoint_accepted_state'][0] += .001
    with pytest.raises(ValueError, match='disagree'): model.source_checkpoint(bad)
    bad = copy.deepcopy(data); bad['checkpoint_marker_amount200'] = data['phase0_marker_amount200']
    with pytest.raises(ValueError, match='precede'): model.source_checkpoint(bad)


def test_no_partition_parameter_search_and_no_unknown_metadata_loss():
    cfg = config(); source = fixture()
    with pytest.raises(ValueError, match='fixed positive'):
        model.divide_amounts(dict(cfg, biased_gene_amount_left=[.4, .5, .45]), source['state'], source['meta'])
    bad = copy.deepcopy(source); bad['meta']['unknown_amount'] = np.zeros(len(bad['meta']['capacities']))
    with pytest.raises(ValueError, match='Unknown'):
        model.divide_amounts(cfg, bad['state'], bad['meta'])
