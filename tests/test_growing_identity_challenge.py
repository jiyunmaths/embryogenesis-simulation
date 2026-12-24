"""Manufactured kernel tests; no fresh scientific preparation is integrated."""
import copy
import json
from pathlib import Path

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal
from scipy.optimize._numdiff import approx_derivative

from embryo import growing_identity_challenge as model


def config():
    cfg = json.loads(Path('docs/growing_identity_challenge_protocol.json').read_text())
    cfg.update(cells=3, populations=1)
    return cfg


def fixture(cfg, count='growing', context='local'):
    # Deliberately nonuniform physical states, not one of the new preparation
    # streams. Nonzero signed stochastic offsets expose accidental budget resets.
    x = np.array([[.8, .5, 2., .2], [1.1, .4, 2.1, .3], [.6, .9, 1.8, .25]])
    F = np.full(3, .06) if context == 'shared' else np.array([.055, .065, .058])
    y, meta = model.initialize(x, F)
    if count == 'growing': y, meta = model.divide_concentrations(cfg, y, meta)
    n = len(meta['capacities']); V = meta['capacities']; s = model.slices(n)
    P, D = .15*V[:, None]*np.ones((n, 3)), .1*V[:, None]*np.ones((n, 3))
    W = .002*V[:, None]*(-1.)**np.arange(n)[:, None]*np.ones((n, 3))
    C = .001*V[:, None]*np.ones((n, 3))
    y[s['production']], y[s['degradation']] = P.ravel(), D.ravel()
    meta['noise_amount'], meta['projection_amount'] = W, C
    meta['GNR_origin'] = V[:, None]*y[s['x']].reshape(n, 4)[:, :3]-P+D-W-C
    y[s['quad']] = (100*y[s['x']].reshape(n, 4)[:, :2]).ravel()
    GN = y[s['x']].reshape(n, 4)[:, :2]
    return dict(state=y, accepted_state=y.copy(), meta=meta, GN90=GN.copy(), GN100=GN.copy())


def test_both_births_copy_concentrations_and_conserve_all_amounts_and_noise():
    cfg = config(); source = fixture(cfg); y, meta = model.checkpoint(source)
    model._mark_origin(y, meta, 125); model._mark_origin(y, meta, 150)
    before = copy.deepcopy(meta); z, children = model.divide_concentrations(cfg, y, meta)
    n = len(meta['capacities']); ss, dd = model.slices(n), model.slices(2*n)
    for key, width in (('x', 4), ('quad', 2)):
        assert_array_equal(z[dd[key]].reshape(n, 2, width), np.repeat(y[ss[key]].reshape(n, 1, width), 2, axis=1))
    assert_array_equal(z[dd['F']].reshape(n, 2), np.repeat(y[ss['F']][:, None], 2, axis=1))
    for key, width in (('production', 3), ('degradation', 3), ('F_production', 1), ('F_degradation', 1), ('transport', 1)):
        assert_allclose(z[dd[key]].reshape(n, 2, width).sum(1), y[ss[key]].reshape(n, width), atol=2e-17)
    for key in model.AMOUNT_META_KEYS:
        value = meta[key]
        assert_allclose(children[key].reshape((n, 2)+value.shape[1:]).sum(1), value, atol=3e-16)
    assert_array_equal(children['challenge_parent_index'], np.repeat(np.arange(n), 2))
    assert_array_equal(children['ancestor'], np.repeat(meta['ancestor'], 2))
    assert_array_equal(children['path'], np.tile(['00', '01', '10', '11'], 3))
    assert_allclose(sum(children['capacities']), 3., atol=1e-15)
    for key in meta: assert_array_equal(meta[key], before[key])
    for residual in model.balance_residuals(z, children): assert_allclose(residual, 0., atol=2e-16)


@pytest.mark.parametrize('context', ['shared', 'local'])
@pytest.mark.parametrize('pulse', [False, True])
def test_analytic_jacobian_and_closed_physics_include_reception_chain_rule(context, pulse):
    cfg = config(); y, meta = model.checkpoint(fixture(cfg, context=context))
    eq = model.Equations(cfg, meta, context, target_parent=2, pulse_active=pulse)
    numerical = approx_derivative(lambda state: eq.rhs(110., state), y, method='3-point')
    assert_allclose(eq.jacobian(110., y).toarray(), numerical, atol=3e-8, rtol=2e-7)
    rhs = eq.rhs(110., y); n = eq.n; s = model.slices(n)
    gene_rate = eq.V[:, None]*rhs[s['x']].reshape(n, 4)[:, :3]-rhs[s['production']].reshape(n, 3)+rhs[s['degradation']].reshape(n, 3)
    ligand_rate = eq.V*rhs[s['F']]-rhs[s['F_production']]+rhs[s['F_degradation']]-rhs[s['transport']]
    assert_allclose(gene_rate, 0., atol=3e-16); assert_allclose(ligand_rate, 0., atol=2e-18)
    assert_allclose(eq.V@eq.flow(y), 0., atol=2e-18)
    if pulse:
        alpha = np.ones(n); alpha[2] = .25
        assert_array_equal(eq.signal(y), eq.natural_signal(y)*alpha)
        sham = model.Equations(cfg, meta, context, target_parent=2)
        # A receptor perturbation affects neither ligand chemistry nor its
        # production/loss/transport counters at the same physical state.
        for key in ('F', 'F_production', 'F_degradation', 'transport'):
            assert_array_equal(rhs[s[key]], sham.rhs(110., y)[s[key]])


def test_checkpoint_rejects_diagnostic_endpoint_and_missing_signed_offsets():
    cfg = config(); source = fixture(cfg); broken = copy.deepcopy(source)
    broken['accepted_state'][0] += .01
    with pytest.raises(ValueError, match='accepted'): model.checkpoint(broken)
    broken = copy.deepcopy(source); del broken['meta']['noise_amount']
    with pytest.raises(ValueError, match='stochastic'): model.checkpoint(broken)
    broken = copy.deepcopy(source); broken['meta']['projection_amount'][0, 0] = -.1
    with pytest.raises(ValueError, match='projection'): model.checkpoint(broken)
    broken = copy.deepcopy(source); broken['meta']['unregistered_amount'] = np.zeros(6)
    with pytest.raises(ValueError, match='Unknown'): model.divide_concentrations(cfg, broken['state'], broken['meta'])


@pytest.mark.parametrize('context', ['shared', 'local'])
@pytest.mark.parametrize('solver', ['BDF', 'Radau'])
def test_manufactured_suffix_uses_exact_checkpoint_birth_withdrawal_and_budgets(context, solver):
    from benchmarks.stage_response import growing_identity_challenge_audit as audit
    cfg = config(); source = fixture(cfg, context=context); saved = copy.deepcopy(source)
    task = dict(context=context, population='growing', cue='pulse', solver=solver, target_parent=2, key='manufactured')
    out, diagnostic = model.solve_case(cfg, source, task, probe=True)
    assert len(diagnostic['segments']) == 3
    assert_array_equal(out['checkpoint_state'], source['accepted_state'])
    assert_array_equal(out['boundary0_state_before'], out['boundary0_state_after'])
    assert_array_equal(out['boundary2_state_before'], out['boundary2_state_after'])
    assert out['boundary1_kind'] == 'division' and out['boundary2_kind'] == 'pulse_withdrawal'
    assert_array_equal(out['phase0_target'], np.arange(6) == 2)
    assert_array_equal(out['phase1_target'], np.repeat(np.arange(6) == 2, 2))
    assert_array_equal(out['phase2_alpha'], np.ones(12))
    assert_array_equal(out['phase1_state'][0], out['boundary1_state_after'])
    assert_array_equal(out['phase0_state'][-1], out['boundary1_state_before'])
    assert_array_equal(out['phase1_state'][-1], out['phase2_state'][0])
    assert out['w0_phase_index'] == 1 and out['w1_phase_index'] == out['w2_phase_index'] == 2
    assert np.array_equal(out['w0_signal'][out['w0_target']], .25*out['w0_F'][out['w0_target']])
    for phase in range(3):
        p = f'phase{phase}_'
        meta = {key: out[p+key] for key in model.META_KEYS}
        for field in ('state', 'internal_state'):
            for residual in model.balance_residuals(out[p+field], meta): assert_allclose(residual, 0., atol=2e-12)
        assert_allclose(out[p+'transport_rate'].sum(1), 0., atol=1e-16)
    for key in ('state', 'accepted_state', 'GN90', 'GN100'): assert_array_equal(source[key], saved[key])
    for key in source['meta']: assert_array_equal(source['meta'][key], saved['meta'][key])
    book = audit.CheckBook()
    rebuilt = audit.audit_suffix_case(cfg, source, task, out, book, probe=True)
    assert book.receipt()['passed'], book.receipt()['failed_checks']
    assert len(rebuilt['windows']) == 3
    corrupted = copy.deepcopy(out)
    corrupted['phase1_internal_state'][1, 4*12] += .001
    book = audit.CheckBook()
    audit.audit_suffix_case(cfg, source, task, corrupted, book, probe=True)
    assert any('accepted/ligand_budget' in row['name'] for row in book.receipt()['failed_checks'])


def test_empty_target_pulse_and_sham_are_exactly_identical_and_uniform_birth_is_not_a_cue():
    cfg = config(); source = fixture(cfg, count='undivided', context='shared')
    task = dict(context='shared', population='undivided', solver='BDF', target_parent=-1)
    sham, _ = model.solve_case(cfg, source, dict(task, cue='sham'))
    pulse, _ = model.solve_case(cfg, source, dict(task, cue='pulse'))
    for key in sham:
        if key.endswith('kind') or key == 'cue': continue
        assert_array_equal(sham[key], pulse[key])
    x = np.tile(np.array(cfg['initial_cell']), (3, 1)); y, meta = model.initialize(x, cfg['initial_ligand'])
    a, ma = model.divide_concentrations(cfg, y, meta)
    b, mb = model.divide_concentrations(cfg, a, ma)
    eq = model.Equations(cfg, mb, 'local')
    assert_array_equal(b[:4*eq.n].reshape(eq.n, 4), np.tile(x[0], (12, 1)))
    assert_array_equal(eq.flow(b), np.zeros(12))
    assert_allclose(eq.rhs(150., b)[:4*eq.n].reshape(eq.n, 4), np.tile(eq.rhs(150., b)[:4], (12, 1)), atol=0.)


def test_nonuniform_manufactured_prefix_reference_both_methods_and_conservative_first_birth():
    cfg = config(); refs = []
    for solver in ('BDF', 'Radau'):
        out, diagnostic = model.prefix_reference(cfg, 'local', 'growing', solver)
        assert len(diagnostic['segments']) == 2
        assert out['phase0_state'].shape == (51, 48) and out['phase1_state'].shape == (51, 96)
        assert_array_equal(out['checkpoint_state'], out['phase1_internal_state'][-1])
        assert out['GN90'].shape == out['GN100'].shape == (6, 2)
        for phase in (0, 1):
            p = f'phase{phase}_'; meta = {key:out[p+key] for key in model.META_KEYS}
            for residual in model.balance_residuals(out[p+'state'], meta): assert_allclose(residual, 0., atol=3e-12)
        refs.append(out)
    assert_allclose(refs[0]['checkpoint_state'][:30], refs[1]['checkpoint_state'][:30], atol=2e-9, rtol=2e-9)

