import copy
import json
from pathlib import Path

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

from embryo import endogenous_identity as parent
from embryo import neighbor_recovery_factorial as model
from benchmarks.stage_response import neighbor_recovery_factorial as runner


def config():
    p = json.loads(Path('docs/identity_feedback_recovery_protocol.json').read_text())
    cfg = dict(p['recovery'], **{k:p[k] for k in ('parameters', 'ligand_parameters', 'common_signal')},
               limits=p['recovery_limits'], references=p['references'])
    cfg.update(cells=4, populations=2, permutation=[0, 2, 1, 3])
    return cfg


def fixture(cfg):
    B = np.array([2.202, 1.856]); GN = np.array([[.05, .95], [.95, .05], [.5, .5], [.5, .5]])*B
    x = np.c_[GN, np.full(4, 2.), np.full(4, .2)]
    y, meta = parent.initialize(x, np.full(4, .062))
    y, meta = parent.divide(cfg, y, meta); n = len(meta['capacities'])
    # Manufactured consistent amount counters, with a nonzero inherited past.
    y[7*n:10*n] = 7.; y[10*n:13*n] = 7.
    X = y[:4*n].reshape(n, 4)
    def at(t):
        z = y.copy(); z[5*n:7*n] = t*X[:, :2].ravel(); return z
    data = dict(source_GNRE=x, source_F=np.full(4, .062), source_capacities=np.ones(4),
        phase1_times=np.array([65., 75.]), phase1_state=np.stack([at(65), at(75)]),
        phase1_capacities=meta['capacities'], phase2_times=np.array([90., 100.]),
        phase2_state=np.stack([at(90), at(100)]), phase2_internal_times=np.array([90., 100.]),
        phase2_internal_state=np.stack([at(90), at(100)]), w1_time=np.array(100.),
        w1_state=at(100), w1_GN=X[:, :2].copy(), w1_GNRE=X.copy(), w1_F=y[4*n:5*n].copy(),
        w1_signal=y[4*n:5*n].copy())
    for key, value in meta.items(): data['phase2_'+key] = value.copy(); data['w1_'+key] = value.copy()
    return data


def test_full_checkpoint_and_nonzero_counters_are_preserved_and_partitioned():
    cfg = config(); data = fixture(cfg); y, meta = model.checkpoint(data)
    assert_array_equal(y, data['phase2_internal_state'][-1])
    assert_allclose(model.prechallenge_window(data), data['w1_GN'], rtol=0, atol=2e-15)
    children, cm = model.divide(cfg, y, meta)
    n = len(meta['capacities']); nn = len(cm['capacities'])
    for key in ('recovery_GNR_origin', 'recovery_P_origin'):
        assert_allclose(cm[key].reshape(n, 2, 3).sum(1), meta[key], atol=1e-15)
    assert_array_equal(cm['recovery_parent_index'], np.repeat(np.arange(n), 2))
    assert_allclose(children[7*nn:10*nn].reshape(n, 2, 3).sum(1), y[7*n:10*n].reshape(n, 3))
    broken = copy.deepcopy(data); broken['phase2_internal_state'][-1, 0] += .01
    with pytest.raises(ValueError): model.checkpoint(broken)


def test_maintained_graph_does_not_silently_restore_after100():
    cfg = config(); y, meta = model.checkpoint(fixture(cfg))
    maintained = model.equations(cfg, meta, 'maintain_no_birth')
    restored = model.equations(cfg, meta, 'restore_no_birth')
    assert not np.array_equal(maintained.geometry['K'], restored.geometry['K'])
    assert_array_equal(maintained.geometry['order'], np.r_[np.arange(2), np.arange(4, 6), np.arange(2, 4), np.arange(6, 8)])
    assert model.birth_enabled('restore_birth')
    assert not model.birth_enabled('restore_no_birth')


def test_prefix_eligibility_is_any_loss_and_uses_native100_not_future():
    cfg = config(); native = fixture(cfg); challenge = copy.deepcopy(native)
    challenge['w1_GN'][2] = [.5*2.202, .5*1.856]
    challenge['w1_GN'][3] = [.82*2.202, .05*1.856]
    obs = runner.prefix_observations(cfg, np.array([0, 1, -1, -1]), challenge, native)
    assert obs['eligible'][1] and not obs['eligible_all_loss'][1]
    assert not obs['eligible'][0]
    broken = copy.deepcopy(native); broken['w1_GN'][3] = [.5*2.202, .5*1.856]
    assert not runner.prefix_observations(cfg, np.array([0, 1, -1, -1]), challenge, broken)['eligible'][1]


def test_effect_units_are_fixed_prefix_risk_and_empty_risk_is_not_estimable():
    flags = np.zeros((2, 2, 6, 24), bool); risk = np.zeros((2, 2, 24), bool)
    risk[:, :, :7] = True; flags[:, :, 0, :3] = True
    out = runner.paired_effects(flags, risk, ['BDF', 'Radau'], 24)
    primary = next(r for r in out['paired_effects'] if r['analysis'] == 'prefix_risk_primary')
    secondary = next(r for r in out['paired_effects'] if r['analysis'] == 'all24_secondary')
    assert primary['effect_units'] == 7 and primary['paired_mean'] == 3/7 and primary['resolved']
    assert secondary['effect_units'] == 24 and secondary['paired_mean'] == 3/24 and not secondary['resolved']
    empty = runner.paired_effects(flags, np.zeros_like(risk), ['BDF', 'Radau'], 24)['paired_effects'][0]
    assert not empty['estimable'] and empty['paired_mean'] is empty['paired_SE'] is None
    assert len(runner.plan(dict(config(), populations=24))) == 576


@pytest.mark.parametrize('context', ['restore_birth', 'maintain_no_birth'])
def test_manufactured_suffix_preserves_prefix_and_dissociates_birth(context):
    from benchmarks.stage_response import identity_feedback_recovery_audit as audit
    cfg = config(); data = fixture(cfg); before = copy.deepcopy(data)
    out, diagnostic = model.solve_case(cfg, data, context, 'Radau', probe=True)
    assert len(diagnostic['segments']) == 2
    assert_array_equal(out['checkpoint_state'], before['phase2_state'][-1])
    assert_array_equal(out['boundary2_state_before'], out['boundary2_state_after'])
    expected = 16 if model.birth_enabled(context) else 8
    assert len(out['phase4_capacities']) == expected
    assert out['phase3_state'].shape[1] == 16*8
    assert out['phase4_state'].shape[1] == 16*expected
    for phase in (3, 4):
        n = len(out[f'phase{phase}_capacities']); V = out[f'phase{phase}_capacities']
        for field in ('state', 'internal_state'):
            z = out[f'phase{phase}_{field}']; x = z[:, :4*n].reshape(len(z), n, 4)
            P, D = z[:, 7*n:10*n].reshape(len(z), n, 3), z[:, 10*n:13*n].reshape(len(z), n, 3)
            assert_allclose(V[None, :, None]*x[:, :, :3], out[f'phase{phase}_GNR_origin']+P-D, rtol=1e-9, atol=1e-12)
    for key in data: assert_array_equal(data[key], before[key])
    task = dict(source_clock=0, pi=0, context=context, solver='Radau', key=f'c0-00-{context}-Radau')
    initial = dict(stable_codes=np.array([[[0, 1, -1, -1]]]))
    book = audit.CheckBook()
    rebuilt = audit.audit_recovery_case(cfg, initial, data, data, task, out, book, cfg['limits'])
    assert book.receipt()['passed'], book.receipt()['failed_checks']
    assert len(rebuilt['windows']) == 3
    corrupted = copy.deepcopy(out); corrupted['phase3_internal_state'][1, 4*8] += .001
    book = audit.CheckBook()
    audit.audit_recovery_case(cfg, initial, data, data, task, corrupted, book, cfg['limits'])
    assert any('accepted/ligand_budget' in c['name'] for c in book.receipt()['failed_checks'])
