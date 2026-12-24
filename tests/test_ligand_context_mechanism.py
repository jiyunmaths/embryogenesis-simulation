import json
from pathlib import Path

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

from embryo import endogenous_identity as old
from embryo import ligand_context_mechanism as causal


def config():
    cfg = json.loads(Path('docs/endogenous_identity_protocol.json').read_text())
    cfg.update(cells=3, populations=1, duration=2., division_times=[.5, 1.25],
               rewire_start=.75, rewire_end=1., segments=[0., .5, .75, 1., 1.25, 2.],
               readout_times=[.4, 1., 1.5, 2.], readout_window=.1,
               sample_interval=.05, permutation=[2, 0, 1], counts=['undivided'],
               mechanism_modes=list(causal.MODES), signal_floor=.056)
    return cfg


def state():
    x = np.array([[.8, 1.2, 2., .2], [.9, 1.1, 2.1, .21], [.7, 1.3, 1.9, .19]])
    return x, np.array([.05, .065, .08]), np.array([.8, 1., 1.2])


@pytest.mark.parametrize('mode', causal.MODES)
def test_full_analytic_jacobian_and_unidirectional_dependency(mode):
    cfg = config(); x, F, V = state()
    y, meta = causal.initialize(x, F, V)
    eq = causal.Equations(cfg, meta, mode)
    y[eq.block:eq.block+12] *= .97
    J = eq.jacobian(0., y).toarray()
    eps = 2e-6
    finite = np.column_stack([(eq.rhs(0., y+eps*np.eye(eq.size)[j])-
                               eq.rhs(0., y-eps*np.eye(eq.size)[j]))/(2*eps)
                              for j in range(eq.size)])
    assert_allclose(J, finite, rtol=2e-6, atol=3e-9)
    assert_array_equal(J[:eq.block, eq.block:], 0)
    assert_array_equal(J[eq.block+12:eq.block+15, :eq.block], 0)


def test_reception_modes_preserve_physical_ligand_law_and_floor_kink():
    cfg = config(); x, F, V = state(); y, meta = causal.initialize(x, F, V)
    signals = []
    for mode in causal.MODES:
        eq = causal.Equations(cfg, meta, mode); dy = eq.rhs(0., y)
        signals.append(eq.signal(y))
        receiver = dy[eq.block:]
        assert_allclose(receiver[12:15], eq.receiver.rhs(0., y[eq.block:], eq.signal(y))[12:15])
        assert abs(np.sum(receiver[45:48])) < 1e-15
    assert_allclose(signals[0], F)
    assert_allclose(signals[1], np.full(3, V@F/V.sum()))
    assert_allclose(signals[2], np.maximum(F, .056))
    assert_allclose(signals[3], F)
    floor = causal.Equations(cfg, meta, 'local_floor_replay')
    y[12] = cfg['signal_floor']
    # At the nondifferentiable threshold choose the declared inactive branch.
    assert floor.jacobian(0., y)[floor.block+3, 12] == 0


@pytest.mark.parametrize('mode', ['local_replay', 'shared_replay'])
def test_native_replay_and_shared_positive_benchmark_are_exact_submanifolds(mode):
    cfg = config(); x, F, V = state()
    if mode == 'shared_replay': F[:] = .062
    y, meta = causal.initialize(x, F, V); eq = causal.Equations(cfg, meta, mode)
    dy = eq.rhs(0., y)
    assert_allclose(dy[:12], dy[eq.block:eq.block+12], atol=0, rtol=0)
    if mode == 'local_replay': assert_allclose(dy[:eq.block], dy[eq.block:], atol=0, rtol=0)
    else:
        # Shared chemical reception can match exactly while the receiver's
        # unperceived physical ligand becomes heterogeneous.
        assert np.ptp(dy[eq.block+12:eq.block+15]) > 1e-6
        assert np.ptp(dy[12:15]) < 1e-15


def test_short_manufactured_all_cell_save_contract_and_immutable_inputs():
    cfg = config(); x, F, V = state(); F[:] = .062
    initial = dict(x=x[None, None], F=F[None, None], capacities=V)
    copy = {k: v.copy() for k, v in initial.items()}
    out, diagnostics = causal.solve_case(cfg, initial, 0, 0, 'local_replay', 'undivided', 'Radau')
    assert len(diagnostics['segments']) == 5
    assert out['w3_GNRE'].shape == (3, 4)
    assert out['phase0_paired_physical_jacobian'].shape == (30, 30)
    for phase in range(5):
        for key in ('state', 'rhs', 'flow', 'signal', 'internal_state'):
            assert_allclose(out[f'phase{phase}_{key}'], out[f'donor_phase{phase}_{key}'],
                            rtol=1e-11, atol=1e-12)
    for i in range(4):
        assert str(out[f'boundary{i}_kind']) == 'identity'
        assert_array_equal(out[f'boundary{i}_state_before'], out[f'boundary{i}_state_after'])
    for key in initial: assert_array_equal(initial[key], copy[key])


def test_invalid_floor_count_mode_and_missing_sources_rejected():
    cfg = config(); causal.validate(cfg)
    for change in (dict(signal_floor=0.), dict(counts=['divided']), dict(mechanism_modes=['local_replay'])):
        with pytest.raises(ValueError): causal.validate(dict(cfg, **change))
    x, F, V = state()
    with pytest.raises(ValueError):
        causal.solve_case(cfg, dict(x=x[None, None], F=F[None, None], capacities=V), 0, 0,
                          'shared_replay', 'undivided', 'Radau')
