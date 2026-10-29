import json
from types import SimpleNamespace

import numpy as np
import pytest
import torch

from embryo.contact_exchange_gpu import (
    BACKEND, ContactTransportGpu, ContactTransportReference,
    membrane_matrices, validate_spec,
)
from embryo.development_gpu import DevelopmentGpu
from embryo.optimized_mature_gpu import OptimizedWithdrawalGpu
from embryo.checkpoint_io import SinglePassOptimizedGpu
from embryo.contact_exchange import recover_geometry, contact_law
from embryo.compensated_chemistry import NumpyStepper, TorchStepper
from embryo.moving_assays import check_pair


def graph():
    g = np.array([[0., 2., 0.], [2., 0., 4.], [0., 4., 0.]])
    v = np.array([.5, 2., 3.])
    centers = np.array([[0., 0., 0.], [1., 0., 0.], [1., 3., 0.]])
    return [torch.tensor(x, dtype=torch.float64) for x in (g, v, centers)]


def test_membrane_conserves_amount_with_unequal_volumes_and_keeps_support():
    g, v, centers = graph()
    d, new = membrane_matrices(g, v, centers, .629)
    np.testing.assert_allclose(v.numpy() @ d.numpy(), 0, atol=1e-14)
    np.testing.assert_allclose(d.sum(1), 0, atol=1e-14)
    assert torch.equal(new, new.T) and torch.equal(new > 0, g > 0)
    u = torch.tensor([.2, 4., .5], dtype=torch.float64)
    assert abs(float(v @ (d @ u))) < 1e-13
    # Weighted diffusion must dissipate concentration variance.
    assert float((v*u) @ (d@u)) <= 0


def test_matches_frozen_law_and_physical_scaling():
    g, v, centers = graph()
    old = (g-torch.diag(g.sum(1)))/v[:, None]
    geom = recover_geometry(old.numpy(), v.numpy(), centers.numpy())
    actual, _ = membrane_matrices(g, v, centers, .629)
    expected = contact_law(geom, 'membrane', .629).delta.toarray()
    np.testing.assert_allclose(actual, expected, rtol=1e-14, atol=1e-14)
    larger, _ = membrane_matrices(g*3, v*27, centers*3, .629)
    np.testing.assert_allclose(larger, actual/3, rtol=1e-14)


def test_independent_chemical_update_after_operator_change():
    g, v, centers = graph(); d, _ = membrane_matrices(g, v, centers, .629)
    u = np.array([[.02, 1., 8.], [.5, 2., 3.]])
    e = np.full_like(u, 1e-17)
    cpu = NumpyStepper(d.numpy(), .0009375, 2., .02, .55)
    pt = TorchStepper(d, .0009375, 2., .02, .55)
    a, b = cpu(u, e)
    x, y = pt(torch.tensor(u), torch.tensor(e))
    np.testing.assert_allclose(x.numpy(), a, atol=1e-14, rtol=1e-14)
    np.testing.assert_allclose((x-y).numpy(), a-b, atol=1e-14, rtol=1e-14)


def test_cpu_membrane_area_is_independent_of_center_separation():
    sim = object.__new__(ContactTransportReference)
    sim.config = SimpleNamespace(graph_contact_cutoff=.2, interface_width=.1)
    sim.transport_spec = dict(law='membrane', reference_length=.629)
    sim.volumes = lambda: np.array([1., 2., 3.])
    # Center access is deliberately unavailable: membrane resistance uses area.
    contact = np.array([[0., 1., .01], [1., 0., .4], [.01, .4, 0.]])
    result = sim.signaling_graph(contact)
    assert result.weights[0, 2] == 0
    np.testing.assert_allclose(sim.volumes() @ result.delta, 0, atol=1e-13)


def test_existing_mechanical_step_is_inherited():
    assert ContactTransportGpu.step is OptimizedWithdrawalGpu.step


@pytest.mark.parametrize('spec', [None, {}, {'law':'bad','reference_length':1.},
    {'law':'membrane','reference_length':0.}, {'law':'membrane','reference_length':float('nan')},
    {'law':'membrane','reference_length':True}])
def test_invalid_calibration_fails(spec):
    with pytest.raises(ValueError):
        validate_spec(spec)


def test_old_readers_reject_new_checkpoints(tmp_path):
    path = tmp_path/'new.npz'
    np.savez(path, numerical_backend=BACKEND)
    with pytest.raises(ValueError, match='explicitly named'):
        DevelopmentGpu.restore(path)
    with pytest.raises(ValueError, match='from_baseline'):
        SinglePassOptimizedGpu.restore(path)


def test_new_reader_requires_explicit_conversion(tmp_path):
    path = tmp_path/'old.npz'; np.savez(path, dummy=1)
    with pytest.raises(ValueError, match='explicit from_development'):
        ContactTransportGpu.restore(path)


def test_restore_rejects_law_or_provenance_drift(tmp_path, monkeypatch):
    import embryo.contact_exchange_gpu as module
    monkeypatch.setattr(module, 'provenance', lambda: {'binary':'current'})
    monkeypatch.setattr(module, 'adapter_provenance', lambda: {'adapter':'current'})
    path = tmp_path/'changed.npz'
    np.savez(path, numerical_backend=BACKEND,
        transport_spec=json.dumps({'law':'membrane','reference_length':.629}),
        backend_provenance=json.dumps({'binary':'current'}),
        transport_adapter_provenance=json.dumps({'adapter':'old'}))
    with pytest.raises(ValueError, match='adapter provenance'):
        ContactTransportGpu.restore(path)


def test_pair_gate_rejects_missing_observations(tmp_path):
    jobs = [{'key':'fine'}, {'key':'refined'}]
    for job in jobs:
        folder = tmp_path/job['key']; folder.mkdir()
        (folder/'history.json').write_text('[]')
    with pytest.raises(ValueError, match='Incomplete trajectory'):
        check_pair(tmp_path, jobs, {'config':{'duration':240., 'sample_interval':.75}})
