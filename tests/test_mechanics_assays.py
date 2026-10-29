import json
from types import SimpleNamespace

import numpy as np
import pytest
import torch

from embryo.model import Config
from embryo.mature_mechanics_gpu import material_coefficients, validate_host, MatureMechanicsGpu
from embryo.mechanics_assays import configure, spatial_metrics, stable_contact_changes, metric_pair


def test_general_adhesion_uses_activity_and_excludes_self():
    a = torch.tensor([.02, .15, 1.4, 2.], dtype=torch.float64)
    c = Config(fate_tension=.6, fate_adhesion=.9)
    gamma, adhesion = material_coefficients(a, c)
    r = np.tanh(a.numpy()-1)
    expected = 4*(1+.9*np.outer(r, r)); np.fill_diagonal(expected, 0)
    np.testing.assert_allclose(adhesion.numpy(), expected, atol=1e-15)
    np.testing.assert_allclose(gamma.numpy(), 1+.6*r, atol=1e-15)
    assert adhesion[0, 1] > adhesion[0, 3]
    # Matrix action matches an explicit cell-by-cell sum for nonconstant adhesion.
    shell = torch.arange(4*7, dtype=torch.float64).reshape(4, 7)/100
    actual = adhesion@shell
    expected_action = np.array([sum(expected[i, j]*shell[j].numpy() for j in range(4)) for i in range(4)])
    np.testing.assert_allclose(actual.numpy(), expected_action, rtol=2e-15)


def test_feedback_off_restores_constant_materials():
    c = Config(feedback=False, fate_tension=.9, fate_adhesion=.9)
    gamma, a = material_coefficients(torch.tensor([.01, 4.], dtype=torch.float64), c)
    np.testing.assert_array_equal(gamma.numpy(), [1., 1.])
    np.testing.assert_array_equal(a.numpy(), [[0., 4.], [4., 0.]])


def test_mature_adapter_retains_no_division_and_no_fate_restrictions():
    h = SimpleNamespace(ids=np.arange(16), config=Config(differentiation=False), divisions={}, fate=np.zeros(16))
    validate_host(h)
    h.config.fate_adhesion = .9
    validate_host(h)
    h.divisions[1] = {}
    with pytest.raises(ValueError):
        validate_host(h)
    h.divisions.clear(); h.fate[0] = 1
    with pytest.raises(ValueError):
        validate_host(h)
    with pytest.raises(ValueError):
        MatureMechanicsGpu.divide(None)


def test_configuration_switch_preserves_chemical_state_and_arrays():
    sim = SimpleNamespace(config=Config(grid=120, extent=2.24, differentiation=False),
        time=258., step_number=137600, activator=np.array([.1, 1.4]),
        chemical_correction=np.array([[1e-18, 1e-17], [1e-16, 1e-19]]), attribute_mode='no_feedback')
    initial = {k: getattr(sim, k).copy() for k in ('activator', 'chemical_correction')}
    configure(sim, dict(dt=.0009375, contrasts=[0, .9, .35]), dict(origin=258., duration=60., interval=.3))
    assert sim.attribute_mode == 'direct' and sim.config.feedback
    assert sim.step_number == 275200 and sim.config.steps == 339200
    for key, value in initial.items():
        np.testing.assert_array_equal(getattr(sim, key), value)


def test_topology_and_weighted_clustering_are_different_measurements():
    g = np.ones((4, 4))-np.eye(4)
    scores = np.array([-1., -1., 1., 1.])
    centers = np.array([[-1., 0, 0], [-.5, 0, 0], [.5, 0, 0], [1., 0, 0]])
    before = spatial_metrics(g, centers, scores)
    g[0, 1] = g[1, 0] = g[2, 3] = g[3, 2] = 5.
    after = spatial_metrics(g, centers, scores)
    assert after['moran'] > before['moran']
    assert after['topology_moran'] == before['topology_moran']
    assert after['position_moment'] == before['position_moment']
    assert spatial_metrics(g, centers, np.ones(4))['moran'] is None


def test_durable_contact_changes_reject_one_sample_flicker():
    initial = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], bool)
    changed = np.array([[0, 0, 1], [0, 0, 1], [1, 1, 0]], bool)
    history = [{'support': a.tolist()} for a in [initial, changed, initial, initial]]
    assert stable_contact_changes(history, .6, .3)['gain_count'] == 0
    history.extend([{'support': changed.tolist()}]*3)
    changes = stable_contact_changes(history, .6, .3)
    assert changes['gained_edges'] == [(0, 2)] and changes['lost_edges'] == [(0, 1)]
    # The first real contact change must remain writable in a study report.
    restored = json.loads(json.dumps(changes, allow_nan=False))
    assert restored['gained_edges'] == [[0, 2]]
    assert restored['lost_edges'] == [[0, 1]]


def test_pair_comparison_treats_axes_as_unoriented():
    h = dict(axis_ratio=1.4, support=[[False, True], [True, False]], principal_axis=[1., 0., 0.],
             retained_scores=dict(moran=-1., position_moment=.1), current_scores=dict(moran=-.9, position_moment=.2))
    other = dict(h, principal_axis=[-1., 0., 0.])
    assert all(v == 0 for v in metric_pair([h], [other]).values())
