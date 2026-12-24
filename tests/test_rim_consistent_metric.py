"""Invariants specific to consistent surface and line friction."""
import numpy as np
from benchmarks.rim_force_metric_diagnostic import prolongation
from benchmarks.rim_uniform_refinement import uniform_refine
from embryo.rim_consistent_metric import ConsistentMetricDoublet
from benchmarks.rim_moving_balanced_cap import fixture


def make_model():
    x, cells, interface = fixture(12, 4)
    return ConsistentMetricDoublet(x, cells, interface, friction_length=.2,
                                   minimum_triangle_quality=.15)


def test_exact_subdivision_preserves_consistent_metric_and_force():
    model = make_model()
    x = model.initial_vertices
    y, cells, interface, edges = uniform_refine(x, model.cell_faces, model.interface_faces)
    fine = ConsistentMetricDoublet(y, cells, interface, friction_length=.2,
        target_volumes=model.target_volumes)
    p = prolongation(len(x), len(y), edges)
    for coarse_part, fine_part in zip(model.metric_parts(x), fine.metric_parts(y)):
        np.testing.assert_allclose((p.T @ fine_part @ p).toarray(), coarse_part.toarray(), atol=2e-14)
    _, grad = model.energy_gradient(x); _, grad_fine = fine.energy_gradient(y)
    np.testing.assert_allclose(p.T @ grad_fine, grad, atol=2e-13)


def test_constrained_flow_and_retraction():
    model = make_model()
    x = model.initial_vertices.copy(); velocity, info = model.velocity(x)
    matrix = model.metric_matrix(x); _, grad = model.energy_gradient(x)
    _, vg = model.volumes_and_gradients(x)
    assert np.linalg.eigvalsh(matrix.toarray()).min() > 0
    np.testing.assert_allclose(np.einsum('kij,ij->k', vg, velocity), 0, atol=2e-13)
    np.testing.assert_allclose(np.sum(grad*velocity), -info['dissipation_rate'], atol=2e-13)
    perturbed = x * 1.00001
    corrected, record = model.retract_volumes(perturbed)
    assert record['maximum_volume_relative_error'] <= model.volume_tolerance
    np.testing.assert_allclose(model.volumes_and_gradients(corrected)[0], model.target_volumes, rtol=model.volume_tolerance)
