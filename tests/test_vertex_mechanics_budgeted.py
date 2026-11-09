"""Local controller fixtures; full relaxation qualification is a separate panel."""
import math
import hashlib
import importlib.util
from pathlib import Path
import shutil
import sys

import numpy as np
import pytest

from embryo.contact_dynamics import CapDoublet
from embryo import vertex_mechanics_budgeted as budgeted


def fixture():
    cap = CapDoublet()
    mesh = cap.closed_meshes(cap.equilibrium()['a'], polar_rings=3, azimuth_segments=8)
    return budgeted.VertexDoublet.from_cap_mesh(mesh)


def trial(h, loss, energy=10., dissipation=1., internal_rejections=0):
    attempts = [dict(dt=h*2**(internal_rejections-k), accepted=False, reason='predictor quality')
                for k in range(internal_rejections)]
    attempts.append(dict(dt=h, accepted=True, reason='accepted'))
    return np.array([[h, 0., 0.]]), dict(requested_dt=h*2**internal_rejections,
        accepted_dt=h, energy_before=energy, energy_after=energy-loss,
        dissipation_rate=dissipation, backtracks=internal_rejections, attempts=attempts)


def test_multiple_halvings_use_actual_inner_dt_and_preserve_all_attempts(monkeypatch):
    model = fixture()
    calls = []
    def inner(self, vertices, cap):
        calls.append(cap)
        if len(calls) == 1:
            return trial(.04, .02, internal_rejections=1)
        if len(calls) == 2:
            return trial(.02, .019)
        return trial(.01, .00999)
    monkeypatch.setattr(budgeted._fast.VertexDoublet, 'step', inner)
    point, record = model.step(model.initial_vertices, .08)
    assert calls == [.08, .02, .01]
    assert record['requested_dt'] == .08
    assert record['accepted_dt'] == .01
    assert record['budget_halvings'] == 2
    assert record['backtracks'] == 3
    assert len(record['attempts']) == 4
    assert [a['accepted'] for a in record['attempts']] == [False, False, False, True]
    assert [a['reason'] for a in record['attempts']] == ['predictor quality', 'energy_accounting', 'energy_accounting', 'accepted']
    assert all(a['original_requested_dt'] == .08 for a in record['attempts'])
    assert np.array_equal(point, [[.01, 0., 0.]])


def test_roundoff_allowance_accepts_flat_energy_near_machine_resolution(monkeypatch):
    model = fixture()
    def inner(self, vertices, cap):
        return trial(cap, 0., energy=30., dissipation=1e-13)
    monkeypatch.setattr(budgeted._fast.VertexDoublet, 'step', inner)
    _, record = model.step(model.initial_vertices, .001)
    assert record['budget_halvings'] == 0
    assert record['energy_accounting_defect'] == pytest.approx(1e-16)
    assert record['energy_accounting_roundoff'] == pytest.approx(128*np.finfo(float).eps*30)
    assert record['energy_accounting_defect'] <= record['energy_accounting_tolerance']


def test_physical_step_failure_is_not_retried_and_preserves_prior_rejections(monkeypatch):
    model = fixture()
    calls = []
    def inner(self, vertices, cap):
        calls.append(cap)
        if len(calls) == 1:
            return trial(cap, .5*cap)
        raise budgeted._reference._VertexStepError('physical exhaustion',
            [dict(dt=cap, accepted=False, reason='predictor quality'),
             dict(dt=cap/2, accepted=False, reason='volume Newton')])
    monkeypatch.setattr(budgeted._fast.VertexDoublet, 'step', inner)
    with pytest.raises(budgeted._reference._VertexStepError, match='physical exhaustion') as exc:
        model.step(model.initial_vertices, .08)
    assert calls == [.08, .04]
    assert len(exc.value.attempts) == 3
    assert not any(a['accepted'] for a in exc.value.attempts)
    assert exc.value.attempts[0]['reason'] == 'energy_accounting'


def test_budget_exhaustion_is_bounded_and_has_no_false_accepted_trials(monkeypatch):
    model = fixture()
    calls = []
    def inner(self, vertices, cap):
        calls.append(cap)
        return trial(cap, .5*cap)
    monkeypatch.setattr(budgeted._fast.VertexDoublet, 'step', inner)
    with pytest.raises(budgeted._reference._VertexStepError, match='energy-accounting') as exc:
        model.step(model.initial_vertices, .08)
    assert len(calls) == 13
    assert calls[-1] == .08/4096
    assert len(exc.value.attempts) == 13
    assert all(not a['accepted'] and a['reason'] == 'energy_accounting' for a in exc.value.attempts)


def test_physics_kernels_and_force_unchanged_before_local_control():
    model = fixture()
    original = budgeted._fast.VertexDoublet(model.initial_vertices, model.cell_faces,
        model.interface_faces, target_volumes=model.target_volumes)
    vertices, _ = model.perturb_vertices()
    assert np.array_equal(model.energy_gradient(vertices)[1], original.energy_gradient(vertices)[1])
    assert model.energy_gradient(vertices)[0] == original.energy_gradient(vertices)[0]
    assert np.array_equal(model.volumes_and_gradients(vertices)[0], original.volumes_and_gradients(vertices)[0])
    assert np.array_equal(model.metric_weights(vertices), original.metric_weights(vertices))
    assert np.array_equal(model.velocity(vertices)[0], original.velocity(vertices)[0])
    point, record = model.step(vertices, .001)
    inherited, old_record = original.step(vertices, record['accepted_dt'])
    assert np.array_equal(point, inherited)
    assert record['energy_accounting_defect'] <= record['energy_accounting_tolerance']
    assert record['maximum_volume_relative_error'] <= model.volume_tolerance
    assert record['radius_or_shape_clipping_count'] == 0
    assert record['backtracks'] == sum(not a['accepted'] for a in record['attempts'])


def test_inherited_integrator_keeps_compatible_partial_failure(monkeypatch):
    model = fixture()
    def inner(self, vertices, cap):
        raise budgeted._reference._VertexStepError('manufactured physical failure',
            [dict(dt=cap, accepted=False, reason='physical')])
    monkeypatch.setattr(budgeted._fast.VertexDoublet, 'step', inner)
    with pytest.raises(budgeted.VertexIntegrationError) as exc:
        model.integrate(.002, .001, sample_interval=.002, store_internal=True)
    assert 'manufactured physical failure' in str(exc.value)
    assert not bool(exc.value.partial_result['attempt_diagnostics']['accepted'][0])


def test_reference_only_edit_invalidates_archived_wrapper_and_physical_default(tmp_path, monkeypatch):
    """An outer-cache hit must not hide a changed transitive physical class."""
    monkeypatch.setattr(sys, 'dont_write_bytecode', True)
    source = Path(budgeted.__file__).parent
    for name in ('vertex_doublet.py', 'vertex_mechanics_fast.py', 'vertex_mechanics_budgeted.py'):
        shutil.copy2(source/name, tmp_path/name)
    fast_path = tmp_path/'vertex_mechanics_fast.py'
    reference_path = tmp_path/'vertex_doublet.py'
    fast_hash = hashlib.sha256(fast_path.read_bytes()).hexdigest()

    def load(name):
        spec = importlib.util.spec_from_file_location(name, tmp_path/'vertex_mechanics_budgeted.py')
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module

    original = load('_archived_budgeted_before_reference_edit')
    cap = CapDoublet()
    mesh = cap.closed_meshes(cap.equilibrium()['a'], polar_rings=3, azimuth_segments=8)
    first = original.VertexDoublet.from_cap_mesh(mesh)
    assert first.gamma_contact == 1.2
    old = reference_path.read_text()
    assert old.count('gamma_contact=1.2, mobility=0.05') == 1
    reference_path.write_text(old.replace('gamma_contact=1.2, mobility=0.05',
                                          'gamma_contact=1.7, mobility=0.05'))
    refreshed = load('_archived_budgeted_after_reference_edit')
    second = refreshed.VertexDoublet.from_cap_mesh(mesh)

    assert hashlib.sha256(fast_path.read_bytes()).hexdigest() == fast_hash
    assert refreshed._FAST_SHA256 == original._FAST_SHA256 == fast_hash
    assert refreshed._REFERENCE_SHA256 != original._REFERENCE_SHA256
    assert refreshed._REFERENCE_SHA256 == hashlib.sha256(reference_path.read_bytes()).hexdigest()
    assert refreshed._fast._REFERENCE_SHA256 == refreshed._REFERENCE_SHA256
    assert refreshed._NAME != original._NAME
    assert refreshed._fast is not original._fast
    assert refreshed._reference is not original._reference
    assert second.gamma_contact == 1.7
    assert first.gamma_contact == 1.2
    np.testing.assert_array_equal(first.initial_vertices, second.initial_vertices)
    triangles = first.initial_vertices[first.interface_faces]
    contact_area = np.linalg.norm(np.cross(triangles[:, 1]-triangles[:, 0],
                                           triangles[:, 2]-triangles[:, 0]), axis=1).sum()/2
    energy_change = (second.energy_gradient(second.initial_vertices)[0]
                     -first.energy_gradient(first.initial_vertices)[0])
    assert energy_change == pytest.approx(.5*contact_area, abs=1e-12)
