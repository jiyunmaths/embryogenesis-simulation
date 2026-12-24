"""Numerical/representation fixtures, not an experimental calibration panel."""
import gc
import tracemalloc

import numpy as np
import pytest

from embryo.power_partition import (PowerPartition, PowerPartitionMechanics, amount_generator,
                                     exchange_amounts, four_cell_medium_fixture)


def test_repeated_geometry_does_not_retain_per_evaluation_arrays():
    model = four_cell_medium_fixture()
    model.partition.geometry(model.initial_sites)
    gc.collect()
    tracemalloc.start()
    try:
        before = tracemalloc.get_traced_memory()[0]
        for _ in range(80):
            model.partition.geometry(model.initial_sites)
        gc.collect()
        retained = tracemalloc.get_traced_memory()[0]-before
    finally:
        tracemalloc.stop()
    # The NumPy 2.4.0 flatiter leak retained about 11.6 MB in this fixture.
    assert retained < 256_000


def clipped_square_area(normal, offset, lower=-1., upper=1.):
    """Independent 2D Sutherland-Hodgman clipping for an x/y plane control."""
    polygon = [np.array([lower, lower]), np.array([upper, lower]),
               np.array([upper, upper]), np.array([lower, upper])]
    result = []
    for left, right in zip(polygon, polygon[1:]+polygon[:1]):
        dl, dr = offset-normal@left, offset-normal@right
        if dl >= 0:
            result.append(left)
        if (dl >= 0) != (dr >= 0):
            result.append(left+(right-left)*dl/(dl-dr))
    points = np.asarray(result)
    return .5*abs(points[:, 0]@np.roll(points[:, 1], -1)-points[:, 1]@np.roll(points[:, 0], -1))


def test_two_cells_exact_volume_area_and_independent_closed_triangles():
    p = PowerPartition(2)
    g = p.geometry([[-.5, 0, 0], [.5, 0, 0]])
    assert np.allclose(g['volumes'], [4., 4.], atol=1e-14)
    assert g['areas'][0, 1] == pytest.approx(4., abs=1e-14)
    assert np.allclose(g['wall_areas'], [12., 12.], atol=1e-14)
    for cell in g['cells']:
        vertices, faces = cell['vertices'], cell['triangles']
        a, b, c = vertices[faces[:, 0]], vertices[faces[:, 1]], vertices[faces[:, 2]]
        assert np.einsum('ij,ij->i', a, np.cross(b, c)).sum()/6 == pytest.approx(4., abs=1e-14)
        edges = np.vstack((faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]))
        keys, inverse, counts = np.unique(np.sort(edges, axis=1), axis=0, return_inverse=True, return_counts=True)
        assert np.all(counts == 2)
        assert np.max(abs(np.bincount(inverse, weights=np.where(edges[:, 0] < edges[:, 1], 1, -1)))) == 0


def test_shifted_interface_volume_and_weight_jacobian():
    p = PowerPartition(2)
    sites = np.array([[-.5, 0, 0], [.5, 0, 0]])
    weights = np.array([.2, 0.])
    g = p.geometry(sites, weights)
    assert np.allclose(g['volumes'], [4.4, 3.6], atol=1e-14)
    jac = p.volume_weight_jacobian(sites, g)
    assert np.allclose(jac, [[2., -2.], [-2., 2.]], atol=1e-14)
    eps = 2e-6
    for j in range(2):
        d = np.eye(2)[j]*eps
        finite = (p.geometry(sites, weights+d)['volumes']-p.geometry(sites, weights-d)['volumes'])/(2*eps)
        assert np.allclose(finite, jac[:, j], atol=5e-9)


def test_independent_clipping_volume_with_oblique_dividing_plane():
    p = PowerPartition(2)
    sites = np.array([[-.6, -.2, 0], [.5, .4, 0]])
    g = p.geometry(sites)
    normal = 2*(sites[1, :2]-sites[0, :2])
    offset = sum(sites[1]**2)-sum(sites[0]**2)
    area_xy = clipped_square_area(normal, offset)
    assert g['volumes'][0] == pytest.approx(2*area_xy, abs=1e-13)
    assert g['volumes'][1] == pytest.approx(8-2*area_xy, abs=1e-13)


def test_partition_reciprocity_polygon_area_closure_and_volume():
    model = four_cell_medium_fixture()
    g = model.partition.geometry(model.initial_sites)
    assert g['maximum_reciprocal_area_error'] < 1e-12
    assert g['partition_volume_relative_error'] < 1e-13
    for cell in g['cells']:
        vector_area = np.zeros(3)
        volume = 0.
        for face in cell['polygons']:
            poly = face['vertices']
            independent_area_vector = .5*np.cross(poly, np.roll(poly, -1, axis=0)).sum(axis=0)
            assert np.linalg.norm(independent_area_vector) == pytest.approx(face['area'], abs=1e-13)
            assert independent_area_vector@face['normal'] > 0
            vector_area += face['area']*face['normal']
            volume += face['area']*face['offset']/3
        assert np.linalg.norm(vector_area) < 1e-12
        # Divergence theorem is independent of Qhull's tetrahedral volume.
        owner = cell['polygons'][0]['owner']
        assert volume == pytest.approx(g['volumes'][owner], abs=1e-12)


def test_translated_scaled_geometry_and_weight_gauge():
    model = four_cell_medium_fixture()
    p = model.partition
    g = p.geometry(model.initial_sites, [.1, -.2, .3, -.1, .2])
    moved = PowerPartition(5, lower=p.lower+np.array([2., -3., .4]), upper=p.upper+np.array([2., -3., .4]))
    h = moved.geometry(model.initial_sites+np.array([2., -3., .4]), g['weights']+4.)
    assert np.allclose(h['areas'], g['areas'], atol=5e-13)
    assert np.allclose(h['volumes'], g['volumes'], atol=5e-13)
    scaled = PowerPartition(5, lower=p.lower*3, upper=p.upper*3)
    z = scaled.geometry(model.initial_sites*3, g['weights']*9)
    assert np.allclose(z['areas']/9, g['areas'], atol=2e-13)
    assert np.allclose(z['volumes']/27, g['volumes'], atol=2e-13)


def test_volume_constraint_and_exact_geometric_jacobian():
    model = four_cell_medium_fixture()
    sites = model.initial_sites.copy()
    sites[4] += [-.08, .03, -.04]
    g, report = model.partition.constrain_volumes(sites, model.target_volumes)
    assert report['maximum_volume_relative_error'] <= model.volume_tolerance
    assert g['weights'][-1] == 0
    jac = model.partition.volume_weight_jacobian(sites, g)
    assert np.linalg.norm(jac.sum(axis=0)) < 1e-14
    eps = 1e-6
    for j in range(5):
        dw = np.eye(5)[j]*eps
        finite = (model.partition.geometry(sites, g['weights']+dw)['volumes']
                  -model.partition.geometry(sites, g['weights']-dw)['volumes'])/(2*eps)
        assert np.allclose(finite, jac[:, j], atol=3e-8, rtol=3e-8)


def test_seed_force_matches_independent_directional_energy_derivative():
    model = four_cell_medium_fixture()
    energy, g, report = model.evaluate(model.initial_sites)
    gradient = model.gradient(model.initial_sites, g['weights'])
    direction = np.random.default_rng(9).normal(size=model.initial_sites.shape)
    direction /= np.linalg.norm(direction)
    eps = 1e-5
    ep = model.evaluate(model.initial_sites+eps*direction, g['weights'])[0]
    em = model.evaluate(model.initial_sites-eps*direction, g['weights'])[0]
    assert float(np.sum(gradient*direction)) == pytest.approx((ep-em)/(2*eps), rel=2e-6, abs=2e-6)


def test_force_driven_step_decreases_energy_and_preserves_volume():
    model = four_cell_medium_fixture()
    candidate, g, r = model.step(model.initial_sites, .003125)
    assert np.linalg.norm(candidate-model.initial_sites) > .01
    assert r['energy_after'] < r['energy_before']
    assert r['maximum_volume_relative_error'] <= model.volume_tolerance
    assert r['energy_decrease'] >= model.armijo*r['accepted_dt']*r['dissipation_rate']
    assert np.sum(r['gradient']*r['velocity']) == pytest.approx(-r['dissipation_rate'], abs=1e-12)
    assert g['partition_volume_relative_error'] < 1e-12


def test_amount_generator_pair_flux_conservation_and_constant_concentration():
    volumes = np.array([2., 3., 4.])
    g = np.array([[0., 1., 0.], [1., 0., .7], [0., .7, 0.]])
    q = amount_generator(volumes, g)
    assert np.max(abs(q.sum(axis=0))) < 1e-15
    assert np.max(abs(q@volumes)) < 1e-15
    amounts = np.array([1., .1, 3.])
    out = exchange_amounts(amounts, volumes, g, .3)
    assert sum(out) == pytest.approx(sum(amounts), abs=1e-14)
    assert np.min(out) >= 0
    assert np.allclose(exchange_amounts(volumes, volumes, g, .3), volumes, atol=1e-14)
    assert np.array_equal(exchange_amounts(amounts, volumes, g*0, .3), amounts)


def test_gap_is_not_closed_by_proximity_or_tracer_transport():
    # Three exact slabs: cell0 | resolved medium2 | cell1.
    p = PowerPartition(3)
    sites = np.array([[-.6, 0, 0], [.6, 0, 0], [0., 0, 0]])
    g = p.geometry(sites)
    assert g['areas'][0, 1] == 0.
    assert g['areas'][0, 2] == pytest.approx(4.)
    assert g['areas'][1, 2] == pytest.approx(4.)
    assert np.min(g['cells'][1]['vertices'][:, 0])-np.max(g['cells'][0]['vertices'][:, 0]) == pytest.approx(.6)
    amounts = np.array([1., 0.])
    assert np.array_equal(exchange_amounts(amounts, g['volumes'][:2], .2*g['areas'][:2, :2], 1.), amounts)
    full = exchange_amounts([1., 0., 0.], g['volumes'], .2*g['areas'], 1.)
    assert full[1] > 0  # Only the separately declared medium transit opens a route.
    assert sum(full) == pytest.approx(1., abs=1e-15)


@pytest.mark.parametrize('sites', [[[0.,0,0],[0.,0,0]], [[0.,0,0],[np.nan,0,0]]])
def test_bad_sites_rejected(sites):
    with pytest.raises(ValueError):
        PowerPartition(2).geometry(sites)


@pytest.mark.parametrize('kwargs', [{'n_cells':1}, {'n_cells':True}, {'n_cells':2,'lower':[0,0,0],'upper':[0,1,1]}, {'n_cells':2,'geometric_tolerance':0}])
def test_invalid_partition_inputs(kwargs):
    with pytest.raises(ValueError):
        PowerPartition(**kwargs)


@pytest.mark.parametrize('volumes,g', [([0.,1.],[[0.,1.],[1.,0.]]),([1.,1.],[[0.,1.],[.1,0.]]),([1.,1.],[[1.,0.],[0.,0.]]),([1.,1.],[[0.,-1.],[-1.,0.]])])
def test_invalid_exchange_inputs(volumes,g):
    with pytest.raises(ValueError):
        amount_generator(volumes,g)


def test_invalid_targets_and_negative_amounts_rejected():
    p = PowerPartition(2)
    sites = [[-.5,0,0],[.5,0,0]]
    with pytest.raises(ValueError):
        p.constrain_volumes(sites,[2.,2.])
    with pytest.raises(ValueError):
        exchange_amounts([-1.,2.],[1.,1.],[[0.,1.],[1.,0.]],1.)


def test_integrated_pair_flux_separates_direct_from_indirect_paths():
    from embryo.power_partition import exchange_amounts_with_flux
    volumes = np.array([1., 2., 3.])
    conductance = np.array([[0., .3, 0.], [.3, 0., .4], [0., .4, 0.]])
    before = np.array([1., 0., 0.])
    after, transfers = exchange_amounts_with_flux(before, volumes, conductance, .7)
    assert after[2] > 0  # An indirect path exists.
    assert transfers[0, 2] == 0.  # Direct contact/flux still absent.
    assert np.array_equal(transfers, -transfers.T)
    assert np.allclose(after, before-transfers.sum(axis=1), atol=2e-15)
    assert np.allclose(after, exchange_amounts(before, volumes, conductance, .7), atol=1e-15)


def test_thin_runner_saves_every_accepted_mechanical_state_and_pair_flux(tmp_path, monkeypatch):
    from benchmarks.power_partition import run_case
    config = dict(kind='unit_fixture', duration=.002, timestep_caps=[.001],
        observation_times=[0., .002], force_check_times=[0.], force_check_epsilon=1e-5,
        model=dict(sites=[[-.5, 0., 0.], [.5, 0., 0.]], lower=[-1.]*3, upper=[1.]*3,
            geometric_tolerance=2e-11, surface_tensions=[[0., 1.], [1., 0.]],
            wall_tensions=[.2, .2], anchors=[[-.4, 0., 0.], [.5, 0., 0.]],
            tether_stiffness=[1., 1.], force_epsilon=2e-5, mobility=1.,
            volume_tolerance=2e-10, armijo=1e-4),
        tracer=dict(initial_cell_concentrations=[1.], initial_medium_concentration=0.,
                    cell_cell_permeability=.2, cell_medium_permeability=.2))
    output = tmp_path/'panel'
    summary = run_case(config, .001, output)
    assert summary['accepted_steps'] == 2
    assert summary['status'] == 'completed_unassessed'
    assert summary['free_surface_multicell_qualification'] is False
    data = np.load(output/'path.npz')
    assert len(data['time']) == 2
    assert len(data['accepted_time_after']) == 2
    assert np.array_equal(data['accepted_time_after'], [.001, .002])
    assert np.allclose(data['accepted_volumes_after'], [4., 4.], atol=1e-10)
    assert data['accepted_pair_transfers_direct'].shape == (2, 1, 1)
    assert np.array_equal(data['amounts_direct'], [[4.], [4.]])
    assert data['amounts_medium'][-1, 1] > 0

    original_step = PowerPartitionMechanics.step
    calls = [0]
    def interrupted(self, *args, **kwargs):
        calls[0] += 1
        if calls[0] == 2:
            raise RuntimeError('manufactured interruption')
        return original_step(self, *args, **kwargs)
    monkeypatch.setattr(PowerPartitionMechanics, 'step', interrupted)
    partial = tmp_path/'interrupted'
    with pytest.raises(RuntimeError, match='manufactured interruption'):
        run_case(config, .001, partial)
    retained = np.load(partial/'path.npz')
    assert len(retained['accepted_time_after']) == 1
    assert retained['accepted_time_after'][0] == .001
    assert not (partial/'summary.json').exists()


def test_tiny_positive_power_face_is_unresolved_not_silently_absent():
    from embryo.power_partition import UnresolvedContactError
    p = PowerPartition(4)
    epsilon = 1e-11
    sites = np.array([[-.5,-.5,0.],[.5,-.5,0.],[.5,.5+epsilon,0.],[-.5,.5,0.]])
    exact_area = np.sqrt(2)*(sites[2,1]-.5)
    assert exact_area > 0
    diagnostic = p.geometry(sites, allow_unresolved=True)
    assert diagnostic['areas'][1,3] == 0  # The old numerical reconstruction is preserved.
    assert not diagnostic['contact_resolution']['resolved']
    assert any(r['owners'] == [1,3] and r['exact_face_dimension'] == 2
               for r in diagnostic['contact_resolution']['unresolved_pairs'])
    assert diagnostic['contact_resolution']['physical_contact_cutoff_applied'] is False
    with pytest.raises(UnresolvedContactError):
        p.geometry(sites)
    with pytest.raises(UnresolvedContactError):
        p.volume_weight_jacobian(sites, diagnostic)
    with pytest.raises(UnresolvedContactError):
        p.constrain_volumes(sites, diagnostic['volumes'])


def test_exact_zero_power_faces_and_resolved_positive_faces_remain_accepted():
    p = PowerPartition(4)
    exact = np.array([[-.5,-.5,0.],[.5,-.5,0.],[.5,.5,0.],[-.5,.5,0.]])
    zero = p.geometry(exact)
    assert zero['areas'][0,2] == zero['areas'][1,3] == 0.
    assert zero['contact_resolution']['resolved']
    assert {r['exact_face_dimension'] for r in zero['contact_resolution']['near_degenerate_exact_checks']} == {1}
    exact[2,1] += 1e-7
    resolved = p.geometry(exact)
    assert resolved['contact_resolution']['resolved']
    assert resolved['areas'][1,3] == pytest.approx(np.sqrt(2)*(exact[2,1]-.5), rel=1e-8)
