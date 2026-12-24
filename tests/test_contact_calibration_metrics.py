import copy
import json

import numpy as np
import pytest

from embryo.compaction_benchmark import energy_parts
from embryo.contact_calibration_metrics import (TERMS, force_components,
    force_decomposition, motion_prediction, observe, stationarity)
from embryo.contact_calibration_setup import make_case
from embryo.mechanics_float64_reference import rhs
from embryo.model import Config


def configuration(**changes):
    return Config(grid=6,extent=.6,interface_width=.0425,surface_tension=2.,
        fate_tension=0.,fate_adhesion=0.,polarity_tension=0.,**changes)


def random_state(config):
    rng = np.random.default_rng(711)
    p = rng.uniform(.1,.9,size=(2,config.grid,config.grid,config.grid))
    dx = 2*config.extent/config.grid
    target = (p*p*(3-2*p)).sum(axis=(1,2,3))*dx**3*1.02
    return p,target,rng


def geometry_oracle(p,dx,extent):
    x = (np.arange(p.shape[1])+.5)*dx-extent
    xyz = np.stack(np.meshgrid(x,x,x,indexing="ij"))
    h = p*p*(3-2*p)
    v = h.sum(axis=(1,2,3))*dx**3
    center = np.einsum("nijk,dijk->nd",h,xyz)*dx**3/v[:,None]
    return v,center


@pytest.mark.parametrize("part",TERMS)
def test_each_force_is_negative_discrete_energy_gradient(part):
    c = configuration()
    p,target,rng = random_state(c)
    direction = rng.normal(size=p.shape)
    direction /= np.linalg.norm(direction)
    delta = 1e-5
    energy_name = {"repulsion":"overlap","adhesion":"attraction"}.get(part,part)
    measured = (energy_parts(p+delta*direction,target,c)[energy_name]-
                energy_parts(p-delta*direction,target,c)[energy_name])/(2*delta)
    force = force_components(p,target,c)[part]
    expected = -np.sum(force*direction)*(2*c.extent/c.grid)**3
    assert measured == pytest.approx(expected,rel=3e-6,abs=2e-10)


@pytest.mark.parametrize("adhesion,repulsion",[(0.,0.),(0.,3.),(4.,3.),(8.,6.),(32.,3.)])
def test_independent_component_sum_matches_reference_rhs(adhesion,repulsion):
    c = configuration(adhesion=adhesion,repulsion=repulsion)
    p,target,_ = random_state(c)
    terms = force_components(p,target,c)
    total = sum(terms.values())
    reference = rhs(p,np.ones(2),np.zeros((2,3)),target,c)
    assert abs(total-reference).max() < 1e-13
    if adhesion == 0:
        assert np.count_nonzero(terms["adhesion"]) == 0
    if repulsion == 0:
        assert np.count_nonzero(terms["repulsion"]) == 0


@pytest.mark.parametrize("part",TERMS+("total",))
def test_predicted_volume_centroid_and_separation_rates_match_tiny_update(part):
    c = configuration()
    p,target,_ = random_state(c)
    terms = force_components(p,target,c)
    force = sum(terms.values()) if part == "total" else terms[part]
    dx,mobility,delta = 2*c.extent/c.grid,2.,1e-6
    prediction = motion_prediction(p,force,dx,c.extent,mobility)
    vm,cm = geometry_oracle(p-delta*mobility*force,dx,c.extent)
    vp,cp = geometry_oracle(p+delta*mobility*force,dx,c.extent)
    assert np.allclose((vp-vm)/(2*delta),prediction["physical_volume_rates"],rtol=1e-6,atol=2e-9)
    assert np.allclose((cp-cm)/(2*delta),prediction["physical_centroid_rates"],rtol=1e-6,atol=2e-9)
    separation_derivative = (np.linalg.norm(cp[1]-cp[0])-np.linalg.norm(cm[1]-cm[0]))/(2*delta)
    assert separation_derivative == pytest.approx(prediction["physical_separation_rate"],rel=1e-6,abs=2e-9)


def test_force_attribution_is_additive_but_energy_terms_include_cross_products():
    c = configuration()
    p,target,_ = random_state(c)
    record = force_decomposition(p,target,c,mobility=2.)
    assert record["sum_matches_reference"]
    assert record["sum_reference_max_abs"] < 1e-13
    assert record["volume_rate_sum_error"] < 1e-12
    assert record["centroid_rate_sum_error"] < 1e-12
    assert record["separation_rate_sum_error"] < 1e-12
    assert record["energy_decay_sum_error"] < 1e-12
    total = rhs(p,np.ones(2),np.zeros((2,3)),target,c)
    expected_decay = 2*np.sum(total*total)*(2*c.extent/c.grid)**3
    assert record["reference_total"]["energy_decay_contribution"] == pytest.approx(expected_decay)
    assert "not exact native finite-step" in record["interpretation"]
    json.dumps(record,allow_nan=False)


def specimen(kind="doublet"):
    return make_case(dict(kind=kind,preparation="overlap" if kind=="doublet" else "isolated",
                         radius=.25,grid=32,extent=.8,dt=.0001,adhesion=4.,repulsion=3.))


def test_observer_uses_each_cell_center_and_keeps_compatible_physical_units():
    sim = specimen()
    before = copy.deepcopy(sim.phi)
    row = observe(sim)
    assert np.array_equal(sim.phi,before)
    assert len(row["inner_half_radius_phase_mean"]) == 2
    assert min(row["inner_half_radius_phase_mean"]) > .9
    assert row["high_core_components"] == [1,1]
    assert len(row["high_core_volume"]) == 2
    assert row["high_core_overlap_volume"] == 0.
    assert row["adhesion"] == 4. and row["repulsion"] == 3.
    for suffix in ("effective","visible"):
        raw,physical = row["force_"+suffix],row["physical_rhs_"+suffix]
        assert physical["max_abs"] == 2*raw["max_abs"]
        assert physical["squared_rhs_integral"] == 4*raw["discrete_directional_dissipation"]
        assert physical["energy_decay_rate"] == 2*raw["discrete_directional_dissipation"]
        assert row["force_decomposition_"+suffix]["sum_matches_reference"]
    assert row["continuum_sigma"] == pytest.approx(.085*np.sqrt(2)/6)
    assert row["discrete_planar_sigma"] > 0
    json.dumps(row,allow_nan=False)


def test_isolated_cell_has_no_invented_separation_or_overlap():
    row = observe(specimen("single"))
    assert row["nearest_center_distance"] == [None]
    assert row["high_core_overlap_volume"] is None
    for key in ("force_decomposition_effective","force_decomposition_visible"):
        assert row[key]["reference_total"]["physical_separation_rate"] is None
        assert row[key]["separation_rate_sum_error"] is None
        assert all(t["physical_separation_rate"] is None for t in row[key]["terms"].values())
    json.dumps(row,allow_nan=False)


def test_coincident_centroids_report_unresolved_direction_without_nan():
    c = configuration()
    p,target,_ = random_state(c)
    p[1] = p[0]
    prediction = motion_prediction(p,np.ones_like(p),.2,.6,2.)
    assert prediction["physical_separation_rate"] is None
    assert "Coincident" in prediction["separation_rate_reason"]
    json.dumps(prediction,allow_nan=False)


def test_stationarity_preserves_physical_late_window_threshold():
    base = dict(volumes=[1.,1.],peak_phi=[.99,.99],nearest_center_distance=[.4,.4],
        energy=dict(total=1.),components=[1,1],
        force_effective=dict(max_abs=7.5e-5,interface_voxels=12),
        force_visible=dict(max_abs=7.5e-5,interface_voxels=12),
        physical_rhs_effective=dict(max_abs=1.5e-4,interface_voxels=12),
        physical_rhs_visible=dict(max_abs=1.5e-4,interface_voxels=12))
    history = [dict(base,time=float(t)) for t in np.arange(5)*.075]
    result = stationarity(history)
    assert result["late_observables_stable"]
    assert not result["force_small"] and not result["candidate_equilibrium"]
    assert result["maximum_force"] == .00015
    assert not result["equilibrium_established"]


def test_nonconstant_materials_are_not_mislabelled_as_baseline():
    c = configuration()
    p,target,_ = random_state(c)
    c.polarity_tension = .1
    with pytest.raises(ValueError,match="Constant baseline"):
        force_components(p,target,c)
