"""Physical observation and prospective-panel safeguards for free mechanics."""
import copy
import importlib.util
import json
import math
from pathlib import Path

import numpy as np
import pytest

PATH=Path(__file__).resolve().parents[1]/"benchmarks/vertex_mechanics_qualification.py"
spec=importlib.util.spec_from_file_location("qualification_test_subject",PATH)
Q=importlib.util.module_from_spec(spec);spec.loader.exec_module(Q)


def test_six_paths_are_one_distorted_preparation():
    c=Q.default_config();specs=Q.validate_config(c)
    assert len(specs)==6
    assert {s["preparation"] for s in specs}=={"distorted"}
    assert [s["dt"] for s in specs]==[.01,.005,.01,.005,.005,.0025]
    assert c["late_window"]==[170.,180.]
    assert c["budget"]["developmental_histories"]==0


@pytest.mark.parametrize("key,value",[
    ("duration",181.),("sample_interval",.5),("late_window",[160.,180.]),
    ("timesteps",[[.02,.01],[.01,.005],[.005,.0025]]),
    ("maximum_steps",300000),("mesh_levels",[{"polar":6,"azimuth":24}]),
])
def test_panel_cannot_expand(key,value):
    c=Q.default_config();c[key]=value
    with pytest.raises(ValueError,match="Registered qualification"):
        Q.validate_config(c)


@pytest.mark.parametrize("key",["volume_relative","late_energy_span_relative","late_budget_relative",
    "dt_late_dissipation_relative","minimum_triangle_quality"])
def test_physical_or_solver_thresholds_cannot_relax(key):
    c=Q.default_config();section="solver" if key=="minimum_triangle_quality" else "gates"
    c[section][key]*=2
    with pytest.raises(ValueError):Q.validate_config(c)


def test_optional_numba_backend_requires_its_frozen_source():
    c=Q.default_config();c["backend"]="numba"
    with pytest.raises(ValueError):Q.validate_config(c)
    c["sources"].append("embryo/vertex_mechanics_fast.py")
    c["sources"].append("tests/test_vertex_mechanics_fast.py")
    assert len(Q.validate_config(c))==6
    c["backend"]="unvalidated"
    with pytest.raises(ValueError):Q.validate_config(c)


def test_budgeted_backend_pins_method_and_keeps_qualification_gates():
    c=Q.default_config();c["backend"]="budgeted"
    c["sources"] += ["embryo/vertex_mechanics_fast.py","tests/test_vertex_mechanics_fast.py",
                     "embryo/vertex_mechanics_budgeted.py","tests/test_vertex_mechanics_budgeted.py"]
    with pytest.raises(ValueError,match="local controller"):Q.validate_config(c)
    c["energy_accounting"]=dict(relative_fraction=.01,maximum_halvings=12,roundoff_factor=128)
    assert len(Q.validate_config(c))==6
    assert c["gates"]==Q.default_config()["gates"]
    c["energy_accounting"]["relative_fraction"] = .02
    with pytest.raises(ValueError,match="local controller"):Q.validate_config(c)


def test_triangle_quadrature_integrates_moments_exactly():
    vertices=np.array([[0.,0,0],[1,0,0],[0,1,0]])
    points,weights=Q.triangle_quadrature(vertices,np.array([[0,1,2]]))
    assert weights.sum()==pytest.approx(.5)
    assert np.sum(weights*points[:,0])==pytest.approx(1/6)
    assert np.sum(weights*points[:,0]**2)==pytest.approx(1/12)
    assert np.sum(weights*points[:,0]*points[:,1])==pytest.approx(1/24)


def test_plane_moments_unchanged_by_triangle_subdivision():
    vertices=np.array([[0.,0,0],[1,0,0],[0,1,0],[1/3,1/3,0]])
    whole=Q.plane_readout(vertices,np.array([[0,1,2]]))
    split=Q.plane_readout(vertices,np.array([[0,1,3],[1,2,3],[2,0,3]]))
    assert split["area"]==pytest.approx(whole["area"])
    np.testing.assert_allclose(split["center"],whole["center"],atol=1e-15)
    np.testing.assert_allclose(split["covariance"],whole["covariance"],atol=1e-15)
    assert split["rms"]==0


def test_plane_observation_is_rigid_motion_covariant():
    vertices=np.array([[0.,0,0],[1,0,0],[0,1,0],[1,1,.04]])
    faces=np.array([[0,1,2],[1,3,2]])
    rotation=np.array([[1,0,0],[0,0,-1],[0,1,0]])
    first=Q.plane_readout(vertices,faces)
    second=Q.plane_readout(vertices@rotation+[10.,-2,5],faces)
    assert first["rms"]==pytest.approx(second["rms"],abs=1e-15)
    np.testing.assert_allclose(np.array(first["center"])@rotation+[10.,-2,5],second["center"],atol=1e-15)


def test_quadrature_rejects_degenerate_surface():
    with pytest.raises(ValueError):
        Q.triangle_quadrature(np.zeros((3,3)),np.array([[0,1,2]]))


def test_young_target_is_independent_continuum_reference():
    p=Q.default_config()["parameters"]
    target=Q.young_target(p)
    assert target["external_angle"]==pytest.approx(2*math.acos(.6))
    assert target["contact_area"]==pytest.approx(math.pi*target["a"]**2)
    p["gamma_contact"]=2
    with pytest.raises(ValueError):Q.young_target(p)


def synthetic_arrays():
    # Constant D=1, exact energy slope and accepted .25 clocks.
    return dict(internal_times=np.linspace(0,1,5),times=np.array([0.,.5,1.]),
        sample_dissipation=np.ones(3),diag__accepted_dt=np.full(4,.25),
        diag__dissipation_rate=np.ones(4),diag__energy_before=np.array([2.,1.75,1.5,1.25]),
        diag__energy_after=np.array([1.75,1.5,1.25,1.]))


def test_budget_uses_every_accepted_interval():
    a=synthetic_arrays();a["diag__dissipation_rate"]=np.array([1.,3,1,3])
    budget=Q.dissipation_budget(a,0.,1.)
    assert budget["integral"]==2
    assert budget["sampled_integral"]==1
    assert budget["defect_relative"]==.5
    assert budget["sampled_relative"]==.5
    assert budget["accepted_intervals"]==4


def test_budget_window_requires_exact_sample_endpoint():
    with pytest.raises(ValueError):Q.dissipation_budget(synthetic_arrays(),.1,1.)


def test_budget_exact_linear_case_and_late_subset():
    budget=Q.dissipation_budget(synthetic_arrays(),.5,1.)
    assert budget["loss"]==budget["integral"]==.5
    assert budget["defect_relative"]==0
    assert budget["sampled_relative"]==0


def test_rigid_alignment_never_reflects():
    points=np.array([[0.,0,0],[1,0,0],[0,2,0],[0,0,3]])
    rotated=points@np.array([[0.,-1,0],[1,0,0],[0,0,1]])+[4,-2,1]
    assert Q.aligned_rms(points,rotated)<1e-14
    reflected=points*np.array([-1.,1,1])
    assert Q.aligned_rms(points,reflected)>.1
    with pytest.raises(ValueError):Q.aligned_rms(points,points[:3])


def test_missing_panel_cannot_qualify(tmp_path):
    result=Q.summarize(tmp_path,Q.default_config(),[])
    assert not result["complete"]
    assert not result["source_checks_passed"]
    assert not result["numerical_3d_fixed_topology_qualified"]
    assert result["independent_audit_required"]
    assert result["old_pilot_qualification_unchanged"]


def test_freeze_snapshots_sources_and_detects_changes(tmp_path,monkeypatch):
    root=tmp_path/"repo";root.mkdir()
    c=Q.default_config()
    for source in c["sources"]:
        target=root/source;target.parent.mkdir(parents=True,exist_ok=True);target.write_text(source)
    monkeypatch.setattr(Q,"ROOT",root)
    output=tmp_path/"frozen"
    frozen=Q.freeze(c,output)
    assert Q.verify_sources(output)==frozen
    (output/"source"/c["sources"][0]).write_text("altered")
    with pytest.raises(ValueError,match="source changed"):Q.verify_sources(output)
    with pytest.raises(FileExistsError):Q.freeze(c,output)


def test_config_change_after_freeze_is_rejected(tmp_path,monkeypatch):
    root=tmp_path/"repo";root.mkdir()
    c=Q.default_config()
    for source in c["sources"]:
        target=root/source;target.parent.mkdir(parents=True,exist_ok=True);target.write_text(source)
    monkeypatch.setattr(Q,"ROOT",root)
    output=tmp_path/"frozen";Q.freeze(c,output)
    changed=json.loads((output/"frozen_config.json").read_text());changed["duration"]=200.
    Q.write_json(output/"frozen_config.json",changed)
    with pytest.raises(ValueError,match="configuration changed"):Q.verify_sources(output)


def test_registered_design_is_copied_and_pinned(tmp_path,monkeypatch):
    root=tmp_path/"repo";root.mkdir();c=Q.default_config()
    for source in c["sources"]:
        target=root/source;target.parent.mkdir(parents=True,exist_ok=True);target.write_text(source)
    design=tmp_path/"design.md";design.write_text("Frozen scientific criteria")
    c["design_path"]=str(design);monkeypatch.setattr(Q,"ROOT",root)
    output=tmp_path/"frozen";Q.freeze(c,output)
    assert (output/"source/registered_design.md").read_text()==design.read_text()
    Q.verify_sources(output)
    (output/"source/registered_design.md").write_text("Weakened criteria")
    with pytest.raises(ValueError,match="design changed"):Q.verify_sources(output)


@pytest.fixture(scope="module")
def tiny_run(tmp_path_factory):
    # Unit fixture is an explicitly incomplete scientific horizon. It must
    # preserve raw arrays but cannot qualify settling or the production panel.
    c=Q.default_config();s=Q.validate_config(c)[0]
    c["duration"]=.02;c["sample_interval"]=.01;c["late_window"]=[.01,.02]
    output=tmp_path_factory.mktemp("tiny_mechanics")
    record=Q.execute_case(output,c,s)
    return c,s,output,record


def test_tiny_force_driven_path_is_saved_but_not_settled(tiny_run):
    c,s,output,record=tiny_run
    assert record["operational_error"] is None,record
    assert record["trajectory_complete"]
    assert not record["audit"]["passed"]
    assert record["audit"]["checks"]["volume_relative"]
    assert record["audit"]["checks"]["energy_step_relative"]
    assert not record["audit"]["checks"]["final_rim_axis_ratio"]
    assert (output/(s["case_id"]+".npz")).is_file()
    assert record["topology_changes"]==0
    assert not record["cap_or_symmetry_projection"]


def test_raw_path_preserves_three_subsets_and_force_witnesses(tiny_run):
    _,s,output,_=tiny_run
    a=np.load(output/(s["case_id"]+".npz"))
    assert a["initial_velocity"].shape==a["states"][0].shape
    assert a["initial_volume_gradients"].shape[0]==2
    assert len(a["internal_times"])==len(a["diag__accepted_dt"])+1
    for name in ("free0_faces","free1_faces","interface_faces"):
        assert np.any(np.linalg.norm(a["states"][-1,np.unique(a[name])]-a["states"][0,np.unique(a[name])],axis=1)>0)


def test_case_cannot_overwrite_or_retry(tiny_run):
    c,s,output,_=tiny_run
    with pytest.raises(FileExistsError):Q.execute_case(output,c,s)


def test_area_weighted_sphere_observation_is_rigid_invariant(tiny_run):
    _,s,output,_=tiny_run
    a=np.load(output/(s["case_id"]+".npz"))
    obs=Q.isolated_module(Q.ROOT/"embryo/mesh_observables.py","_sphere_test_obs")
    rim=obs.boundary_cycle(a["interface_faces"])
    first=Q.sphere_readout(a["states"][0],[a["free0_faces"],a["free1_faces"]],rim)
    rotation=np.array([[0.,0,1],[0,1,0],[-1,0,0]])
    second=Q.sphere_readout(a["states"][0]@rotation+[5.,-3,4],[a["free0_faces"],a["free1_faces"]],rim)
    assert second["mean_angle"]==pytest.approx(first["mean_angle"],abs=1e-9)
    assert second["maximum_rms"]==pytest.approx(first["maximum_rms"],abs=1e-10)


def test_workers_cannot_expand_cpu_budget(tmp_path):
    for workers in (True,0,4):
        with pytest.raises(ValueError):Q.run(tmp_path,workers)


def test_invalid_config_cannot_create_freeze_output(tmp_path):
    c=Q.default_config();c["duration"]=200.
    output=tmp_path/"not_created"
    with pytest.raises(ValueError):Q.freeze(c,output)
    assert not output.exists()


def test_started_marker_prevents_second_invocation_before_cases_exist(tmp_path):
    output=tmp_path/"frozen";Q.freeze(Q.default_config(),output)
    analysis=output/"analysis";analysis.mkdir()
    marker=analysis/"started.json";marker.write_text('{"production_started":true}')
    with pytest.raises(FileExistsError):Q.run(output,1)
    assert marker.read_text()=='{"production_started":true}'
    assert not list((analysis/"cases").iterdir())


def test_raw_integration_survives_endpoint_force_failure(tmp_path,monkeypatch):
    c=Q.default_config();s=Q.validate_config(c)[0]
    c["duration"]=.02;c["sample_interval"]=.01;c["late_window"]=[.01,.02]
    model,initial,preparation=Q.make_candidate(c,s)
    integrate=model.integrate;energy=model.energy_gradient
    completed=[False]
    def integration(**kwargs):
        result=integrate(**kwargs);completed[0]=True;return result
    def energy_after_integration(vertices):
        if completed[0]:raise FloatingPointError("endpoint witness failed")
        return energy(vertices)
    monkeypatch.setattr(model,"integrate",integration)
    monkeypatch.setattr(model,"energy_gradient",energy_after_integration)
    monkeypatch.setattr(Q,"make_candidate",lambda *_:(model,initial,preparation))
    record=Q.execute_case(tmp_path,c,s)
    assert record["trajectory_complete"]
    assert "endpoint witness failed" in record["operational_error"]
    assert record["audit"] is None
    raw=np.load(tmp_path/(s["case_id"]+".npz"))
    assert len(raw["states"])==3
    assert "diag__accepted_dt" in raw
    assert "initial_velocity" not in raw
    assert record["arrays_sha256"]==Q.digest(tmp_path/(s["case_id"]+".npz"))


def test_partial_integration_remains_failed_and_preserves_arrays(tmp_path,monkeypatch):
    c=Q.default_config();s=Q.validate_config(c)[0]
    c["duration"]=.02;c["sample_interval"]=.01;c["late_window"]=[.01,.02]
    model,initial,preparation=Q.make_candidate(c,s)
    partial=model.integrate(.01,.01,initial_vertices=initial,sample_interval=.01)
    partial["complete"]=False
    class PartialError(RuntimeError):pass
    error=PartialError("forced incomplete path");error.partial_result=partial
    def fail(**kwargs):raise error
    monkeypatch.setattr(model,"integrate",fail)
    monkeypatch.setattr(Q,"make_candidate",lambda *_:(model,initial,preparation))
    record=Q.execute_case(tmp_path,c,s)
    assert not record["trajectory_complete"]
    assert record["final_time"]==.01
    assert record["audit"] is None
    assert "forced incomplete" in record["operational_error"]
    raw=np.load(tmp_path/(s["case_id"]+".npz"))
    assert len(raw["states"])==2
