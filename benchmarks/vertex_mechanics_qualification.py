"""Prospective settling, spatial and temporal qualification of free 3D mechanics.

This panel retains the original bonded-doublet equations. It does not fit an
equilibrium, constrain a cap, or create contacts. Physical observations use
triangle-area and edge-arclength measures rather than equal vertex weights.
An independent embedding/force audit is required in addition to these source
checks. Older pilot flags are never rewritten.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import shutil
import sys
import time

import numpy as np
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parents[1]


def isolated_module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def json_value(value):
    if isinstance(value, dict):
        return {key: json_value(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_value(item) for item in value]
    if isinstance(value, (np.generic, np.ndarray)):
        return value.tolist()
    return value


def write_json(path, value):
    Path(path).write_text(json.dumps(json_value(value), indent=2, allow_nan=False)+"\n")


def default_config():
    """Six numerical paths, one physical distorted preparation, no fitted data."""
    return dict(kind="vertex_mechanics_qualification", name="free-vertex-mechanics-qualification-v1",
        parameters=dict(volume=4*math.pi/3, gamma_medium=1., gamma_contact=1.2,
            mobility=.05, initial_a=.6638612266929949,
            perturbation_epsilon=.08, interface_bump=.04),
        mesh_levels=[dict(polar=6, azimuth=24), dict(polar=9, azimuth=36), dict(polar=12, azimuth=48)],
        timesteps=[[.01, .005], [.01, .005], [.005, .0025]],
        duration=180., sample_interval=1., late_window=[170., 180.], maximum_steps=200000,
        solver=dict(volume_tolerance=2e-13, minimum_triangle_quality=.05,
            minimum_area_scaled=1e-10, minimum_edge_scaled=1e-8, maximum_backtracks=12,
            maximum_newton_iterations=10, maximum_newton_backtracks=12, armijo=1e-4),
        gates=dict(volume_relative=1e-10, energy_step_relative=1e-12,
            final_area_relative=[.08,.05,.035], fitted_young_angle_absolute=[math.radians(5),math.radians(3),math.radians(2)],
            sphere_fit_rms_scaled=[.02,.01,.007], interface_planarity_rms_scaled=[.005,.003,.002],
            final_rim_axis_ratio=[1.05,1.03,1.02], initial_distorted_rim_axis_ratio_min=1.1,
            initial_distorted_planarity_rms_scaled_min=.002, terminal_rms_velocity_scaled=.02,
            late_energy_span_relative=1e-4, mesh_area_relative=.03,
            mesh_fitted_angle_absolute=math.radians(2), analytic_error_monotonic_slack=1e-12,
            dt_area_relative=.001, dt_vertex_rms_scaled=.001, actual_step_mean_ratio_min=1.5,
            gram_condition_max=1e8, projected_volume_rate_absolute=1e-10,
            late_budget_relative=.05, whole_budget_relative=.05, sampled_budget_relative=.05,
            dt_late_loss_relative=.01, dt_late_dissipation_relative=.01,
            positive_budget_floor_relative=1e-12, wire_subdivision_relative=1e-10,
            circle_subdivision_relative=1e-8, intersection_length_scaled=1e-10,
            intersection_area_scaled=1e-10),
        budget=dict(new_trajectories=6, preparations=1, developmental_histories=0,
            experimental_datasets=0, parameter_fits=0, new_equilibrium_roots=0),
        sources=["embryo/vertex_doublet.py", "embryo/contact_dynamics.py", "embryo/mesh_observables.py",
            "benchmarks/vertex_mechanics_qualification.py", "tests/test_vertex_mechanics_qualification.py"],
        scope="Force-driven free 3D vertices, interface and contact rim; one bonded fixed topology. No contact creation, detachment, remeshing or developmental promotion.")


def validate_config(config):
    """Reject scope expansion or weakened prospective thresholds."""
    expected = default_config()
    backend=config.get("backend","reference")
    if backend not in ("reference","numba","budgeted"):
        raise ValueError("Only the separately validated reference, numba or budgeted equations are supported")
    if backend in ("numba","budgeted"):
        expected["sources"].append("embryo/vertex_mechanics_fast.py")
        expected["sources"].append("tests/test_vertex_mechanics_fast.py")
    if backend=="budgeted":
        expected["sources"].append("embryo/vertex_mechanics_budgeted.py")
        expected["sources"].append("tests/test_vertex_mechanics_budgeted.py")
        if config.get("energy_accounting") != dict(relative_fraction=.01, maximum_halvings=12, roundoff_factor=128):
            raise ValueError("Budgeted integration requires the fixed prospective local controller")
    for key in ("kind", "parameters", "mesh_levels", "timesteps", "duration", "sample_interval",
                "late_window", "maximum_steps", "solver", "gates", "budget", "sources"):
        if config.get(key) != expected[key]:
            raise ValueError(f"Registered qualification field changed: {key}")
    specs = []
    for mesh_index, (mesh, clocks) in enumerate(zip(config["mesh_levels"], config["timesteps"])):
        for timestep_index, dt in enumerate(clocks):
            specs.append(dict(case_id=f"distorted-mesh{mesh_index}-dt{timestep_index}",
                mesh_index=mesh_index, timestep_index=timestep_index,
                preparation="distorted", mesh=mesh, dt=dt))
    return specs


def young_target(parameters):
    alpha = parameters["gamma_contact"]/(2*parameters["gamma_medium"])
    if not 0 < alpha < 1:
        raise ValueError("Young comparison requires a finite bonded doublet")
    radius = (3*parameters["volume"]/(math.pi*(2+3*alpha-alpha**3)))**(1/3)
    return dict(R=radius, a=radius*math.sqrt(1-alpha*alpha),
        contact_area=math.pi*radius**2*(1-alpha*alpha), external_angle=2*math.acos(alpha))


def triangle_quadrature(vertices, faces):
    """Positive degree-2 area quadrature on each physical straight triangle."""
    triangles = np.asarray(vertices)[np.asarray(faces)]
    areas = np.linalg.norm(np.cross(triangles[:,1]-triangles[:,0], triangles[:,2]-triangles[:,0]),axis=1)/2
    if np.any(areas <= 0):
        raise ValueError("Quadrature requires positive triangles")
    bary = np.full((3,3), 1/6)
    np.fill_diagonal(bary, 2/3)
    points = np.einsum("qa,fad->fqd",bary,triangles).reshape((-1,3))
    return points, np.repeat(areas/3,3)


def plane_readout(vertices, faces):
    """Exact area-weighted triangle centroid, covariance and plane residual."""
    points, weights = triangle_quadrature(vertices,faces)
    center = np.average(points,axis=0,weights=weights)
    residual = points-center
    covariance = np.einsum("i,ij,ik->jk",weights,residual,residual)/weights.sum()
    values, vectors = np.linalg.eigh(covariance)
    normal = vectors[:,0]
    rms = float(np.sqrt(np.average((residual@normal)**2,weights=weights)))
    return dict(center=center.tolist(),normal=normal.tolist(),rms=rms,
        covariance=covariance.tolist(), area=float(weights.sum()))


def sphere_readout(vertices, free_faces, rim):
    """Area-weighted geometric sphere fit, used only as an observation map.

    Geometric residuals use declared degree-2 triangle quadrature. The fit is
    approximate for curved surfaces represented by straight facets, while area
    and first/second moments are exact for those facets. No target tension is
    supplied to this fit or to the mechanics integrator.
    """
    fits=[]
    for faces in free_faces:
        points, weights=triangle_quadrature(vertices,faces)
        center0=np.average(points,axis=0,weights=weights)
        local=points-center0
        root=np.sqrt(weights/weights.sum())
        algebraic=np.linalg.lstsq(root[:,None]*np.column_stack((2*local,np.ones(len(local)))),
            root*np.sum(local*local,axis=1),rcond=None)[0]
        center=center0+algebraic[:3]
        radius=math.sqrt(float(algebraic[:3]@algebraic[:3]+algebraic[3]))
        result=least_squares(lambda q:root*(np.linalg.norm(points-q[:3],axis=1)-q[3]),
            np.r_[center,radius],bounds=([-np.inf]*3+[1e-15],[np.inf]*4),
            xtol=1e-12,ftol=1e-12,gtol=1e-12,max_nfev=100)
        if not result.success or not np.all(np.isfinite(result.x)):
            raise RuntimeError("Area-weighted geometric sphere fit failed")
        fits.append(dict(center=result.x[:3].tolist(),radius=float(result.x[3]),
            rms=float(np.linalg.norm(result.fun)), quadrature_order=2,nfev=result.nfev))
    a=np.asarray(vertices)[rim]
    b=np.roll(a,-1,axis=0)
    nodes,raw_weights=np.polynomial.legendre.leggauss(16)
    fractions=(nodes+1)/2
    points=(a[:,None,:]+fractions[None,:,None]*(b-a)[:,None,:]).reshape((-1,3))
    weights=(np.linalg.norm(b-a,axis=1)[:,None]*(raw_weights/2)[None,:]).ravel()
    normals=[points-np.asarray(fit["center"]) for fit in fits]
    normals=[normal/np.linalg.norm(normal,axis=1)[:,None] for normal in normals]
    angles=np.arccos(np.clip(-np.sum(normals[0]*normals[1],axis=1),-1,1))
    mean=float(np.average(angles,weights=weights))
    return dict(cells=fits,mean_angle=mean,
        angle_std=float(np.sqrt(np.average((angles-mean)**2,weights=weights))),
        maximum_rms=max(f["rms"] for f in fits),rim_quadrature_order=16)


def make_candidate(config,spec,model_module=None):
    model_name={"reference":"vertex_doublet.py","numba":"vertex_mechanics_fast.py","budgeted":"vertex_mechanics_budgeted.py"}[config.get("backend","reference")]
    default_source=ROOT/"embryo"/model_name
    mechanical=model_module or isolated_module(config.get("mechanics_source",default_source),"_qualified_vertex_model")
    cap=isolated_module(config.get("initializer_source",ROOT/"embryo/contact_dynamics.py"),"_qualified_cap_initializer")
    p=config["parameters"]
    initial_model=cap.CapDoublet(volume=p["volume"],gamma_medium=p["gamma_medium"],
        gamma_contact=p["gamma_contact"],mobility=p["mobility"])
    mesh=initial_model.closed_meshes(p["initial_a"],polar_rings=spec["mesh"]["polar"],azimuth_segments=spec["mesh"]["azimuth"])
    model=mechanical.VertexDoublet.from_cap_mesh(mesh,target_volume=p["volume"],
        gamma_medium=p["gamma_medium"],gamma_contact=p["gamma_contact"],mobility=p["mobility"],**config["solver"])
    initial,preparation=model.perturb_vertices(epsilon=p["perturbation_epsilon"],interface_bump=p["interface_bump"])
    return model,initial,preparation


def _relative(first,second):
    denominator=max(abs(first),abs(second))
    return abs(first-second)/denominator if denominator else 0.


def dissipation_budget(arrays,start,end):
    """All accepted intervals in a sample-aligned window, never sample-only."""
    clocks=arrays["internal_times"]
    indices=np.flatnonzero((clocks[:-1]>=start)&(clocks[1:]<=end))
    if not len(indices) or clocks[indices[0]]!=start or clocks[indices[-1]+1]!=end:
        raise ValueError("Budget window must exactly match accepted sample endpoints")
    energy=np.r_[arrays["diag__energy_before"][0],arrays["diag__energy_after"]]
    loss=float(energy[indices[0]]-energy[indices[-1]+1])
    integral=float(np.sum(arrays["diag__accepted_dt"][indices]*arrays["diag__dissipation_rate"][indices]))
    sample=(arrays["times"]>=start)&(arrays["times"]<=end)
    sampled=float(np.trapezoid(arrays["sample_dissipation"][sample],arrays["times"][sample]))
    return dict(loss=loss,integral=integral,sampled_integral=sampled,
        defect_relative=_relative(loss,integral),sampled_relative=abs(sampled-integral)/integral if integral else 0.,
        accepted_intervals=int(len(indices)),window=[start,end])


def _level(config,key,mesh_index):
    value=config["gates"][key]
    return value[mesh_index] if isinstance(value,list) else value


def audit_path(arrays,config,spec,model):
    obs=isolated_module(config.get("observables_source",ROOT/"embryo/mesh_observables.py"),"_qualification_observables")
    p,g=config["parameters"],config["gates"]
    r0=(3*p["volume"]/(4*math.pi))**(1/3)
    states=arrays["states"]
    rim=obs.boundary_cycle(arrays["interface_faces"])
    polygons=[obs.polygon_observables(state[rim]) for state in states]
    interface_plane=[plane_readout(state,arrays["interface_faces"]) for state in states]
    fits=[sphere_readout(states[k],[arrays["free0_faces"],arrays["free1_faces"]],rim) for k in (0,-1)]
    target=young_target(p)
    energy=np.r_[arrays["diag__energy_before"][0],arrays["diag__energy_after"]]
    selected_energy=np.asarray([model.energy_gradient(state)[0] for state in states])
    volumes=np.asarray([model.volumes_and_gradients(state)[0] for state in states])
    fullvol=np.column_stack((arrays["diag__volume0"],arrays["diag__volume1"]))
    late=arrays["internal_times"]>=config["late_window"][0]
    late_budget=dissipation_budget(arrays,*config["late_window"])
    whole_budget=dissipation_budget(arrays,0.,config["duration"])
    metrics=dict(volume_relative=float(max(np.max(abs(volumes/p["volume"]-1)),np.max(abs(fullvol/p["volume"]-1)))),
        energy_step_relative=float(max(0.,np.max(np.diff(energy))))/energy[0],
        final_area_relative=abs(interface_plane[-1]["area"]/target["contact_area"]-1),
        fitted_young_angle_absolute=abs(fits[-1]["mean_angle"]-target["external_angle"]),
        sphere_fit_rms_scaled=fits[-1]["maximum_rms"]/r0,
        interface_planarity_rms_scaled=interface_plane[-1]["rms"]/r0,
        final_rim_axis_ratio=polygons[-1]["wire_axis_ratio"],
        initial_distorted_rim_axis_ratio_min=polygons[0]["wire_axis_ratio"],
        initial_distorted_planarity_rms_scaled_min=interface_plane[0]["rms"]/r0,
        terminal_rms_velocity_scaled=arrays["final_rms_speed"].item()/(p["mobility"]*p["gamma_medium"]/r0),
        late_energy_span_relative=float(np.ptp(energy[late]))/energy[0],
        gram_condition_max=float(max(np.max(arrays["diag__gram_condition"]),arrays["initial_gram_condition"],arrays["final_gram_condition"])),
        projected_volume_rate_absolute=float(max(np.max(arrays["diag__maximum_volume_rate"]),arrays["initial_maximum_volume_rate"],arrays["final_maximum_volume_rate"])),
        late_budget_relative=late_budget["defect_relative"],whole_budget_relative=whole_budget["defect_relative"],
        sampled_budget_relative=late_budget["sampled_relative"],mean_actual_step=float(np.mean(arrays["diag__accepted_dt"])))
    checks={key:bool(metrics[key]<=_level(config,key,spec["mesh_index"])) for key in
        ("volume_relative","energy_step_relative","final_area_relative","fitted_young_angle_absolute",
         "sphere_fit_rms_scaled","interface_planarity_rms_scaled","final_rim_axis_ratio",
         "terminal_rms_velocity_scaled","late_energy_span_relative","gram_condition_max",
         "projected_volume_rate_absolute","late_budget_relative","whole_budget_relative","sampled_budget_relative")}
    for key in ("initial_distorted_rim_axis_ratio_min","initial_distorted_planarity_rms_scaled_min"):
        checks[key]=bool(metrics[key]>=g[key])
    for key in ("minimum_triangle_quality","minimum_area_scaled","minimum_edge_scaled"):
        metrics[key]=float(min(np.min(arrays["diag__"+key]),model.quality(states[0])[key]))
        checks[key]=bool(metrics[key]>=config["solver"][key])
    selected_area=np.asarray([r["area"] for r in interface_plane])
    subdivision_wire=0.
    subdivision_circle=0.
    for vertices, original in zip(states,polygons):
        points=vertices[rim]
        inserted=.63*points+.37*np.roll(points,-1,axis=0)
        divided=np.empty((2*len(points),3));divided[::2]=points;divided[1::2]=inserted
        observed=obs.polygon_observables(divided)
        for key in ("wire_axis_ratio","wire_length","plane_rms"):
            if key in original:
                subdivision_wire=max(subdivision_wire,abs(observed[key]-original[key])/max(1.,r0))
        for key in ("circle_radius","circle_rms","radial_min","radial_max"):
            if key in original:
                subdivision_circle=max(subdivision_circle,abs(observed[key]-original[key])/r0)
    metrics.update(wire_subdivision_relative=subdivision_wire,circle_subdivision_relative=subdivision_circle)
    checks.update(wire_subdivision_relative=bool(subdivision_wire<=g["wire_subdivision_relative"]),
        circle_subdivision_relative=bool(subdivision_circle<=g["circle_subdivision_relative"]),
        finite=all(np.all(np.isfinite(a)) for a in arrays.values() if np.issubdtype(a.dtype,np.number)),
        initial_exact=bool(np.array_equal(states[0],arrays["initial_vertices"])),
        final_exact=bool(np.array_equal(states[-1],arrays["final_vertices"])),
        common_clocks=bool(np.array_equal(arrays["times"],np.linspace(0.,config["duration"],round(config["duration"]/config["sample_interval"])+1))),
        sample_indices=bool(np.array_equal(arrays["internal_times"][arrays["sample_indices"]],arrays["times"])),
        accepted_clocks=bool(len(arrays["internal_times"])==len(arrays["diag__accepted_dt"])+1 and
            arrays["internal_times"][0]==0. and arrays["internal_times"][-1]==config["duration"] and
            np.all(np.diff(arrays["internal_times"])>0) and
            np.max(abs(np.diff(arrays["internal_times"])-arrays["diag__accepted_dt"]))<=1e-12*config["duration"] and
            np.max(arrays["diag__accepted_dt"])<=spec["dt"]*(1+1e-12)),
        energy_continuity=bool(np.array_equal(arrays["diag__energy_before"][1:],arrays["diag__energy_after"][:-1])),
        selected_energy=bool(np.max(abs(selected_energy-energy[arrays["sample_indices"]]))/energy[0]<=1e-12),
        positive_budgets=bool(min(late_budget["loss"],late_budget["integral"])>g["positive_budget_floor_relative"]*energy[0]),
        no_shape_clipping=bool(np.all(arrays["diag__radius_or_shape_clipping_count"]==0)),
        recovery_rim=bool(polygons[-1]["wire_axis_ratio"]<polygons[0]["wire_axis_ratio"]),
        recovery_interface_plane=bool(interface_plane[-1]["rms"]<interface_plane[0]["rms"]),
        recovery_area=bool(abs(selected_area[-1]-target["contact_area"])<abs(selected_area[0]-target["contact_area"])),
        recovery_tension_angle=bool(abs(fits[-1]["mean_angle"]-target["external_angle"])<abs(fits[0]["mean_angle"]-target["external_angle"])))
    # Motion in all three material subsets is observed, not prescribed.
    rim_set=np.unique(rim)
    interface_interior=np.setdiff1d(np.unique(arrays["interface_faces"]),rim_set)
    free_interior=np.setdiff1d(np.unique(np.r_[arrays["free0_faces"],arrays["free1_faces"]]),np.unique(arrays["interface_faces"]))
    movement={name:float(np.max(np.linalg.norm(states[-1,ids]-states[0,ids],axis=1)))/r0 for name,ids in
        (("free_surface",free_interior),("shared_interface",interface_interior),("contact_rim",rim_set))}
    checks["all_subsets_move"]=all(value>1e-6 for value in movement.values())
    return dict(passed=bool(all(checks.values())),checks=checks,metrics=metrics,target=target,
        selected_energy=selected_energy.tolist(),selected_contact_area=selected_area.tolist(),
        rim_observations=polygons,interface_planes=interface_plane,sphere_fits=fits,
        late_budget=late_budget,whole_budget=whole_budget,subset_movement_scaled=movement)


def execute_case(output,config,spec):
    output=Path(output); output.mkdir(parents=True,exist_ok=True)
    for suffix in (".npz",".json"):
        if (output/(spec["case_id"]+suffix)).exists():
            raise FileExistsError("Qualification paths cannot be overwritten or retried")
    started=time.monotonic()
    record=dict(spec=spec,operational_error=None,trajectory_complete=False,audit=None)
    try:
        model,initial,preparation=make_candidate(config,spec)
        try:
            trajectory=model.integrate(duration=config["duration"],dt=spec["dt"],initial_vertices=initial,
                sample_interval=config["sample_interval"],maximum_steps=config["maximum_steps"])
        except Exception as error:
            if not hasattr(error,"partial_result"):
                raise
            trajectory=error.partial_result
            record["operational_error"]=f"{type(error).__name__}: {error}"
        arrays={key:np.asarray(trajectory[key]) for key in
            ("times","states","internal_times","sample_indices","final_vertices")}
        arrays.update(initial_vertices=initial,cell0_faces=model.cell_faces[0],cell1_faces=model.cell_faces[1],
            free0_faces=model.free_faces[0],free1_faces=model.free_faces[1],interface_faces=model.interface_faces,
            target_volumes=model.target_volumes)
        for name,values in trajectory["diagnostics"].items(): arrays["diag__"+name]=np.asarray(values)
        for name,values in trajectory["attempt_diagnostics"].items(): arrays["attempt__"+name]=np.asarray(values)
        # Integration evidence survives even if later endpoint/readout code
        # fails. Incomplete zero-step outputs are retained as well.
        np.savez_compressed(output/(spec["case_id"]+".npz"),**arrays)
        record.update(arrays_sha256=digest(output/(spec["case_id"]+".npz")),
            trajectory_complete=bool(trajectory["complete"]),final_time=trajectory["final_time"],
            initial_preparation=preparation,accepted_steps=len(arrays["internal_times"])-1,
            rejected_attempts=int(np.count_nonzero(~arrays.get("attempt__accepted",np.array([],dtype=bool)))),
            topology_changes=trajectory["topology_changes"],cap_or_symmetry_projection=trajectory["cap_or_symmetry_projection"])
        source={}
        for name,vertices in (("initial",initial),("final",trajectory["final_vertices"])):
            arrays[name+"_energy_gradient"]=model.energy_gradient(vertices)[1]
            arrays[name+"_volume_gradients"]=model.volumes_and_gradients(vertices)[1]
            arrays[name+"_masses"]=model.metric_weights(vertices)
            arrays[name+"_velocity"],source[name]=model.velocity(vertices)
            for key in ("gram_condition","maximum_volume_rate","rms_speed"):
                arrays[name+"_"+key]=np.asarray(source[name][key])
        arrays["sample_dissipation"]=np.asarray([model.velocity(vertices)[1]["dissipation_rate"] for vertices in arrays["states"]])
        # Add witnesses; the raw trajectory was already preserved above.
        np.savez_compressed(output/(spec["case_id"]+".npz"),**arrays)
        record.update(arrays_sha256=digest(output/(spec["case_id"]+".npz")),
            trajectory_complete=bool(trajectory["complete"]),final_time=trajectory["final_time"],
            source_diagnostics=source,initial_preparation=preparation,
            accepted_steps=len(arrays["internal_times"])-1,
            rejected_attempts=int(np.count_nonzero(~arrays.get("attempt__accepted",np.array([],dtype=bool)))),
            topology_changes=trajectory["topology_changes"],cap_or_symmetry_projection=trajectory["cap_or_symmetry_projection"])
        if record["trajectory_complete"]:
            record["audit"]=audit_path(arrays,config,spec,model)
        if trajectory["topology_changes"]!=0 or trajectory["cap_or_symmetry_projection"]:
            raise ValueError("Unexpected topology or symmetry operation")
    except Exception as error:
        record["operational_error"]=f"{type(error).__name__}: {error}"
    record["wall_seconds"]=time.monotonic()-started
    write_json(output/(spec["case_id"]+".json"),record)
    return json_value(record)


def aligned_rms(first,second):
    if first.shape!=second.shape:
        raise ValueError("Aligned coordinates require identical topology")
    a,b=first-first.mean(axis=0),second-second.mean(axis=0)
    u,_,vt=np.linalg.svd(a.T@b); correction=np.eye(3);correction[-1,-1]=np.linalg.det(u@vt)
    return float(np.sqrt(np.mean(np.sum((a@(u@correction@vt)-b)**2,axis=1))))


def summarize(output,config,records):
    specs=validate_config(config)
    output=Path(output)
    complete=(len(records)==len(specs)
        and sorted(r["spec"]["case_id"] for r in records)==sorted(s["case_id"] for s in specs)
        and all(r["trajectory_complete"] and r["operational_error"] is None for r in records))
    clock_pairs=[];mesh_pairs=[]
    r0=(3*config["parameters"]["volume"]/(4*math.pi))**(1/3)
    target=young_target(config["parameters"])
    gates=config["gates"]
    for mesh_index in range(3):
        pair=sorted([r for r in records if r["spec"]["mesh_index"]==mesh_index],key=lambda r:r["spec"]["timestep_index"])
        comparison=dict(mesh_index=mesh_index,passed=False)
        if len(pair)==2 and all(r["audit"] is not None for r in pair):
            first,second=[np.load(output/(r["spec"]["case_id"]+".npz")) for r in pair]
            area=max(abs(np.asarray(pair[0]["audit"]["selected_contact_area"])-np.asarray(pair[1]["audit"]["selected_contact_area"])))/target["contact_area"]
            position=max(aligned_rms(a,b) for a,b in zip(first["states"],second["states"]))/r0
            loss=_relative(*(r["audit"]["late_budget"]["loss"] for r in pair))
            budget=_relative(*(r["audit"]["late_budget"]["integral"] for r in pair))
            ratio=pair[0]["audit"]["metrics"]["mean_actual_step"]/pair[1]["audit"]["metrics"]["mean_actual_step"]
            checks=dict(area=area<=gates["dt_area_relative"],position=position<=gates["dt_vertex_rms_scaled"],
                late_loss=loss<=gates["dt_late_loss_relative"],late_dissipation=budget<=gates["dt_late_dissipation_relative"],
                actual_clock=ratio>=gates["actual_step_mean_ratio_min"],
                initial_exact=bool(np.array_equal(first["states"][0],second["states"][0])),
                topology_exact=all(np.array_equal(first[k],second[k]) for k in ("cell0_faces","cell1_faces","interface_faces")))
            comparison.update(area_relative=float(area),vertex_rms_scaled=float(position),
                late_loss_relative=loss,late_dissipation_relative=budget,actual_step_mean_ratio=ratio,
                checks=checks,passed=bool(all(checks.values())))
        clock_pairs.append(comparison)
    fine=sorted([r for r in records if r["spec"]["timestep_index"]==1],key=lambda r:r["spec"]["mesh_index"])
    for coarse,finer in zip(fine,fine[1:]):
        comparison=dict(mesh_indices=[coarse["spec"]["mesh_index"],finer["spec"]["mesh_index"]],passed=False)
        if coarse["audit"] is not None and finer["audit"] is not None:
            ca,fa=coarse["audit"],finer["audit"]
            area=abs(ca["selected_contact_area"][-1]-fa["selected_contact_area"][-1])/target["contact_area"]
            angle=abs(ca["sphere_fits"][-1]["mean_angle"]-fa["sphere_fits"][-1]["mean_angle"])
            monotonic=all(fa["metrics"][key]<=ca["metrics"][key]+gates["analytic_error_monotonic_slack"] for key in
                ("final_area_relative","fitted_young_angle_absolute","sphere_fit_rms_scaled"))
            checks=dict(area=area<=gates["mesh_area_relative"],angle=angle<=gates["mesh_fitted_angle_absolute"],
                analytic_errors_decrease=monotonic)
            comparison.update(area_relative=area,fitted_angle_absolute=angle,checks=checks,passed=bool(all(checks.values())))
        mesh_pairs.append(comparison)
    source_pass=bool(complete and all(r["audit"]["passed"] for r in records) and
        all(c["passed"] for c in clock_pairs+mesh_pairs))
    return dict(complete=bool(complete),cases=records,timestep_checks=clock_pairs,mesh_checks=mesh_pairs,
        source_checks_passed=source_pass,independent_audit_required=True,
        numerical_3d_fixed_topology_qualified=False,old_pilot_qualification_unchanged=True,
        contact_topology_qualified=False,developmental_integration_qualified=False,
        scope=config["scope"])


def freeze(config,output):
    validate_config(config)
    output=Path(output)
    if output.exists() and any(output.iterdir()):
        raise FileExistsError("Freeze requires a fresh study folder")
    output.mkdir(parents=True,exist_ok=True)
    source=output/"source"
    sources={}
    for name in config["sources"]:
        src=ROOT/name;dst=source/name;dst.parent.mkdir(parents=True,exist_ok=True)
        shutil.copy2(src,dst);sources[name]=digest(dst)
    design_digest=None
    if config.get("design_path"):
        design=Path(config["design_path"])
        destination=source/"registered_design.md"
        destination.parent.mkdir(parents=True,exist_ok=True)
        if design.resolve()!=destination.resolve():
            shutil.copy2(design,destination)
        design_digest=digest(destination)
    frozen=dict(config)
    model_name="embryo/"+{"reference":"vertex_doublet.py","numba":"vertex_mechanics_fast.py","budgeted":"vertex_mechanics_budgeted.py"}[config.get("backend","reference")]
    frozen.update(mechanics_source=str(source/model_name),
        initializer_source=str(source/"embryo/contact_dynamics.py"),
        observables_source=str(source/"embryo/mesh_observables.py"))
    write_json(output/"frozen_config.json",frozen)
    protocol=dict(config=frozen,source_sha256=sources,design_sha256=design_digest,case_specs=validate_config(config),
        registered_before_execution=True)
    write_json(output/"protocol.json",protocol)
    return frozen


def verify_sources(output):
    output=Path(output)
    protocol=json.loads((output/"protocol.json").read_text())
    for name,expected in protocol["source_sha256"].items():
        if digest(output/"source"/name)!=expected:
            raise ValueError(f"Frozen qualification source changed: {name}")
    if protocol.get("design_sha256") is not None and digest(output/"source/registered_design.md")!=protocol["design_sha256"]:
        raise ValueError("Frozen qualification design changed")
    config=json.loads((output/"frozen_config.json").read_text())
    if config!=protocol["config"]:
        raise ValueError("Frozen configuration changed")
    validate_config(config)
    return config


def run(output,workers=3):
    if not isinstance(workers,int) or isinstance(workers,bool) or not 1<=workers<=3:
        raise ValueError("At most three CPU workers are allowed")
    config=verify_sources(output)
    specs=validate_config(config)
    cases=Path(output)/"analysis/cases";cases.mkdir(parents=True,exist_ok=True)
    if any(cases.iterdir()):
        raise FileExistsError("A frozen production panel cannot be retried or overwritten")
    # Atomic creation prevents two invocations racing while cases is empty.
    marker=Path(output)/"analysis/started.json"
    with marker.open("x") as stream:
        json.dump(dict(production_started=True,workers=workers),stream)
        stream.write("\n")
    started=time.monotonic();records=[]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futures={pool.submit(execute_case,cases,config,spec):spec for spec in specs}
        for future in as_completed(futures):
            records.append(future.result())
            write_json(Path(output)/"analysis/progress.json",dict(completed=len(records),total=len(specs),
                wall_seconds=time.monotonic()-started,last_case=records[-1]["spec"]["case_id"]))
    verify_sources(output)
    records.sort(key=lambda r:(r["spec"]["mesh_index"],r["spec"]["timestep_index"]))
    review=summarize(cases,config,records);review["wall_seconds"]=time.monotonic()-started
    write_json(Path(output)/"analysis/review.json",review)
    return review


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",required=True,type=Path)
    parser.add_argument("--config",type=Path)
    parser.add_argument("--freeze",action="store_true")
    parser.add_argument("--workers",type=int,default=3)
    args=parser.parse_args()
    if args.freeze:
        config=json.loads(args.config.read_text()) if args.config else default_config()
        validate_config(config);freeze(config,args.output)
        print(json.dumps(dict(frozen=True,output=str(args.output),paths=6)))
    else:
        review=run(args.output,args.workers)
        print(json.dumps(dict(complete=review["complete"],source_checks_passed=review["source_checks_passed"],
            independent_audit_required=True,wall_seconds=review["wall_seconds"])))


if __name__=="__main__":
    main()
