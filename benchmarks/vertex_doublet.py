"""One bounded, source-pinned test of bonded three-dimensional vertex mechanics.

This runner qualifies a small mesh solver against doublet volume, energy and
Young-balance identities. It does not fit experimental data, change topology,
or promote the model into developmental simulations.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys
import time

import numpy as np
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def utcnow():
    return datetime.now(timezone.utc).isoformat()


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, value):
    path = Path(path)
    temporary = path.with_suffix(path.suffix+".tmp")
    temporary.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False)+"\n")
    temporary.replace(path)


def candidate_module():
    """Load the isolated mechanics module without production package imports."""
    name = "_vertex_doublet_candidate"
    fingerprint = sha256(ROOT/"embryo/vertex_doublet.py")
    if name not in sys.modules or getattr(sys.modules[name], "_source_sha256", None) != fingerprint:
        spec = importlib.util.spec_from_file_location(name, ROOT/"embryo/vertex_doublet.py")
        module = importlib.util.module_from_spec(spec)
        sys.modules[name] = module
        spec.loader.exec_module(module)
        module._source_sha256 = fingerprint
    return sys.modules[name]


def independent_young_target(volume, gamma_medium, gamma_contact):
    """Continuum comparison target, never supplied to the mechanics solver."""
    alpha = float(gamma_contact)/(2*float(gamma_medium))
    if not 0 < alpha < 1:
        raise ValueError("Finite doublet comparison requires 0 < gamma_contact/(2 gamma_medium) < 1")
    radius = (3*float(volume)/(math.pi*(2+3*alpha-alpha**3)))**(1/3)
    return dict(alpha=alpha, R=radius, a=radius*math.sqrt(1-alpha*alpha),
                h=radius*(1+alpha), external_angle=2*math.acos(alpha),
                contact_area=math.pi*radius*radius*(1-alpha*alpha))


def triangle_data(vertices, faces):
    triangles = np.asarray(vertices, dtype=float)[np.asarray(faces, dtype=int)]
    crosses = np.cross(triangles[:, 1]-triangles[:, 0], triangles[:, 2]-triangles[:, 0])
    sizes = np.linalg.norm(crosses, axis=1)
    if np.any(sizes <= 0):
        raise ValueError("A zero-area triangle has no normal or contact angle")
    return triangles, sizes/2, crosses/sizes[:, None]


def closed_mesh_statistics(vertices, faces):
    vertices, faces = np.asarray(vertices), np.asarray(faces, dtype=int)
    triangles, areas, normals = triangle_data(vertices, faces)
    volume = float(np.einsum("ij,ij->i", triangles[:, 0], np.cross(triangles[:, 1], triangles[:, 2])).sum()/6)
    edges = np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
    _, inverse, counts = np.unique(np.sort(edges, axis=1), axis=0, return_inverse=True, return_counts=True)
    signed_edges = np.bincount(inverse, weights=np.where(edges[:, 0] < edges[:, 1], 1, -1))
    euler = len(np.unique(faces))-len(counts)+len(faces)
    area = float(areas.sum())
    area_vector_error = float(np.linalg.norm((areas[:, None]*normals).sum(axis=0))/max(1., area))
    return dict(area=area, signed_volume=volume, minimum_triangle_area=float(areas.min()),
        euler_characteristic=int(euler), area_vector_relative=area_vector_error,
        closed_oriented=bool(np.all(counts == 2) and np.all(signed_edges == 0) and euler == 2))


def surface_readout(vertices, cell_faces, interface_faces, gamma_medium, gamma_contact):
    """Independent area/volume energy readout of the saved bonded mesh."""
    cells = [closed_mesh_statistics(vertices, faces) for faces in cell_faces]
    _, areas, _ = triangle_data(vertices, interface_faces)
    interface_area = float(areas.sum())
    free_area = sum(cell["area"] for cell in cells)-2*interface_area
    energy = float(gamma_medium)*free_area+float(gamma_contact)*interface_area
    return dict(cells=cells, volumes=[c["signed_volume"] for c in cells],
                interface_area=interface_area, equivalent_a=math.sqrt(interface_area/math.pi),
                free_area=free_area, energy=energy)


def contact_angle_readout(vertices, cell_faces, interface_faces):
    """Edge-weighted angle between free surfaces across the shared rim.

    A local interface face is oriented out of cell zero. Its opposite is the
    cell-one interface normal. The sum of their angles with the adjacent free
    faces is the external compaction angle; no tension enters this readout.
    """
    vertices = np.asarray(vertices, dtype=float)
    interface_faces = np.asarray(interface_faces, dtype=int)
    _, _, interface_normals = triangle_data(vertices, interface_faces)
    interface_edges = {}
    interface_keys = {tuple(sorted(f)) for f in interface_faces.tolist()}
    for fi, face in enumerate(interface_faces):
        for i, j in ((face[0], face[1]), (face[1], face[2]), (face[2], face[0])):
            interface_edges.setdefault(tuple(sorted((int(i), int(j)))), []).append(fi)
    rim = {edge: matches[0] for edge, matches in interface_edges.items() if len(matches) == 1}
    free_edge_normals = []
    for faces in cell_faces:
        _, _, normals = triangle_data(vertices, faces)
        lookup = {}
        for fi, face in enumerate(np.asarray(faces, dtype=int)):
            if tuple(sorted(face.tolist())) in interface_keys:
                continue
            for i, j in ((face[0], face[1]), (face[1], face[2]), (face[2], face[0])):
                edge = tuple(sorted((int(i), int(j))))
                if edge in rim:
                    lookup.setdefault(edge, []).append(normals[fi])
        free_edge_normals.append(lookup)
    angles, weights = [], []
    for edge, face_index in rim.items():
        normals = [lookup.get(edge, []) for lookup in free_edge_normals]
        if not all(len(n) == 1 for n in normals):
            raise ValueError("Each rim edge requires exactly one free triangle per cell")
        n_interface = interface_normals[face_index]
        cosines = [float(normals[0][0]@n_interface), float(normals[1][0]@(-n_interface))]
        angles.append(sum(math.acos(float(np.clip(c, -1, 1))) for c in cosines))
        weights.append(float(np.linalg.norm(vertices[edge[0]]-vertices[edge[1]])))
    if not angles or min(weights) <= 0:
        raise ValueError("A positive-length shared rim is required")
    angles, weights = np.asarray(angles), np.asarray(weights)
    mean = float(weights@angles/weights.sum())
    return dict(mean=mean, minimum=float(angles.min()), maximum=float(angles.max()),
                weighted_std=float(np.sqrt(weights@((angles-mean)**2)/weights.sum())),
                rim_edges=len(angles))


VERTEX_GATES = {
    "volume_relative", "energy_step_relative", "final_area_relative", "fitted_young_angle_absolute",
    "sphere_fit_rms_scaled", "interface_planarity_rms_scaled", "final_rim_axis_ratio",
    "initial_distorted_rim_axis_ratio_min", "initial_distorted_planarity_rms_scaled_min",
    "terminal_rms_velocity_scaled", "late_energy_span_relative", "mesh_area_relative",
    "mesh_fitted_angle_absolute", "dt_area_relative", "dt_vertex_rms_scaled",
    "actual_step_mean_ratio_min", "gram_condition_max", "projected_volume_rate_absolute",
    "intersection_length_scaled", "intersection_area_scaled"}


def fixture_specs(config):
    """Enumerate and validate the complete fixed preparation/mesh/dt panel."""
    if config.get("kind") != "vertex_doublet":
        raise ValueError("This runner accepts only the vertex_doublet protocol")
    p = config["parameters"]
    if set(p) != {"volume", "gamma_contact", "mobility", "perturbation_epsilon", "interface_bump"} or not all(
            math.isfinite(float(v)) and float(v) > 0 for v in p.values()):
        raise ValueError("Vertex parameters must be the five positive finite registered inputs")
    if config["preparations"] != ["control", "distorted"]:
        raise ValueError("Exactly the control and distorted preparations are required")
    if len(config["mesh_levels"]) != 2 or any(set(m) != {"polar", "azimuth"} or any(
            isinstance(v, bool) or not isinstance(v, int) or v < 3 for v in m.values()) for m in config["mesh_levels"]):
        raise ValueError("Exactly two valid polar/azimuth mesh levels are required")
    if config["mesh_levels"][0] == config["mesh_levels"][1]:
        raise ValueError("Repeated mesh levels cannot qualify refinement")
    if len(config["timesteps"]) != 2 or len(set(config["timesteps"])) != 2 or not all(
            math.isfinite(float(dt)) and float(dt) > 0 for dt in config["timesteps"]):
        raise ValueError("Exactly two distinct positive finite timestep caps are required")
    duration, interval = float(config["duration"]), float(config["sample_interval"])
    if not all(math.isfinite(v) and v > 0 for v in (duration, interval)) or not math.isclose(duration/interval, round(duration/interval)):
        raise ValueError("Duration must contain an integer number of positive sample intervals")
    if not isinstance(config["maximum_steps"], int) or config["maximum_steps"] < math.ceil(duration/min(config["timesteps"])):
        raise ValueError("The explicit maximum accepted-step budget is too small")
    if set(config["gates"]) != VERTEX_GATES:
        raise ValueError("All registered numerical and independent-audit gates are required")
    for value in config["gates"].values():
        values = value if isinstance(value, list) else [value]
        if isinstance(value, list) and len(value) != 2 or not all(math.isfinite(float(v)) and float(v) > 0 for v in values):
            raise ValueError("All gates must be positive, finite and specify both mesh levels where needed")
    cases = config["cases"]
    if len({str(c["id"]) for c in cases}) != len(cases) or any(
            not str(c["id"]) or "/" in str(c["id"]) for c in cases):
        raise ValueError("Cases need unique safe identifiers")
    specs = []
    for case_index, case in enumerate(cases):
        if set(case) != {"id", "gamma_medium", "initial_a"} or not all(
                math.isfinite(float(case[k])) and float(case[k]) > 0 for k in ("gamma_medium", "initial_a")):
            raise ValueError("Cases require only an ID and positive initial radius/free tension")
        independent_young_target(p["volume"], case["gamma_medium"], p["gamma_contact"])
        for mesh_index, mesh in enumerate(config["mesh_levels"]):
            for preparation in config["preparations"]:
                for timestep_index, dt in enumerate(config["timesteps"]):
                    specs.append(dict(case_id=f"{case['id']}-{preparation}-mesh{mesh_index}-dt{timestep_index}",
                        physical_id=str(case["id"]), preparation=preparation, case_index=case_index, mesh_index=mesh_index,
                        timestep_index=timestep_index, dt=float(dt), mesh=mesh,
                        gamma_medium=float(case["gamma_medium"]), initial_a=float(case["initial_a"])))
    budget = dict(paths=len(specs), developmental_histories=0, experimental_datasets=0,
                  parameter_fits=0, extra_reference_trajectories=0)
    if not specs or config["budget"] != budget:
        raise ValueError("The literal execution budget must exactly match the bounded panel")
    expected_sources = {"embryo/vertex_doublet.py", "embryo/contact_dynamics.py", "benchmarks/vertex_doublet.py",
                        "tests/test_vertex_doublet.py", "tests/test_vertex_doublet_workflow.py"}
    if set(config["sources"]) != expected_sources or len(config["sources"]) != len(expected_sources):
        raise ValueError("The exact five model/initializer/runner/test sources must be declared")
    return specs


def source_paths(config_path, config):
    return [Path(__file__).resolve(), ROOT/"embryo/vertex_doublet.py",
            ROOT/"embryo/contact_dynamics.py", ROOT/"tests/test_vertex_doublet.py",
            ROOT/"tests/test_vertex_doublet_workflow.py", Path(config_path).resolve(),
            Path(config["design_path"]).resolve()]


def prepare(output, config_path):
    """Pin the design and implementation without importing or running a solver."""
    output, config_path = Path(output), Path(config_path).resolve()
    config = json.loads(config_path.read_text())
    specs = fixture_specs(config)
    pins = [dict(path=str(path), sha256=sha256(path)) for path in source_paths(config_path, config)]
    output.mkdir(parents=True, exist_ok=False)
    manifest = dict(created_utc=utcnow(), config_path=str(config_path), config=config,
        fixtures=specs, pins=pins, developmental_promotion_allowed=False)
    write_json(output/"protocol.json", manifest)
    write_json(output/"progress.json", dict(state="prepared", completed=0, total=len(specs), updated_utc=utcnow()))
    return manifest


def validate_pins(output):
    manifest = json.loads((Path(output)/"protocol.json").read_text())
    config, config_path = manifest["config"], Path(manifest["config_path"])
    expected = {str(path) for path in source_paths(config_path, config)}
    if {pin["path"] for pin in manifest["pins"]} != expected:
        raise ValueError("Frozen source manifest is incomplete or changed")
    for pin in manifest["pins"]:
        if sha256(pin["path"]) != pin["sha256"]:
            raise ValueError(f"Frozen source changed: {pin['path']}")
    if config != json.loads(config_path.read_text()) or manifest["fixtures"] != fixture_specs(config):
        raise ValueError("Frozen configuration or canonical fixtures changed")
    return manifest


def interface_shape_readout(vertices, interface_faces):
    """Rotation-independent anisotropy and planarity of the shared rim."""
    vertices = np.asarray(vertices)
    faces = np.asarray(interface_faces, dtype=int)
    edges = np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
    unique, counts = np.unique(np.sort(edges, axis=1), axis=0, return_counts=True)
    rim_indices = np.unique(unique[counts == 1])
    points = vertices[rim_indices]
    centered = points-points.mean(axis=0)
    _, singular, basis = np.linalg.svd(centered, full_matrices=False)
    if len(singular) != 3 or singular[1] <= 0:
        raise ValueError("Interface rim must span a two-dimensional surface")
    interface_points = vertices[np.unique(faces)]
    interface_centered = interface_points-interface_points.mean(axis=0)
    _, _, interface_basis = np.linalg.svd(interface_centered, full_matrices=False)
    plane_residuals = interface_centered@interface_basis[-1]
    return dict(anisotropy=float(singular[0]/singular[1]-1),
        axis_ratio=float(singular[0]/singular[1]),
        planarity=float(singular[2]/singular[1]),
        plane_rms=float(np.sqrt(np.mean(plane_residuals**2))),
        plane_maximum=float(max(abs(plane_residuals))), rim_vertices=int(len(rim_indices)))


def _cap_module():
    name = "_vertex_doublet_cap_initializer"
    path = ROOT/"embryo/contact_dynamics.py"
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def make_candidate(config, spec):
    """An analytic seed only; all subsequent mechanics uses free 3D vertices."""
    p, level = config["parameters"], spec["mesh"]
    cap = _cap_module().CapDoublet(volume=p["volume"], gamma_medium=spec["gamma_medium"],
        gamma_contact=p["gamma_contact"], mobility=p["mobility"])
    mesh = cap.closed_meshes(spec["initial_a"], polar_rings=level["polar"], azimuth_segments=level["azimuth"])
    model = candidate_module().VertexDoublet.from_cap_mesh(mesh, target_volume=p["volume"],
        gamma_medium=spec["gamma_medium"], gamma_contact=p["gamma_contact"], mobility=p["mobility"],
        **config.get("solver", {}))
    initial = np.asarray(model.initial_vertices).copy()
    preparation = dict(kind=spec["preparation"], newton_iterations=0,
                       newton_backtracks=0, correction_norm=0.)
    if spec["preparation"] == "distorted":
        initial, preparation = model.perturb_vertices(epsilon=p["perturbation_epsilon"],
                                                      interface_bump=p["interface_bump"])
        preparation["kind"] = "distorted"
    elif spec["preparation"] != "control":
        raise ValueError("Unknown vertex preparation")
    return model, initial, preparation


def _level_gate(config, key, mesh_index):
    value = config["gates"][key]
    return float(value[mesh_index] if isinstance(value, list) else value)


def audit_saved_path(arrays, config, spec):
    """Read geometry directly from saved vertices, independently of model API."""
    p, gates = config["parameters"], config["gates"]
    r0 = (3*p["volume"]/(4*math.pi))**(1/3)
    vertices = arrays["states"]
    faces = [arrays["cell0_faces"], arrays["cell1_faces"]]
    interface = arrays["interface_faces"]
    readings = [surface_readout(v, faces, interface, spec["gamma_medium"], p["gamma_contact"])
                for v in vertices]
    volumes = np.asarray([r["volumes"] for r in readings])
    energies = np.asarray([r["energy"] for r in readings])
    area = np.asarray([r["interface_area"] for r in readings])
    target = independent_young_target(p["volume"], spec["gamma_medium"], p["gamma_contact"])
    angle = contact_angle_readout(vertices[-1], faces, interface)
    sphere_fit = sphere_fit_readout(vertices[-1], faces, interface)
    shapes = [interface_shape_readout(v, interface) for v in (vertices[0], vertices[-1])]
    expected_times = np.linspace(0, config["duration"], round(config["duration"]/config["sample_interval"])+1)
    internal_t = arrays["internal_times"]
    accepted_dt = arrays["diag__accepted_dt"]
    internal_energy = np.r_[arrays["diag__energy_before"][0], arrays["diag__energy_after"]]
    accepted_volume = np.column_stack([arrays["diag__volume0"], arrays["diag__volume1"]])
    late = internal_t >= max(0., config["duration"]-10.)
    metrics = dict(volume_relative=float(max(np.max(abs(volumes/p["volume"]-1)),
                                                np.max(abs(accepted_volume/p["volume"]-1)))),
        energy_step_relative=float(max(0., np.max(np.diff(internal_energy))))/energies[0],
        final_area_relative=abs(float(area[-1])/target["contact_area"]-1),
        fitted_young_angle_absolute=abs(sphere_fit["mean_angle"]-target["external_angle"]),
        sphere_fit_rms_scaled=sphere_fit["maximum_rms"]/r0,
        interface_planarity_rms_scaled=shapes[-1]["plane_rms"]/r0,
        final_rim_axis_ratio=shapes[-1]["axis_ratio"],
        initial_distorted_rim_axis_ratio_min=shapes[0]["axis_ratio"],
        initial_distorted_planarity_rms_scaled_min=shapes[0]["plane_rms"]/r0,
        terminal_rms_velocity_scaled=float(np.sqrt(np.sum(arrays["final_masses"][:, None]*arrays["final_velocity"]**2)/
            np.sum(arrays["final_masses"])))/(p["mobility"]*spec["gamma_medium"]/r0),
        late_energy_span_relative=float(np.ptp(internal_energy[late]))/energies[0],
        gram_condition_max=float(max(np.max(arrays["diag__gram_condition"]),
            arrays["initial_gram_condition"], arrays["final_gram_condition"])),
        projected_volume_rate_absolute=float(max(np.max(arrays["diag__maximum_volume_rate"]),
            arrays["initial_maximum_volume_rate"], arrays["final_maximum_volume_rate"])),
        mean_actual_step=float(np.mean(accepted_dt)),
        selected_energy_diagnostic_relative=float(np.max(abs(energies-internal_energy[arrays["sample_indices"]])))/energies[0],
        direct_facet_young_angle_absolute=abs(angle["mean"]-target["external_angle"]),
        minimum_selected_triangle_area=min(c["minimum_triangle_area"] for r in readings for c in r["cells"]))
    finite = all(np.all(np.isfinite(a)) for a in arrays.values() if np.issubdtype(a.dtype, np.number))
    checks = dict(finite=bool(finite),
        common_clocks=bool(np.array_equal(arrays["times"], expected_times)),
        final_exact=bool(np.array_equal(vertices[-1], arrays["final_vertices"])),
        initial_exact=bool(np.array_equal(vertices[0], arrays["initial_vertices"])),
        closed_oriented=all(c["closed_oriented"] and c["signed_volume"] > 0 for r in readings for c in r["cells"]),
        time_coverage=bool(internal_t[0] == 0 and internal_t[-1] == config["duration"] and np.all(np.diff(internal_t) > 0)),
        accepted_clocks=bool(len(accepted_dt) == len(internal_t)-1 and
            np.max(abs(np.diff(internal_t)-accepted_dt)) <= 1e-12*max(1., config["duration"]) and
            np.max(accepted_dt) <= spec["dt"]*(1+1e-12)),
        sample_indices=bool(np.array_equal(internal_t[arrays["sample_indices"]], arrays["times"])),
        no_shape_clipping=bool(np.all(arrays["diag__radius_or_shape_clipping_count"] == 0)),
        selected_energy=bool(metrics["selected_energy_diagnostic_relative"] <= 1e-12))
    for key in ("volume_relative", "energy_step_relative", "final_area_relative", "fitted_young_angle_absolute",
                "sphere_fit_rms_scaled", "interface_planarity_rms_scaled", "final_rim_axis_ratio",
                "terminal_rms_velocity_scaled", "late_energy_span_relative",
                "gram_condition_max", "projected_volume_rate_absolute"):
        checks[key] = bool(metrics[key] <= _level_gate(config, key, spec["mesh_index"]))
    for key in ("initial_distorted_rim_axis_ratio_min", "initial_distorted_planarity_rms_scaled_min"):
        checks[key] = bool(spec["preparation"] != "distorted" or metrics[key] >= float(gates[key]))
    return dict(passed=all(checks.values()), metrics=metrics, checks=checks, target=target,
        final_angle=angle, final_sphere_fit=sphere_fit, interface_shapes=shapes,
        selected_energy=energies.tolist(), selected_contact_area=area.tolist())


def sphere_fit_readout(vertices, cell_faces, interface_faces):
    """Fit each free surface to a geometric sphere, without a Young target.

    This is an observation map only. Neither the fitted sphere nor its normal
    is supplied to the vertex forces, constraints, or integration.
    """
    vertices = np.asarray(vertices, dtype=float)
    interface_keys = {tuple(sorted(f)) for f in np.asarray(interface_faces).tolist()}
    fits = []
    for faces in cell_faces:
        free_faces = [f for f in np.asarray(faces) if tuple(sorted(f.tolist())) not in interface_keys]
        points = vertices[np.unique(free_faces)]
        matrix = np.column_stack([2*points, np.ones(len(points))])
        algebraic = np.linalg.lstsq(matrix, np.sum(points*points, axis=1), rcond=None)[0]
        radius = math.sqrt(float(algebraic[:3]@algebraic[:3]+algebraic[3]))
        initial = np.r_[algebraic[:3], radius]
        fit = least_squares(lambda q: np.linalg.norm(points-q[:3], axis=1)-q[3], initial,
            bounds=([-np.inf, -np.inf, -np.inf, 1e-15], [np.inf]*4),
            xtol=1e-12, ftol=1e-12, gtol=1e-12, max_nfev=100)
        if not fit.success or not np.all(np.isfinite(fit.x)):
            raise RuntimeError("Geometric free-surface sphere fit failed")
        fits.append(dict(center=fit.x[:3].tolist(), R=float(fit.x[3]),
            rms=float(np.sqrt(np.mean(fit.fun**2))), maximum_residual=float(max(abs(fit.fun))),
            vertices=int(len(points)), nfev=int(fit.nfev)))
    interface = np.asarray(interface_faces, dtype=int)
    edges = np.concatenate([interface[:, [0, 1]], interface[:, [1, 2]], interface[:, [2, 0]]])
    unique, counts = np.unique(np.sort(edges, axis=1), axis=0, return_counts=True)
    rim = unique[counts == 1]
    rim_vertices = np.unique(rim)
    points = vertices[rim_vertices]
    normals = [points-np.asarray(fit["center"]) for fit in fits]
    normals = [n/np.linalg.norm(n, axis=1)[:, None] for n in normals]
    angles = np.arccos(np.clip(-np.sum(normals[0]*normals[1], axis=1), -1, 1))
    edge_lengths = np.linalg.norm(vertices[rim[:, 0]]-vertices[rim[:, 1]], axis=1)
    weights_by_vertex = np.zeros(len(vertices))
    np.add.at(weights_by_vertex, rim[:, 0], edge_lengths/2)
    np.add.at(weights_by_vertex, rim[:, 1], edge_lengths/2)
    weights = weights_by_vertex[rim_vertices]

    return dict(cells=fits, mean_angle=float(weights@angles/weights.sum()),
                minimum_angle=float(angles.min()), maximum_angle=float(angles.max()),
                maximum_rms=max(f["rms"] for f in fits))


def _json_value(value):
    if isinstance(value, dict):
        return {key: _json_value(item) for key, item in value.items()}
    if isinstance(value, (np.ndarray, np.generic)):
        return value.tolist()
    return value


def execute_case(output, config, spec):
    """Execute one registered path once and preserve its exact final mesh."""
    output = Path(output)
    if any((output/(spec["case_id"]+suffix)).exists() for suffix in (".npz", ".json")):
        raise FileExistsError("A registered vertex path cannot be executed twice")
    started = time.monotonic()
    record = dict(spec=spec, operational_error=None, audit=None)
    try:
        model, initial, preparation = make_candidate(config, spec)
        try:
            trajectory = model.integrate(duration=config["duration"], dt=spec["dt"],
                initial_vertices=initial, sample_interval=config["sample_interval"],
                maximum_steps=config["maximum_steps"])
        except Exception as error:
            if not hasattr(error, "partial_result"):
                raise
            trajectory = error.partial_result
            record["operational_error"] = f"{type(error).__name__}: {error}"
        record["trajectory_complete"] = bool(trajectory.get("complete", True))
        record["final_time"] = float(trajectory.get("final_time", trajectory["internal_times"][-1]))
        arrays = {key: np.asarray(trajectory[key]) for key in
            ("times", "states", "internal_times", "sample_indices", "final_vertices")}
        arrays.update(initial_vertices=initial, cell0_faces=model.cell_faces[0], cell1_faces=model.cell_faces[1],
            free0_faces=model.free_faces[0], free1_faces=model.free_faces[1], interface_faces=model.interface_faces)
        for name, values in trajectory["diagnostics"].items():
            arrays[f"diag__{name}"] = np.asarray(values)
        for name, values in trajectory["attempt_diagnostics"].items():
            arrays[f"attempt__{name}"] = np.asarray(values)
        source_diagnostics = {}
        for name, vertices in (("initial", initial), ("final", trajectory["final_vertices"])):
            energy, gradient = model.energy_gradient(vertices)
            volumes, volume_gradients = model.volumes_and_gradients(vertices)
            velocity, diagnostics = model.velocity(vertices)
            arrays[f"{name}_energy_gradient"] = gradient
            arrays[f"{name}_volume_gradients"] = volume_gradients
            arrays[f"{name}_masses"] = model.metric_weights(vertices)
            arrays[f"{name}_velocity"] = velocity
            source_diagnostics[name] = dict(diagnostics)
            arrays[f"{name}_gram_condition"] = np.array(diagnostics["gram_condition"])
            arrays[f"{name}_maximum_volume_rate"] = np.array(diagnostics["maximum_volume_rate"])
        np.savez_compressed(output/(spec["case_id"]+".npz"), **arrays)
        record["arrays_sha256"] = sha256(output/(spec["case_id"]+".npz"))
        if record["operational_error"] is None:
            record["audit"] = audit_saved_path(arrays, config, spec)
        record.update(initial_preparation=_json_value(preparation),
            source_diagnostics=_json_value(source_diagnostics),
            arrays_sha256=sha256(output/(spec["case_id"]+".npz")),
            accepted_steps=len(arrays["internal_times"])-1,
            rejected_attempts=int(np.count_nonzero(~arrays["attempt__accepted"])),
            topology_changes=trajectory["topology_changes"],
            cap_or_symmetry_projection=trajectory["cap_or_symmetry_projection"],
            self_intersection_checked=trajectory["self_intersection_checked"])
    except Exception as error:
        record["operational_error"] = f"{type(error).__name__}: {error}"
    record["wall_seconds"] = time.monotonic()-started
    write_json(output/(spec["case_id"]+".json"), record)
    return record


def aligned_vertex_rms(first, second):
    first, second = np.asarray(first), np.asarray(second)
    if first.shape != second.shape:
        raise ValueError("Timestep comparison requires the same vertex topology")
    a, b = first-first.mean(axis=0), second-second.mean(axis=0)
    u, _, vt = np.linalg.svd(a.T@b)
    correction = np.eye(3)
    correction[-1, -1] = np.linalg.det(u@vt)
    rotation = u@correction@vt
    return float(np.sqrt(np.mean(np.sum((a@rotation-b)**2, axis=1))))


def summarize(output, config, records):
    """Compare only the fixed meshes and dt caps; failures stay visible."""
    output = Path(output)
    expected = fixture_specs(config)
    complete = len(records) == len(expected) and {r["spec"]["case_id"] for r in records} == {s["case_id"] for s in expected}
    dt_checks, mesh_checks = [], []
    r0 = (3*config["parameters"]["volume"]/(4*math.pi))**(1/3)
    gates = config["gates"]
    for case in config["cases"]:
        for preparation in config["preparations"]:
            for mesh_index in range(len(config["mesh_levels"])):
                group = sorted([r for r in records if r["spec"]["physical_id"] == case["id"]
                    and r["spec"]["preparation"] == preparation and r["spec"]["mesh_index"] == mesh_index],
                    key=lambda r: -r["spec"]["dt"])
                comparison = dict(physical_id=case["id"], preparation=preparation, mesh_index=mesh_index, passed=False)
                if len(group) == 2 and all(r["audit"] is not None for r in group):
                    coarse, fine = group
                    areas0 = np.asarray(coarse["audit"]["selected_contact_area"])
                    areas1 = np.asarray(fine["audit"]["selected_contact_area"])
                    with np.load(output/(coarse["spec"]["case_id"]+".npz")) as a, np.load(output/(fine["spec"]["case_id"]+".npz")) as b:
                        if not np.array_equal(a["times"], b["times"]):
                            raise ValueError("Timestep trajectories must share the registered observation clocks")
                        rms = max(aligned_vertex_rms(first, second) for first, second in zip(a["states"], b["states"]))/r0
                        final_rms = aligned_vertex_rms(a["final_vertices"], b["final_vertices"])/r0
                    area_error = float(np.max(abs(areas0-areas1)))/fine["audit"]["target"]["contact_area"]
                    ratio = coarse["audit"]["metrics"]["mean_actual_step"]/fine["audit"]["metrics"]["mean_actual_step"]
                    comparison.update(area_relative=area_error, vertex_rms_scaled=rms,
                        final_vertex_rms_scaled=final_rms,
                        final_area_relative=abs(float(areas0[-1])/float(areas1[-1])-1),
                        actual_step_mean_ratio=ratio, passed=bool(area_error <= gates["dt_area_relative"] and
                        rms <= gates["dt_vertex_rms_scaled"] and ratio >= gates["actual_step_mean_ratio_min"]))
                dt_checks.append(comparison)
            group = sorted([r for r in records if r["spec"]["physical_id"] == case["id"] and
                r["spec"]["preparation"] == preparation and r["spec"]["dt"] == min(config["timesteps"])],
                key=lambda r: r["spec"]["mesh_index"])
            comparison = dict(physical_id=case["id"], preparation=preparation, passed=False)
            if len(group) == 2 and all(r["audit"] is not None for r in group):
                coarse, fine = group
                area_error = abs(coarse["audit"]["selected_contact_area"][-1]/fine["audit"]["selected_contact_area"][-1]-1)
                angle_error = abs(coarse["audit"]["final_sphere_fit"]["mean_angle"]-fine["audit"]["final_sphere_fit"]["mean_angle"])
                full_area_error = float(np.max(abs(np.asarray(coarse["audit"]["selected_contact_area"])-
                    np.asarray(fine["audit"]["selected_contact_area"]))))/fine["audit"]["target"]["contact_area"]
                comparison.update(area_relative=area_error, full_window_area_relative=full_area_error, fitted_angle_absolute=angle_error,
                    passed=bool(area_error <= gates["mesh_area_relative"] and angle_error <= gates["mesh_fitted_angle_absolute"]))
            mesh_checks.append(comparison)
    cases_passed = all(not r["operational_error"] and r["audit"] and r["audit"]["passed"] for r in records)
    qualified = bool(complete and cases_passed and all(c["passed"] for c in dt_checks+mesh_checks))
    return dict(complete=bool(complete), total=len(records), expected_total=len(expected),
        operational_errors=sum(r["operational_error"] is not None for r in records),
        case_checks=[dict(case_id=r["spec"]["case_id"], operational_error=r["operational_error"], audit=r["audit"]) for r in records],
        timestep_checks=dt_checks, mesh_checks=mesh_checks, numerical_vertex_doublet_passed=qualified,
        vertex_doublet_qualified=False, independent_intersection_audit_required=True,
        intersection_gates={key: gates[key] for key in ("intersection_length_scaled", "intersection_area_scaled")},
        experimental_mechanics_calibrated=False, topology_changes_qualified=False,
        developmental_promotion_allowed=False)


def run(output, workers=1):
    """Execute the registered panel once; no restarts, retries, or extra cases."""
    from concurrent.futures import ProcessPoolExecutor, as_completed
    output = Path(output)
    manifest = validate_pins(output)
    protocol_sha = sha256(output/"protocol.json")
    if any((output/name).exists() for name in ("started.json", "cases", "review.json")):
        raise FileExistsError("Vertex panel is one-shot; existing execution cannot be overwritten or resumed")
    if workers < 1:
        raise ValueError("workers must be positive")
    with (output/"started.json").open("x") as marker:
        json.dump(dict(started_utc=utcnow(), source_protocol_sha256=protocol_sha), marker)
        marker.write("\n")
    cases = output/"cases"
    cases.mkdir()
    started, records = time.monotonic(), []
    config, specs = manifest["config"], manifest["fixtures"]
    def progress(state):
        write_json(output/"progress.json", dict(state=state, completed=len(records), total=len(specs),
            workers=workers, run_wall_seconds=time.monotonic()-started, source_protocol_sha256=protocol_sha,
            operational_errors=sum(r["operational_error"] is not None for r in records), updated_utc=utcnow()))
    progress("running")
    if workers == 1:
        for spec in specs:
            records.append(execute_case(cases, config, spec))
            progress("running")
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            futures = {pool.submit(execute_case, cases, config, spec): spec for spec in specs}
            for future in as_completed(futures):
                records.append(future.result())
                progress("running")
    records.sort(key=lambda r: r["spec"]["case_id"])
    validate_pins(output)
    if sha256(output/"protocol.json") != protocol_sha:
        raise ValueError("Frozen vertex protocol changed during execution")
    review = dict(source_protocol_sha256=protocol_sha, source_pins=manifest["pins"],
        reviewed_utc=utcnow(), summary=summarize(cases, config, records))
    write_json(output/"review.json", review)
    progress("complete")
    return review


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    prepare_parser = sub.add_parser("prepare")
    prepare_parser.add_argument("--config", required=True, type=Path)
    prepare_parser.add_argument("--output", required=True, type=Path)
    run_parser = sub.add_parser("run")
    run_parser.add_argument("--output", required=True, type=Path)
    run_parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.command == "prepare":
        result = prepare(args.output, args.config)
        print(json.dumps(dict(state="prepared", total=len(result["fixtures"]))))
    else:
        result = run(args.output, args.workers)
        print(json.dumps({key: result["summary"][key] for key in ("complete", "numerical_vertex_doublet_passed", "vertex_doublet_qualified", "developmental_promotion_allowed")}))


if __name__ == "__main__":
    main()
