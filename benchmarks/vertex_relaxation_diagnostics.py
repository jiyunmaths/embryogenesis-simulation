"""Saved-data-only diagnosis of energy drift in the frozen vertex pilot.

No trajectory, volume retraction, equilibrium root, or horizon extension is
performed. Chemical and developmental models are untouched. The original
qualification flags remain false even when this diagnostic audit passes.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, value):
    path = Path(path)
    temporary = path.with_suffix(path.suffix+".tmp")
    temporary.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False)+"\n")
    temporary.replace(path)


def utcnow():
    return datetime.now(timezone.utc).isoformat()


def isolated_module(path, name):
    """Load pinned standalone equations, avoiding production package imports."""
    spec = importlib.util.spec_from_file_location(name, Path(path))
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def topology_classes(vertex_count, interface_faces):
    """Disjoint interior/rim classes; the rim is a three-surface junction."""
    faces = np.asarray(interface_faces, dtype=int)
    all_edges = np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
    edges, counts = np.unique(np.sort(all_edges, axis=1), axis=0, return_counts=True)
    if not np.all(np.isin(counts, [1, 2])):
        raise ValueError("The bonded interface must be a manifold patch")
    rim_edges = edges[counts == 1]
    rim = np.unique(rim_edges)
    interface = np.unique(faces)
    interior = np.setdiff1d(interface, rim)
    free = np.setdiff1d(np.arange(vertex_count), interface)
    if not len(rim) or len(np.unique(np.r_[free, interior, rim])) != vertex_count:
        raise ValueError("The topology must partition all vertices")
    return dict(free_interior=free, interface_interior=interior, rim=rim, rim_edges=rim_edges)


def incident_area_vectors(vertices, faces):
    vertices, faces = np.asarray(vertices), np.asarray(faces, dtype=int)
    triangles = vertices[faces]
    area_vectors = np.cross(triangles[:, 1]-triangles[:, 0], triangles[:, 2]-triangles[:, 0])/2
    vectors = np.zeros_like(vertices)
    np.add.at(vectors, faces.ravel(), np.repeat(area_vectors, 3, axis=0))
    return vectors


def dissipation_components(vertices, velocity, masses, free_faces, interface_faces, mobility, classes=None):
    """Positive orthogonal velocity decomposition in the frozen areal metric.

    Tangential motion is a geometric description, not a proof of an artifact.
    No unique surface normal is imposed at the rim junction.
    """
    vertices, velocity, masses = np.asarray(vertices), np.asarray(velocity), np.asarray(masses)
    if velocity.shape != vertices.shape or masses.shape != (len(vertices),) or np.any(masses <= 0) or mobility <= 0:
        raise ValueError("Positive areal masses and a matching finite velocity are required")
    classes = topology_classes(len(vertices), interface_faces) if classes is None else classes
    result = {}
    normals = dict(free_interior=incident_area_vectors(vertices, np.vstack(free_faces)),
                   interface_interior=incident_area_vectors(vertices, interface_faces))
    for category in ("free_interior", "interface_interior"):
        ids = classes[category]
        normal = normals[category][ids]
        lengths = np.linalg.norm(normal, axis=1)
        if np.any(lengths <= 0):
            raise ValueError("An interior node has no nonzero incident area normal")
        normal = normal/lengths[:, None]
        projection = np.sum(velocity[ids]*normal, axis=1)
        tangent = velocity[ids]-projection[:, None]*normal
        result[category+"_normal"] = float(np.sum(masses[ids]*projection**2)/mobility)
        result[category+"_tangent"] = float(np.sum(masses[ids, None]*tangent*tangent)/mobility)
    rim = classes["rim"]
    result["rim_total"] = float(np.sum(masses[rim, None]*velocity[rim]**2)/mobility)
    neighbors = {int(i): [] for i in rim}
    for i, j in classes["rim_edges"]:
        neighbors[int(i)].append(int(j))
        neighbors[int(j)].append(int(i))
    tangents = []
    for node in rim:
        adjacent = neighbors[int(node)]
        if len(adjacent) != 2:
            raise ValueError("A closed junction rim must have two edge neighbors per node")
        directions = vertices[adjacent]-vertices[node]
        directions /= np.linalg.norm(directions, axis=1)[:, None]
        tangent = directions[0]-directions[1]
        norm = np.linalg.norm(tangent)
        if norm <= 0:
            raise ValueError("The local rim tangent is undefined")
        tangents.append(tangent/norm)
    tangents = np.asarray(tangents)
    projection = np.sum(velocity[rim]*tangents, axis=1)
    transverse = velocity[rim]-projection[:, None]*tangents
    result["rim_edge_tangent"] = float(np.sum(masses[rim]*projection**2)/mobility)
    result["rim_transverse"] = float(np.sum(masses[rim, None]*transverse*transverse)/mobility)
    result["total"] = float(np.sum(masses[:, None]*velocity*velocity)/mobility)
    primary = ["free_interior_normal", "free_interior_tangent", "interface_interior_normal",
               "interface_interior_tangent", "rim_total"]
    scale = max(result["total"], np.finfo(float).tiny)
    result["primary_closure_relative"] = abs(sum(result[k] for k in primary)-result["total"])/scale
    result["rim_closure_relative"] = abs(result["rim_edge_tangent"]+result["rim_transverse"]-result["rim_total"])/scale
    return result


def accepted_energy_budget(data, window, final_dissipation=None):
    """Compare actual saved energy loss with the accepted start-rate quadrature."""
    times = np.asarray(data["internal_times"])
    dt = np.asarray(data["diag__accepted_dt"])
    rate = np.asarray(data["diag__dissipation_rate"])
    energy = np.r_[data["diag__energy_before"][0], data["diag__energy_after"]]
    if len(times) != len(dt)+1 or not np.all(np.diff(times) > 0):
        raise ValueError("Accepted clocks and energy arrays do not match")
    if not np.allclose(np.diff(times), dt, rtol=0, atol=1e-12*max(1., times[-1])):
        raise ValueError("Accepted clock differences disagree with stored actual dt")
    lo, hi = map(float, window)
    if lo < times[0] or hi > times[-1] or lo >= hi:
        raise ValueError("The diagnostic window lies outside saved data")
    if not np.any(times == lo) or not np.any(times == hi):
        raise ValueError("Diagnostic window endpoints must be exact saved accepted clocks")
    overlap = np.maximum(0., np.minimum(times[1:], hi)-np.maximum(times[:-1], lo))
    integral = float(overlap@rate)
    actual = float(np.interp(lo, times, energy)-np.interp(hi, times, energy))
    cumulative = np.r_[0., np.cumsum(dt*rate)]
    trapezoid = None
    if final_dissipation is not None:
        end_rates = np.r_[rate[1:], float(final_dissipation)]
        trapezoid = float(overlap@((rate+end_rates)/2))
    return dict(actual_energy_loss=actual, source_dissipation_integral=integral,
        source_dissipation_trapezoid=trapezoid,
        late_budget_relative=abs(actual-integral)/max(abs(actual), abs(integral), np.finfo(float).tiny),
        actual_minus_source=actual-integral,
        defect_relative_initial_energy=(actual-integral)/float(energy[0]),
        defect_relative_energy_loss=(actual-integral)/max(abs(actual), np.finfo(float).tiny),
        maximum_full_window_budget_relative_initial_energy=float(np.max(abs(energy-energy[0]+cumulative)))/float(energy[0]),
        initial_energy=float(energy[0]), final_energy=float(energy[-1]),
        overlap_duration=float(overlap.sum()))


GATE_KEYS = {"late_budget_relative", "sampled_budget_relative", "dt_late_loss_relative",
    "dt_late_dissipation_relative", "source_velocity_absolute", "source_dissipation_absolute",
    "partition_relative", "wire_subdivision_relative", "circle_subdivision_relative",
    "positive_budget_floor_relative", "tangential_dominance_min", "geometry_direction_dominance_min",
    "late_area_relative_span", "late_wire_ratio_span"}
PRIMARY_COMPONENTS = ["free_interior_normal", "free_interior_tangent", "interface_interior_normal",
                      "interface_interior_tangent", "rim_total"]


def specifications(config):
    if config.get("kind") != "vertex_relaxation_diagnostics":
        raise ValueError("Only the registered saved-data diagnostic protocol is supported")
    if set(config["gates"]) != GATE_KEYS or not all(np.isfinite(v) and float(v) > 0 for v in config["gates"].values()):
        raise ValueError("Complete positive finite diagnostic gates are required")
    if len(config["case_ids"]) != 8 or len(set(config["case_ids"])) != 8:
        raise ValueError("Exactly eight unique saved path IDs are required")
    budget = dict(saved_paths=8, saved_meshes=968, new_trajectories=0, new_endpoint_roots=0, new_experimental_datasets=0)
    if config["budget"] != budget or config["late_window"] != [50., 60.]:
        raise ValueError("The fixed saved-data budget and 50--60 window cannot change")
    sources = {"embryo/mesh_observables.py", "benchmarks/vertex_relaxation_diagnostics.py",
               "tests/test_mesh_observables.py", "tests/test_vertex_relaxation_diagnostics.py"}
    if set(config["sources"]) != sources or len(config["sources"]) != len(sources):
        raise ValueError("Exactly the four new diagnostic sources must be declared")
    parent = Path(config["input_root"])
    protocol = json.loads((parent/"protocol.json").read_text())
    if config["case_ids"] != [spec["case_id"] for spec in protocol["fixtures"]]:
        raise ValueError("The saved paths must match the canonical parent fixture order")
    original = json.loads((parent/"review.json").read_text())
    if original["source_protocol_sha256"] != sha256(parent/"protocol.json"):
        raise ValueError("Parent review does not match the pinned parent protocol")
    if original["summary"]["numerical_vertex_doublet_passed"] or original["summary"]["vertex_doublet_qualified"]:
        raise ValueError("This diagnosis must preserve the explicitly failed parent qualification")
    model = Path(config["frozen_model_path"])
    source_pin = next(pin for pin in protocol["pins"] if pin["path"].endswith("/embryo/vertex_doublet.py"))
    if sha256(model) != source_pin["sha256"]:
        raise ValueError("Frozen mechanics snapshot differs from its original implementation pin")
    embedding_path = parent/"independent_review.json"
    embedding = json.loads(embedding_path.read_text())
    receipt = json.loads((parent/"rim_parameterization_diagnostic.json").read_text())
    if (not embedding["audit_integrity_passed"] or not embedding["sampled_intersection_gates_passed"]
            or embedding["sampled_meshes"] != budget["saved_meshes"]
            or embedding["source_protocol_sha256"] != sha256(parent/"protocol.json")
            or receipt["original_independent_review_sha256"] != sha256(embedding_path)):
        raise ValueError("The existing sampled embedding audit cannot be reused by its pin chain")
    count = 0
    for spec in protocol["fixtures"]:
        record = json.loads((parent/"cases"/(spec["case_id"]+".json")).read_text())
        arrays_path = parent/"cases"/(spec["case_id"]+".npz")
        if record["spec"] != spec or record.get("operational_error") is not None or sha256(arrays_path) != record["arrays_sha256"]:
            raise ValueError("Saved path specification, completion or hash does not match")
        prior_hashes = {row["source_arrays_sha256"] for row in receipt["rows"] if row["case_id"] == spec["case_id"]}
        if prior_hashes != {sha256(arrays_path)}:
            raise ValueError("Saved meshes changed since their prior sampled embedding audit")
        with np.load(arrays_path, allow_pickle=False) as data:
            count += len(data["states"])
    if count != budget["saved_meshes"]:
        raise ValueError("Saved common-mesh count differs from the literal budget")
    return protocol["fixtures"]


def pin_paths(config_path, config):
    parent = Path(config["input_root"])
    paths = [ROOT/path for path in config["sources"]]
    paths += [Path(config_path).resolve(), Path(config["design_path"]).resolve(),
              Path(config["frozen_model_path"]).resolve(), parent/"protocol.json", parent/"review.json",
              parent/"independent_review.json", parent/"rim_parameterization_diagnostic.json"]
    for case_id in config["case_ids"]:
        paths += [parent/"cases"/(case_id+suffix) for suffix in (".json", ".npz")]
    return paths


def prepare(output, config_path):
    output, config_path = Path(output), Path(config_path).resolve()
    config = json.loads(config_path.read_text())
    specs = specifications(config)
    pins = [dict(path=str(path), sha256=sha256(path)) for path in pin_paths(config_path, config)]
    output.mkdir(parents=True, exist_ok=False)
    manifest = dict(config=config, config_path=str(config_path), fixtures=specs, pins=pins,
        created_utc=utcnow(), original_qualification_preserved=True, original_qualification_status=False,
        new_trajectories=0, new_endpoint_roots=0)
    write_json(output/"protocol.json", manifest)
    write_json(output/"progress.json", dict(state="prepared", completed=0, total=8, updated_utc=utcnow()))
    return manifest


def validate_pins(output):
    manifest = json.loads((Path(output)/"protocol.json").read_text())
    config = manifest["config"]
    if {pin["path"] for pin in manifest["pins"]} != {str(path) for path in pin_paths(manifest["config_path"], config)}:
        raise ValueError("Diagnostic pin manifest is incomplete or changed")
    for pin in manifest["pins"]:
        if sha256(pin["path"]) != pin["sha256"]:
            raise ValueError(f"Frozen input or source changed: {pin['path']}")
    if config != json.loads(Path(manifest["config_path"]).read_text()) or manifest["fixtures"] != specifications(config):
        raise ValueError("Frozen diagnostic configuration or canonical input paths changed")
    return manifest


def surface_area(vertices, faces):
    triangles = vertices[np.asarray(faces, dtype=int)]
    return float(np.linalg.norm(np.cross(triangles[:, 1]-triangles[:, 0], triangles[:, 2]-triangles[:, 0]), axis=1).sum()/2)


def compare_subdivision(observation, split_observation, r0):
    """Invariance checks for the identical polygon with different edge counts."""
    first, second = observation, split_observation
    wire_error = max(abs(first["wire_length"]/second["wire_length"]-1),
        np.linalg.norm(np.asarray(first["wire_centroid"])-second["wire_centroid"])/r0,
        np.max(abs(np.asarray(first["wire_covariance"])-second["wire_covariance"]))/r0**2,
        abs(first["wire_axis_ratio"]/second["wire_axis_ratio"]-1),
        abs(first["plane_rms"]-second["plane_rms"])/r0)
    circle_error = max(np.linalg.norm(np.asarray(first["circle_center"])-second["circle_center"])/r0,
        *(abs(first[key]-second[key])/r0 for key in ("circle_radius", "circle_rms", "radial_min", "radial_max")),
        abs(first["radial_range"]/second["radial_range"]-1))
    return float(wire_error), float(circle_error)


def sampled_late_integrals(times, rates, window):
    lo, hi = window
    mask = (times >= lo)&(times <= hi)
    if not np.any(times == lo) or not np.any(times == hi):
        raise ValueError("The sampled diagnostic window must have exact endpoint clocks")
    return {key: float(np.trapezoid(value[mask], times[mask])) for key, value in rates.items()}


def analyze_case(config, spec, model_module, observables):
    """Evaluate frozen functions on saved meshes only; never advance geometry."""
    parent = Path(config["input_root"])
    case_id = spec["case_id"]
    source = parent/"cases"/(case_id+".npz")
    record = json.loads(source.with_suffix(".json").read_text())
    old_protocol = json.loads((parent/"protocol.json").read_text())
    old_config = old_protocol["config"]
    p = old_config["parameters"]
    r0 = (3*p["volume"]/(4*np.pi))**(1/3)
    with np.load(source, allow_pickle=False) as stored:
        data = {key: stored[key].copy() for key in stored.files}
    model = model_module.VertexDoublet(data["initial_vertices"],
        [data["cell0_faces"], data["cell1_faces"]], data["interface_faces"],
        gamma_medium=spec["gamma_medium"], gamma_contact=p["gamma_contact"], mobility=p["mobility"],
        target_volumes=[p["volume"]]*2, **old_config["solver"])
    classes = topology_classes(len(data["initial_vertices"]), data["interface_faces"])
    rates, velocity_values, mass_values, energy_values, area_values, shape_values = [], [], [], [], [], []
    subdivision = []
    for vertices in data["states"]:
        velocity, diagnostics = model.velocity(vertices)
        masses = model.metric_weights(vertices)
        parts = dissipation_components(vertices, velocity, masses, model.free_faces, model.interface_faces, p["mobility"], classes)
        parts["tangential_total"] = parts["free_interior_tangent"]+parts["interface_interior_tangent"]+parts["rim_edge_tangent"]
        parts["geometry_direction_total"] = parts["free_interior_normal"]+parts["interface_interior_normal"]+parts["rim_transverse"]
        shape = observables.rim_observables(vertices, interface_faces=model.interface_faces)
        points = vertices[shape["boundary_indices"]]
        split = np.empty((2*len(points), 3))
        split[::2] = points
        split[1::2] = points+.37*(np.roll(points, -1, axis=0)-points)
        split_shape = observables.polygon_observables(split)
        subdivision.append(compare_subdivision(shape, split_shape, r0))
        rates.append(parts); velocity_values.append(velocity); mass_values.append(masses)
        energy_values.append(diagnostics["energy"])
        area_values.append([surface_area(vertices, f) for f in (*model.free_faces, model.interface_faces)])
        shape_values.append(shape)
    rates = {key: np.asarray([rate[key] for rate in rates]) for key in rates[0]}
    times = data["times"]
    final_D = float(rates["total"][-1])
    late = accepted_energy_budget(data, config["late_window"], final_D)
    full = accepted_energy_budget(data, [float(data["internal_times"][0]), float(data["internal_times"][-1])], final_D)
    sampled = sampled_late_integrals(times, {key: value for key, value in rates.items()
        if key not in ("primary_closure_relative", "rim_closure_relative")}, config["late_window"])
    saved_final_D = float(np.sum(data["final_masses"][:, None]*data["final_velocity"]**2)/p["mobility"])
    source_D = np.r_[data["diag__dissipation_rate"], saved_final_D][data["sample_indices"]]
    source_velocity_error = max(float(np.max(abs(velocity_values[0]-data["initial_velocity"]))),
                                float(np.max(abs(velocity_values[-1]-data["final_velocity"]))))
    source_D_error = float(np.max(abs(rates["total"]-source_D)))
    coverage_error = abs(sampled["total"]-late["source_dissipation_integral"])/max(abs(late["source_dissipation_integral"]), np.finfo(float).tiny)
    late_mask = (times >= config["late_window"][0])&(times <= config["late_window"][1])
    area_values = np.asarray(area_values)
    wire_ratios = np.asarray([shape["wire_axis_ratio"] for shape in shape_values])
    metrics = dict(late_budget_relative=late["late_budget_relative"], sampled_budget_relative=coverage_error,
        source_velocity_absolute=source_velocity_error, source_dissipation_absolute=source_D_error,
        partition_relative=float(max(np.max(rates["primary_closure_relative"]), np.max(rates["rim_closure_relative"]),
            np.max(abs(rates["tangential_total"]+rates["geometry_direction_total"]-rates["total"])/np.maximum(rates["total"], np.finfo(float).tiny)))),
        wire_subdivision_relative=float(np.max(np.asarray(subdivision)[:, 0])),
        circle_subdivision_relative=float(np.max(np.asarray(subdivision)[:, 1])),
        late_area_relative_span=float(np.ptp(area_values[late_mask, 2])/record["audit"]["target"]["contact_area"]),
        late_wire_ratio_span=float(np.ptp(wire_ratios[late_mask])))
    checks = {key: bool(metrics[key] <= config["gates"][key]) for key in
        ("late_budget_relative", "sampled_budget_relative", "source_velocity_absolute", "source_dissipation_absolute",
         "partition_relative", "wire_subdivision_relative", "circle_subdivision_relative")}
    positive_floor = config["gates"]["positive_budget_floor_relative"]*late["initial_energy"]
    checks["positive_late_budget"] = bool(late["actual_energy_loss"] > positive_floor and late["source_dissipation_integral"] > positive_floor)
    fractions = {key: (value/sampled["total"] if sampled["total"] > 0 else None)
                 for key, value in sampled.items()}
    arrays = dict(times=times, velocity=np.asarray(velocity_values), masses=np.asarray(mass_values),
        energy=np.asarray(energy_values), areas=area_values, source_common_D=source_D,
        wire_axis_ratio=wire_ratios, subdivision_errors=np.asarray(subdivision))
    for key, value in rates.items():
        arrays["D__"+key] = value
    for key in ("wire_length", "plane_rms", "circle_radius", "circle_rms", "radial_min", "radial_max", "radial_range"):
        arrays[key] = np.asarray([shape[key] for shape in shape_values])
    result = dict(spec=spec, input_arrays_sha256=sha256(source), source_velocity_checks="initial and final saved vectors; all common-clock source dissipation rates",
        metrics=metrics, checks=checks, accepted_late_budget=late, accepted_full_budget=full,
        sampled_late_integrals=sampled, sampled_late_fractions=fractions,
        saved_final_dissipation=saved_final_D, recomputed_final_dissipation=final_D,
        original_per_path_passed=record["audit"]["passed"], original_case_failures=[key for key, passed in record["audit"]["checks"].items() if not passed],
        saved_mesh_records=len(times), geometry_readouts=2*len(times), classification="pending_paired_clock_check")
    return result, arrays


def paired_relative(first, second):
    return abs(float(first)-float(second))/max(abs(float(first)), abs(float(second)), np.finfo(float).tiny)


def apply_classifications(records, config):
    """Resolve late profiles only after source, coverage and paired-clock gates."""
    pairs = []
    groups = {(r["spec"]["physical_id"], r["spec"]["preparation"], r["spec"]["mesh_index"]) for r in records}
    for physical_id, preparation, mesh in sorted(groups):
        group = sorted([r for r in records if (r["spec"]["physical_id"], r["spec"]["preparation"], r["spec"]["mesh_index"]) == (physical_id, preparation, mesh)],
                       key=lambda r: -r["spec"]["dt"])
        if len(group) != 2:
            raise ValueError("Every saved preparation/mesh requires its two registered clock caps")
        loss_error = paired_relative(*(r["accepted_late_budget"]["actual_energy_loss"] for r in group))
        rate_error = paired_relative(*(r["accepted_late_budget"]["source_dissipation_integral"] for r in group))
        passed = loss_error <= config["gates"]["dt_late_loss_relative"] and rate_error <= config["gates"]["dt_late_dissipation_relative"]
        pairs.append(dict(physical_id=physical_id, preparation=preparation, mesh_index=mesh,
            late_loss_relative=loss_error, late_dissipation_relative=rate_error, passed=bool(passed)))
        for record in group:
            record["checks"]["paired_clock_agreement"] = bool(passed)
            resolved = all(record["checks"].values())
            fraction = record["sampled_late_fractions"]
            metrics = record["metrics"]
            if not resolved:
                label = "unresolved"
            elif (fraction["tangential_total"] >= config["gates"]["tangential_dominance_min"] and
                  metrics["late_area_relative_span"] <= config["gates"]["late_area_relative_span"] and
                  metrics["late_wire_ratio_span"] <= config["gates"]["late_wire_ratio_span"]):
                label = "compatible_mesh_redistribution"
            elif fraction["geometry_direction_total"] >= config["gates"]["geometry_direction_dominance_min"]:
                label = "geometry_direction_dominated"
            else:
                label = "mixed"
            record.update(classification=label, late_profile_resolved=bool(resolved),
                fraction_scope="sampled estimate passing accepted-budget coverage" if resolved else "sampled profiles only",
                unresolved_reasons=[key for key, passed in record["checks"].items() if not passed],
                tangential_motion_is_artifact_proof=False)
    return pairs


def mesh_comparisons(records):
    result = []
    groups = {(r["spec"]["physical_id"], r["spec"]["preparation"]) for r in records}
    for physical_id, preparation in sorted(groups):
        group = [r for r in records if r["spec"]["physical_id"] == physical_id and r["spec"]["preparation"] == preparation]
        finest_dt = min(r["spec"]["dt"] for r in group)
        pair = sorted([r for r in group if r["spec"]["dt"] == finest_dt], key=lambda r: r["spec"]["mesh_index"])
        first, second = pair
        result.append(dict(physical_id=physical_id, preparation=preparation, descriptive_only=True,
            late_loss_relative=paired_relative(*(r["accepted_late_budget"]["actual_energy_loss"] for r in pair)),
            late_dissipation_relative=paired_relative(*(r["accepted_late_budget"]["source_dissipation_integral"] for r in pair)),
            tangential_fraction_difference=(second["sampled_late_fractions"]["tangential_total"]-
                first["sampled_late_fractions"]["tangential_total"]) if all(
                    r["sampled_late_fractions"]["tangential_total"] is not None for r in pair) else None,
            classifications=[r["classification"] for r in pair]))
    return result


def run(output):
    """Analyze the frozen saved panel once without an integration entrypoint."""
    output = Path(output)
    manifest = validate_pins(output)
    protocol_sha = sha256(output/"protocol.json")
    if any((output/name).exists() for name in ("started.json", "cases", "review.json")):
        raise FileExistsError("Saved-data diagnostic is one-shot; existing results cannot be overwritten")
    with (output/"started.json").open("x") as marker:
        json.dump(dict(started_utc=utcnow(), source_protocol_sha256=protocol_sha), marker)
        marker.write("\n")
    config = manifest["config"]
    model_module = isolated_module(config["frozen_model_path"], "_frozen_vertex_diagnostic_equations")
    observables = isolated_module(ROOT/"embryo/mesh_observables.py", "_frozen_mesh_observables")
    cases = output/"cases"
    cases.mkdir()
    records = []
    started = time.monotonic()
    for spec in manifest["fixtures"]:
        result, arrays = analyze_case(config, spec, model_module, observables)
        np.savez_compressed(cases/(spec["case_id"]+".npz"), **arrays)
        result["arrays_sha256"] = sha256(cases/(spec["case_id"]+".npz"))
        result["source_protocol_sha256"] = protocol_sha
        write_json(cases/(spec["case_id"]+".json"), result)
        records.append(result)
        write_json(output/"progress.json", dict(state="running", completed=len(records), total=8,
            updated_utc=utcnow(), wall_seconds=time.monotonic()-started, source_protocol_sha256=protocol_sha))
    clock_pairs = apply_classifications(records, config)
    for result in records:
        write_json(cases/(result["spec"]["case_id"]+".json"), result)
    numerical_keys = ("source_velocity_absolute", "source_dissipation_absolute", "partition_relative",
                      "wire_subdivision_relative", "circle_subdivision_relative")
    summary = dict(complete=len(records) == 8, total=len(records), saved_mesh_records=sum(r["saved_mesh_records"] for r in records),
        rim_geometry_readouts=sum(r["geometry_readouts"] for r in records),
        numerical_diagnostics_passed=all(r["checks"][key] for r in records for key in numerical_keys),
        late_profiles_resolved=sum(r["late_profile_resolved"] for r in records),
        classifications={label: sum(r["classification"] == label for r in records) for label in
            ("compatible_mesh_redistribution", "geometry_direction_dominated", "mixed", "unresolved")},
        cases=records, timestep_checks=clock_pairs, mesh_descriptors=mesh_comparisons(records),
        original_qualification_preserved=True, original_qualification_status=False,
        vertex_doublet_qualified=False, developmental_promotion_allowed=False,
        new_trajectories=0, new_endpoint_roots=0, experimental_validation=False,
        prior_embedding_reused_by_input_hash=True, new_intersection_tests=0)
    validate_pins(output)
    if sha256(output/"protocol.json") != protocol_sha:
        raise ValueError("Diagnostic protocol changed during saved-data evaluation")
    review = dict(source_protocol_sha256=protocol_sha, source_pins=manifest["pins"], reviewed_utc=utcnow(), summary=summary)
    write_json(output/"review.json", review)
    write_json(output/"progress.json", dict(state="complete", completed=8, total=8,
        wall_seconds=time.monotonic()-started, updated_utc=utcnow(), source_protocol_sha256=protocol_sha))
    return review


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("prepare")
    p.add_argument("--config", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p = sub.add_parser("run")
    p.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.command == "prepare":
        manifest = prepare(args.output, args.config)
        print(json.dumps(dict(state="prepared", saved_paths=len(manifest["fixtures"]), new_trajectories=0)))
    else:
        review = run(args.output)
        print(json.dumps({key: review["summary"][key] for key in
            ("complete", "numerical_diagnostics_passed", "late_profiles_resolved", "original_qualification_status", "new_trajectories")}))


if __name__ == "__main__":
    main()
