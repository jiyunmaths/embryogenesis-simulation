"""One new clock refinement of an exact archived distorted doublet preparation.

The dt=.01 baseline is reused byte-for-byte, never integrated again. One dt=.005
path tests energy/dissipation accounting as well as positions. This bounded
numerical result cannot qualify the old mechanics panel or developmental use.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path
import shutil
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def isolated_module(path, name):
    spec = importlib.util.spec_from_file_location(name, Path(path))
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


HELPER = isolated_module(ROOT/"benchmarks/vertex_relaxation_diagnostics.py", "_vertex_clock_diagnostic_helpers")
sha256, write_json, utcnow = HELPER.sha256, HELPER.write_json, HELPER.utcnow
EXTRA_GATES = {"volume_relative", "energy_step_relative", "dt_area_relative", "dt_vertex_rms_scaled",
    "actual_step_mean_ratio_min", "gram_condition_max", "projected_volume_rate_absolute", "minimum_triangle_quality"}
SOURCES = {"benchmarks/vertex_timestep_refinement.py", "tests/test_vertex_timestep_refinement.py",
    "benchmarks/vertex_relaxation_diagnostics.py", "embryo/mesh_observables.py"}
TOPOLOGY_KEYS = ("cell0_faces", "cell1_faces", "free0_faces", "free1_faces", "interface_faces")


def load_arrays(path):
    with np.load(path, allow_pickle=False) as saved:
        return {key: saved[key].copy() for key in saved.files}


def require_exact_preparation(first, second):
    for key in ("initial_vertices", *TOPOLOGY_KEYS):
        if not np.array_equal(first[key], second[key]) or first[key].dtype != second[key].dtype:
            raise ValueError(f"Exact archived initial state/topology changed: {key}")
    if not np.array_equal(first["initial_vertices"], first["states"][0]):
        raise ValueError("The baseline initial state differs from its first saved mesh")


def specifications(config):
    if (config.get("kind") != "vertex_timestep_refinement" or config.get("name") != "free-vertex-timestep-refinement-v1"
            or config["baseline_case_id"] != "gm1-distorted-mesh1-dt1"
            or config["refined_case_id"] != "gm1-distorted-mesh1-dt005"):
        raise ValueError("Only the single registered distorted fine-mesh clock comparison is supported")
    if (config["timesteps"] != [.01, .005] or config["duration"] != 60. or config["sample_interval"] != .5
            or config["late_window"] != [50., 60.] or config["maximum_steps"] != 200000):
        raise ValueError("The two clock caps, horizon, sample clocks and step budget cannot expand")
    if config["budget"] != dict(new_trajectories=1, reused_trajectories=1, developmental_histories=0,
                                experimental_datasets=0, parameter_fits=0):
        raise ValueError("Exactly one new trajectory and one reused trajectory are allowed")
    if set(config["sources"]) != SOURCES or len(config["sources"]) != len(SOURCES):
        raise ValueError("The exact four source files must be pinned")
    if set(config["gates"]) != HELPER.GATE_KEYS | EXTRA_GATES or any(
            isinstance(v, bool) or not np.isfinite(v) or v <= 0 for v in config["gates"].values()):
        raise ValueError("Complete positive finite diagnostic and numerical gates are required")
    parent = Path(config["parent_root"])
    protocol = json.loads((parent/"protocol.json").read_text())
    parent_review = json.loads((parent/"review.json").read_text())
    if (parent_review["source_protocol_sha256"] != sha256(parent/"protocol.json")
            or parent_review["summary"]["vertex_doublet_qualified"]
            or parent_review["summary"]["numerical_vertex_doublet_passed"]):
        raise ValueError("The parent protocol/failed qualification provenance changed")
    baseline = next(spec for spec in protocol["fixtures"] if spec["case_id"] == config["baseline_case_id"])
    if baseline["dt"] != .01 or baseline["mesh"] != dict(azimuth=36, polar=9) or baseline["preparation"] != "distorted":
        raise ValueError("The baseline must remain the exact registered fine distorted preparation")
    if protocol["config"]["duration"] != config["duration"] or protocol["config"]["sample_interval"] != config["sample_interval"]:
        raise ValueError("The parent observation clocks must be preserved")
    model_pin = next(pin for pin in protocol["pins"] if pin["path"].endswith("/embryo/vertex_doublet.py"))
    if sha256(config["frozen_model_path"]) != model_pin["sha256"]:
        raise ValueError("Frozen mechanics differs from the original parent source pin")
    record = json.loads((parent/"cases"/(baseline["case_id"]+".json")).read_text())
    if (record["spec"] != baseline or record.get("operational_error") is not None
            or not record["trajectory_complete"] or record["final_time"] != 60.
            or record["arrays_sha256"] != sha256(parent/"cases"/(baseline["case_id"]+".npz"))):
        raise ValueError("The reused baseline is incomplete or no longer matches its saved fingerprint")
    sibling = dict(baseline, case_id="gm1-distorted-mesh1-dt0", dt=.02, timestep_index=0)
    sibling_record = json.loads((parent/"cases"/(sibling["case_id"]+".json")).read_text())
    if (sibling_record["spec"] != sibling or sibling_record["arrays_sha256"] != sha256(parent/"cases"/(sibling["case_id"]+".npz"))):
        raise ValueError("Parent matched-clock preparation provenance changed")
    require_exact_preparation(load_arrays(parent/"cases"/(baseline["case_id"]+".npz")),
                              load_arrays(parent/"cases"/(sibling["case_id"]+".npz")))
    diagnostic = Path(config["diagnostic_root"])
    diagnostic_review = json.loads((diagnostic/"review.json").read_text())
    prior = json.loads((diagnostic/"cases"/(baseline["case_id"]+".json")).read_text())
    if (diagnostic_review["source_protocol_sha256"] != sha256(diagnostic/"protocol.json")
            or diagnostic_review["summary"]["original_qualification_status"]
            or prior["spec"] != baseline or prior["input_arrays_sha256"] != record["arrays_sha256"]
            or prior["arrays_sha256"] != sha256(diagnostic/"cases"/(baseline["case_id"]+".npz"))):
        raise ValueError("The saved rate diagnostic no longer describes this exact baseline")
    prior_config = json.loads((diagnostic/"protocol.json").read_text())["config"]
    if any(config["gates"][key] != prior_config["gates"][key] for key in HELPER.GATE_KEYS):
        raise ValueError("The prior diagnostic thresholds cannot be relaxed")
    embedding = json.loads((parent/"independent_review.json").read_text())
    rim_receipt = json.loads((parent/"rim_parameterization_diagnostic.json").read_text())
    independent = json.loads((diagnostic/"independent_review.json").read_text())
    baseline_hashes = {row["source_arrays_sha256"] for row in rim_receipt["rows"] if row["case_id"] == baseline["case_id"]}
    if (not embedding["audit_integrity_passed"] or not embedding["sampled_intersection_gates_passed"]
            or embedding["source_protocol_sha256"] != sha256(parent/"protocol.json")
            or rim_receipt["original_independent_review_sha256"] != sha256(parent/"independent_review.json")
            or baseline_hashes != {record["arrays_sha256"]} or not independent["audit_integrity_passed"]
            or independent["source_protocol_sha256"] != sha256(diagnostic/"protocol.json")):
        raise ValueError("Existing saved-data audits cannot be reused through their unchanged hash chain")
    refined = dict(baseline, case_id=config["refined_case_id"], dt=.005, timestep_index=2)
    return [baseline, refined]


def pin_paths(config_path, config):
    parent, diagnostic = Path(config["parent_root"]), Path(config["diagnostic_root"])
    paths = [ROOT/path for path in config["sources"]]
    paths += [Path(config_path).resolve(), Path(config["design_path"]).resolve(), Path(config["frozen_model_path"]).resolve()]
    paths += [root/name for root in (parent, diagnostic) for name in ("protocol.json", "review.json")]
    paths += [parent/"independent_review.json", parent/"rim_parameterization_diagnostic.json", diagnostic/"independent_review.json"]
    paths += [parent/"cases"/(case+suffix) for case in (config["baseline_case_id"], "gm1-distorted-mesh1-dt0") for suffix in (".json", ".npz")]
    paths += [diagnostic/"cases"/(config["baseline_case_id"]+suffix) for suffix in (".json", ".npz")]
    return paths


def prepare(output, config_path):
    output, config_path = Path(output), Path(config_path).resolve()
    config = json.loads(config_path.read_text())
    specs = specifications(config)
    pins = [dict(path=str(path), sha256=sha256(path)) for path in pin_paths(config_path, config)]
    output.mkdir(parents=True, exist_ok=False)
    manifest = dict(config=config, config_path=str(config_path), fixtures=specs, pins=pins, created_utc=utcnow(),
        original_qualification_preserved=True, original_qualification_status=False, new_trajectories=1, reused_trajectories=1)
    write_json(output/"protocol.json", manifest)
    write_json(output/"progress.json", dict(state="prepared", completed=0, total=1, updated_utc=utcnow()))
    return manifest


def validate_pins(output):
    manifest = json.loads((Path(output)/"protocol.json").read_text())
    config = manifest["config"]
    if ({pin["path"] for pin in manifest["pins"]} != {str(path) for path in pin_paths(manifest["config_path"], config)}
            or len(manifest["pins"]) != len(pin_paths(manifest["config_path"], config))):
        raise ValueError("Source/input pin manifest is incomplete or changed")
    for pin in manifest["pins"]:
        if sha256(pin["path"]) != pin["sha256"]:
            raise ValueError(f"Frozen input or source changed: {pin['path']}")
    if config != json.loads(Path(manifest["config_path"]).read_text()) or manifest["fixtures"] != specifications(config):
        raise ValueError("Frozen configuration or canonical input preparation changed")
    return manifest


def make_model(config, baseline_arrays, spec, model_module):
    parent_config = json.loads((Path(config["parent_root"])/"protocol.json").read_text())["config"]
    parameters = parent_config["parameters"]
    return model_module.VertexDoublet(baseline_arrays["initial_vertices"].copy(),
        [baseline_arrays["cell0_faces"], baseline_arrays["cell1_faces"]], baseline_arrays["interface_faces"],
        gamma_medium=spec["gamma_medium"], gamma_contact=parameters["gamma_contact"], mobility=parameters["mobility"],
        target_volumes=[parameters["volume"]]*2, **parent_config["solver"])


def trajectory_arrays(trajectory, model, initial, include_endpoints=True):
    arrays = {key: np.asarray(trajectory[key]) for key in ("times", "states", "internal_times", "sample_indices", "final_vertices")}
    arrays.update(initial_vertices=initial, cell0_faces=model.cell_faces[0], cell1_faces=model.cell_faces[1],
        free0_faces=model.free_faces[0], free1_faces=model.free_faces[1], interface_faces=model.interface_faces)
    for group, prefix in (("diagnostics", "diag__"), ("attempt_diagnostics", "attempt__")):
        arrays.update({prefix+key: np.asarray(value) for key, value in trajectory[group].items()})
    source_diagnostics = {}
    if not include_endpoints:
        return arrays, source_diagnostics
    for name, vertices in (("initial", initial), ("final", trajectory["final_vertices"])):
        _, arrays[name+"_energy_gradient"] = model.energy_gradient(vertices)
        _, arrays[name+"_volume_gradients"] = model.volumes_and_gradients(vertices)
        arrays[name+"_velocity"], diagnostics = model.velocity(vertices)
        arrays[name+"_masses"] = model.metric_weights(vertices)
        arrays[name+"_gram_condition"] = np.array(diagnostics["gram_condition"])
        arrays[name+"_maximum_volume_rate"] = np.array(diagnostics["maximum_volume_rate"])
        source_diagnostics[name] = {key: value.tolist() if isinstance(value, np.ndarray) else value for key, value in diagnostics.items()}
    return arrays, source_diagnostics


def numerical_readout(arrays, config, spec, model):
    parent_config = json.loads((Path(config["parent_root"])/"protocol.json").read_text())["config"]
    parameters = parent_config["parameters"]
    target_volume = parameters["volume"]
    energies = np.r_[arrays["diag__energy_before"][0], arrays["diag__energy_after"]]
    volumes = np.column_stack((arrays["diag__volume0"], arrays["diag__volume1"]))
    selected_volumes = np.array([model.volumes_and_gradients(vertices)[0] for vertices in arrays["states"]])
    selected_energy = np.array([model.energy_gradient(vertices)[0] for vertices in arrays["states"]])
    quality = [model.quality(vertices) for vertices in arrays["states"]]
    metrics = dict(volume_relative=float(max(np.max(abs(volumes/target_volume-1)), np.max(abs(selected_volumes/target_volume-1)))),
        energy_step_relative=float(max(0., np.max(np.diff(energies))))/energies[0],
        gram_condition_max=float(max(np.max(arrays["diag__gram_condition"]), arrays["initial_gram_condition"], arrays["final_gram_condition"])),
        projected_volume_rate_absolute=float(max(np.max(arrays["diag__maximum_volume_rate"]), arrays["initial_maximum_volume_rate"], arrays["final_maximum_volume_rate"])),
        minimum_triangle_quality=float(min(np.min(arrays["diag__minimum_triangle_quality"]), *(q["minimum_triangle_quality"] for q in quality))),
        mean_actual_step=float(np.mean(arrays["diag__accepted_dt"])))
    checks = {key: bool(metrics[key] <= config["gates"][key]) for key in
        ("volume_relative", "energy_step_relative", "gram_condition_max", "projected_volume_rate_absolute")}
    checks["minimum_triangle_quality"] = bool(metrics["minimum_triangle_quality"] >= config["gates"]["minimum_triangle_quality"])
    for key in ("minimum_area_scaled", "minimum_edge_scaled"):
        metrics[key] = float(min(np.min(arrays["diag__"+key]), *(q[key] for q in quality)))
        checks[key] = bool(metrics[key] >= parent_config["solver"][key])
    times, internal = arrays["times"], arrays["internal_times"]
    checks.update(finite=all(np.all(np.isfinite(a)) for a in arrays.values() if np.issubdtype(a.dtype, np.number)),
        common_clocks=bool(np.array_equal(times, np.linspace(0, config["duration"], round(config["duration"]/config["sample_interval"])+1))),
        sample_indices=bool(np.array_equal(internal[arrays["sample_indices"]], times)),
        final_exact=bool(np.array_equal(arrays["states"][-1], arrays["final_vertices"])),
        initial_exact=bool(np.array_equal(arrays["states"][0], arrays["initial_vertices"])),
        accepted_energy_continuity=bool(np.array_equal(arrays["diag__energy_before"][1:], arrays["diag__energy_after"][:-1])),
        selected_energy=bool(np.max(abs(selected_energy-energies[arrays["sample_indices"]]))/energies[0] <= 1e-12),
        positive_signed_volumes=bool(np.all(volumes > 0) and np.all(selected_volumes > 0)),
        accepted_clocks=bool(len(internal) == len(arrays["diag__accepted_dt"])+1 and internal[0] == 0 and internal[-1] == config["duration"]
            and np.all(np.diff(internal) > 0) and np.all(arrays["diag__accepted_dt"] > 0)
            and np.max(abs(np.diff(internal)-arrays["diag__accepted_dt"])) <= 1e-12*config["duration"]
            and np.max(arrays["diag__accepted_dt"]) <= spec["dt"]*(1+1e-12)),
        no_shape_clipping=bool(np.all(arrays["diag__radius_or_shape_clipping_count"] == 0)),
        closed_oriented=bool(all(model_module_closed(faces) for faces in model.cell_faces)))
    return dict(metrics=metrics, checks={key: bool(value) for key, value in checks.items()}, passed=bool(all(checks.values())))


def finalize_records(records, pair, config):
    """A geometrically close pair cannot override rate or numerical failures."""
    HELPER.apply_classifications(records, config)
    numerical_pair = all(record["numerical"]["passed"] for record in records)
    for record in records:
        record["checks"]["paired_geometry_and_actual_clock"] = pair["passed"]
        record["checks"]["numerical_path"] = record["numerical"]["passed"]
        record["checks"]["numerical_pair"] = numerical_pair
        if not all(record["checks"].values()):
            record.update(classification="unresolved", late_profile_resolved=False, fraction_scope="sampled profiles only")
        record["unresolved_reasons"] = [key for key, passed in record["checks"].items() if not passed]
    return bool(pair["passed"] and all(all(record["checks"].values()) for record in records))


def model_module_closed(faces):
    edges = np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
    _, inverse, counts = np.unique(np.sort(edges, axis=1), axis=0, return_inverse=True, return_counts=True)
    signs = np.bincount(inverse, weights=np.where(edges[:, 0] < edges[:, 1], 1, -1))
    return bool(np.all(counts == 2) and np.all(signs == 0))


def aligned_vertex_rms(first, second):
    if first.shape != second.shape:
        raise ValueError("Paired trajectories require identical vertex topology")
    a, b = first-first.mean(axis=0), second-second.mean(axis=0)
    u, _, vt = np.linalg.svd(a.T@b)
    correction = np.eye(3)
    correction[-1, -1] = np.linalg.det(u@vt)
    return float(np.sqrt(np.mean(np.sum((a@(u@correction@vt)-b)**2, axis=1))))


def compare_pair(records, arrays, observations, config, r0, target_area):
    first, second = arrays
    require_exact_preparation(first, second)
    if not np.array_equal(first["times"], second["times"]):
        raise ValueError("Paired observation clocks changed")
    metrics = dict(dt_area_relative=float(np.max(abs(observations[0]["areas"][:, 2]-observations[1]["areas"][:, 2])))/target_area,
        dt_vertex_rms_scaled=max(aligned_vertex_rms(a, b) for a, b in zip(first["states"], second["states"]))/r0,
        final_vertex_rms_scaled=aligned_vertex_rms(first["final_vertices"], second["final_vertices"])/r0,
        actual_step_mean_ratio=float(np.mean(first["diag__accepted_dt"])/np.mean(second["diag__accepted_dt"])),
        dt_late_loss_relative=HELPER.paired_relative(*(r["accepted_late_budget"]["actual_energy_loss"] for r in records)),
        dt_late_dissipation_relative=HELPER.paired_relative(*(r["accepted_late_budget"]["source_dissipation_integral"] for r in records)))
    checks = {key: bool(metrics[key] <= config["gates"][key]) for key in
        ("dt_area_relative", "dt_vertex_rms_scaled", "dt_late_loss_relative", "dt_late_dissipation_relative")}
    checks["actual_step_mean_ratio_min"] = bool(metrics["actual_step_mean_ratio"] >= config["gates"]["actual_step_mean_ratio_min"])
    return dict(metrics=metrics, checks=checks, passed=bool(all(checks.values())), full_window_budget_descriptive_only=True)


def run(output):
    output = Path(output)
    manifest = validate_pins(output)
    protocol_sha = sha256(output/"protocol.json")
    if any((output/name).exists() for name in ("started.json", "raw", "cases", "review.json", "operational_failure.json")):
        raise FileExistsError("Clock refinement is one-shot; existing execution cannot be overwritten or retried")
    with (output/"started.json").open("x") as marker:
        marker.write(json.dumps(dict(started_utc=utcnow(), source_protocol_sha256=protocol_sha))+"\n")
    started = time.monotonic()
    config = manifest["config"]
    baseline_spec, refined_spec = manifest["fixtures"]
    baseline_path = Path(config["parent_root"])/"cases"/(baseline_spec["case_id"]+".npz")
    raw, derived = output/"raw", output/"cases"
    raw.mkdir(); (raw/"cases").mkdir(); derived.mkdir()
    def progress(state, **extra):
        write_json(output/"progress.json", dict(state=state, completed=int(state == "complete"), total=1,
            reused_trajectories=1, wall_seconds=time.monotonic()-started, updated_utc=utcnow(), source_protocol_sha256=protocol_sha, **extra))
    progress("running", stage="new_dt005_trajectory")
    try:
        model_module = isolated_module(config["frozen_model_path"], "_frozen_clock_refinement_equations")
        observables = isolated_module(ROOT/"embryo/mesh_observables.py", "_clock_refinement_mesh_observables")
        baseline = load_arrays(baseline_path)
        model = make_model(config, baseline, refined_spec, model_module)
        initial = baseline["initial_vertices"].copy()
        if not np.array_equal(model.initial_vertices, initial):
            raise ValueError("Constructing frozen mechanics altered the saved initial vertices")
        trajectory_error = None
        try:
            trajectory = model.integrate(duration=config["duration"], dt=refined_spec["dt"], initial_vertices=initial,
                sample_interval=config["sample_interval"], maximum_steps=config["maximum_steps"])
        except Exception as error:
            if not hasattr(error, "partial_result"):
                raise
            trajectory, trajectory_error = error.partial_result, f"{type(error).__name__}: {error}"
        # Preserve clocks, coordinates and every accepted/rejected step before
        # any endpoint readout can fail. Enrichment never erases this receipt.
        refined, source_diagnostics = trajectory_arrays(trajectory, model, initial, include_endpoints=False)
        refined_path = raw/"cases"/(refined_spec["case_id"]+".npz")
        np.savez_compressed(refined_path, **refined)
        old_record = json.loads(baseline_path.with_suffix(".json").read_text())
        raw_record = dict(spec=refined_spec, operational_error=trajectory_error, trajectory_complete=bool(trajectory["complete"]),
            final_time=float(trajectory["final_time"]), arrays_sha256=sha256(refined_path), source_diagnostics=source_diagnostics,
            accepted_steps=len(refined["internal_times"])-1, rejected_attempts=int(np.count_nonzero(~refined.get("attempt__accepted", np.array([], dtype=bool)))),
            topology_changes=trajectory["topology_changes"], cap_or_symmetry_projection=trajectory["cap_or_symmetry_projection"],
            self_intersection_checked=trajectory["self_intersection_checked"], exact_initial_source_arrays_sha256=sha256(baseline_path),
            initial_preparation=dict(kind="exact_archived_initial_vertices", no_new_initialization=True), audit=None)
        write_json(refined_path.with_suffix(".json"), raw_record)
        if trajectory_error or not trajectory["complete"]:
            raise RuntimeError(trajectory_error or "The bounded trajectory did not complete")
        refined, source_diagnostics = trajectory_arrays(trajectory, model, initial)
        np.savez_compressed(refined_path, **refined)
        raw_record.update(arrays_sha256=sha256(refined_path), source_diagnostics=source_diagnostics)
        write_json(refined_path.with_suffix(".json"), raw_record)
        if trajectory["topology_changes"] != 0 or trajectory["cap_or_symmetry_projection"]:
            raise ValueError("Frozen mechanics unexpectedly changed topology or projected onto a prescribed shape")
        if old_record["topology_changes"] != 0 or old_record["cap_or_symmetry_projection"]:
            raise ValueError("The reused baseline changed topology or projected onto a prescribed shape")
        require_exact_preparation(baseline, refined)
        numerical = [numerical_readout(a, config, s, make_model(config, baseline, s, model_module))
                     for a, s in zip((baseline, refined), (baseline_spec, refined_spec))]
        raw_record["audit"] = dict(numerical[1], target=old_record["audit"]["target"], scope="numerical timestep checks only; no parent qualification")
        write_json(refined_path.with_suffix(".json"), raw_record)
        # The helper reads only parent physical constants and saved raw arrays.
        # Preserve the full source protocol as metadata, never reinterpret its fixtures.
        shutil.copyfile(Path(config["parent_root"])/"protocol.json", raw/"protocol.json")
        progress("running", stage="saved_data_budget_and_geometry")
        records, observations = [], []
        for root, spec in ((Path(config["parent_root"]), baseline_spec), (raw, refined_spec)):
            diagnostic_config = dict(config, input_root=str(root))
            record, observed = HELPER.analyze_case(diagnostic_config, spec, model_module, observables)
            record.pop("original_per_path_passed", None)
            record.pop("original_case_failures", None)
            record["numerical"] = numerical[len(records)]
            record["reused_trajectory"] = len(records) == 0
            record["raw_arrays_path"] = str(root/"cases"/(spec["case_id"]+".npz"))
            records.append(record); observations.append(observed)
        parameters = json.loads((Path(config["parent_root"])/"protocol.json").read_text())["config"]["parameters"]
        pair = compare_pair(records, [baseline, refined], observations, config,
            (3*parameters["volume"]/(4*np.pi))**(1/3), old_record["audit"]["target"]["contact_area"])
        passed = finalize_records(records, pair, config)
        for record, observed in zip(records, observations):
            path = derived/(record["spec"]["case_id"]+".npz")
            np.savez_compressed(path, **observed)
            record.update(arrays_sha256=sha256(path), source_protocol_sha256=protocol_sha)
            write_json(path.with_suffix(".json"), record)
        summary = dict(complete=True, new_trajectories=1, reused_trajectories=1, numerical_timestep_comparison_passed=passed,
            cases=records, timestep_comparison=pair, original_qualification_preserved=True, original_qualification_status=False,
            vertex_doublet_qualified=False, developmental_promotion_allowed=False, experimental_validation=False,
            new_intersection_tests=0, independent_refined_embedding_audit_required=True,
            full_window_budget_descriptive_only=True, no_new_baseline_integration=True)
        validate_pins(output)
        if sha256(output/"protocol.json") != protocol_sha:
            raise ValueError("Frozen protocol changed during execution")
        review = dict(source_protocol_sha256=protocol_sha, source_pins=manifest["pins"], reviewed_utc=utcnow(), summary=summary)
        write_json(output/"review.json", review)
        progress("complete", numerical_timestep_comparison_passed=passed)
        return review
    except Exception as error:
        receipt = dict(operational_error=f"{type(error).__name__}: {error}", source_protocol_sha256=protocol_sha,
            updated_utc=utcnow(), original_qualification_status=False, retry_allowed=False)
        write_json(output/"operational_failure.json", receipt)
        progress("failed", operational_error=receipt["operational_error"])
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("prepare"); p.add_argument("--config", type=Path, required=True); p.add_argument("--output", type=Path, required=True)
    p = sub.add_parser("run"); p.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.command == "prepare":
        manifest = prepare(args.output, args.config)
        print(json.dumps(dict(state="prepared", new_trajectories=manifest["new_trajectories"], reused_trajectories=manifest["reused_trajectories"])))
    else:
        review = run(args.output)
        print(json.dumps({key: review["summary"][key] for key in ("complete", "numerical_timestep_comparison_passed", "original_qualification_status")}))


if __name__ == "__main__":
    main()
