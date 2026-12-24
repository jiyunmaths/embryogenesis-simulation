"""Pinned, conditional-profile contact measurement benchmark; CPU only.

The decoder receives sampled fields, axes and epsilon, never fixture truth.
Prepare freezes the protocol and code; run validates those pins before scoring.
No mechanics trajectory, physical permeability fit or developmental promotion.
"""
from __future__ import annotations

import os
for _name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_name] = "1"

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import sys
import time

import numpy as np
from scipy.special import expit

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def utcnow():
    return datetime.now(timezone.utc).isoformat()


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, value):
    """Atomically publish JSON, refusing nonfinite numbers."""
    path = Path(path)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n")
    temporary.replace(path)


def fixture_specs(config):
    """Return 128 core and 16 off-model cases in deterministic order."""
    if any(value != 1. for value in config["coverage"].values()):
        raise ValueError("Every registered core case must resolve and every off-model case must abstain")
    cases = []
    for dx in config["spacings"]:
        for radius in config["radii"]:
            for gap in config["gap_ratios"]:
                for normal, vector in sorted(config["normals"].items()):
                    for shift, offset in sorted(config["shifts_voxels"].items()):
                        cases.append(dict(kind="core", dx=dx, radius=radius,
                                          gap_ratio=gap, normal=normal, normal_vector=vector,
                                          shift=shift, shift_voxels=offset))
    for dx in config["spacings"]:
        for normal, vector in sorted(config["normals"].items()):
            for shift, offset in sorted(config["shifts_voxels"].items()):
                cases.append(dict(kind="off_model", dx=dx, radius=config["offmodel"]["radius"],
                                  gap_ratio=config["offmodel"]["gap_ratio"], normal=normal, normal_vector=vector,
                                  shift=shift, shift_voxels=offset))
    if len(cases) != 144 or sum(c["kind"] == "core" for c in cases) != 128:
        raise ValueError("Registered panel requires 128 core and 16 off-model fixtures")
    for index, case in enumerate(cases):
        case["case_id"] = f"case-{index:03d}"
    return cases


def _frame(spec):
    n = np.asarray(spec["normal_vector"], dtype=float)
    n /= np.linalg.norm(n)
    e = np.eye(3)[np.argmin(np.abs(n))]
    e = e - n * (e @ n)
    e /= np.linalg.norm(e)
    return np.column_stack((e, np.cross(n, e), n))


def generate_fixture(spec, config):
    """Analytically rotate/shift before sampling; return ONLY (fields, axes).

    The cylinder is deliberately a bounded measurement fixture, not a cell.
    Off-model cases curve the otherwise planar opposed logistic profiles.
    """
    from embryo.surface_contact_screen import Settings
    from embryo.surface_contact_3d import coordinates
    axes = coordinates(Settings(dx=spec["dx"], free_gain=2., epsilon=config["epsilon"]))
    q = np.meshgrid(*axes, indexing="ij", sparse=True)
    center = spec["dx"] * np.asarray(spec["shift_voxels"])
    q = [axis - offset for axis, offset in zip(q, center)]
    normal = _frame(spec)[:, 2]
    s = sum(n * coordinate for n, coordinate in zip(normal, q))
    radial2 = np.maximum(sum(coordinate ** 2 for coordinate in q) - s ** 2, 0.)
    radial = np.sqrt(radial2)
    epsilon, radius = config["epsilon"], spec["radius"]
    tissue = expit(np.sqrt(2.) * (radius - radial) / epsilon)
    if spec["kind"] == "off_model":
        s = s + config["offmodel"]["normal_coordinate_curvature_over_epsilon"] * epsilon * radial2 / radius ** 2
    gap = spec["gap_ratio"] * epsilon
    a = tissue * expit(np.sqrt(2.) * (s - gap / 2) / epsilon)
    b = tissue * expit(np.sqrt(2.) * (-s - gap / 2) / epsilon)
    fields = np.ascontiguousarray(np.stack((a, b, 1 - a - b)))
    return fields, axes


def geometric_truth(spec, config):
    """Independent analytic circle truth and supplied convex-face reference."""
    touching = spec["gap_ratio"] == 0
    exact = math.pi * spec["radius"] ** 2 if touching else 0.
    truth = dict(area=exact, category="touching" if touching else "gap")
    if spec["kind"] == "off_model":
        return dict(truth, supplied_face_supported=False, supplied_face_area=None,
                    supplied_face_passed=None)
    from embryo.interface_contact_reference import disk_face, shared_face_area
    frame = _frame(spec)
    center = spec["dx"] * np.asarray(spec["shift_voxels"])
    gap = spec["gap_ratio"] * config["epsilon"]
    a = disk_face(spec["radius"], 128, rotation=frame, z=-gap / 2) + center
    b = disk_face(spec["radius"], 128, rotation=frame, z=gap / 2) + center
    observed = shared_face_area(a, b, frame[:, 2], -frame[:, 2])
    error = abs(observed / exact - 1) if touching else None
    passed = error <= config["gates"]["reference_relative"] if touching else observed == 0
    return dict(truth, supplied_face_supported=True, supplied_face_area=observed,
                supplied_face_relative_error=error, supplied_face_passed=bool(passed))


def _unresolved(message):
    return dict(status="UNRESOLVED", area=None, conductance_over_P=None, reason=message)


def _valid_result(fit):
    """Validate the decoder's resolved/abstention and g/P contracts."""
    status, area, g = fit.get("status"), fit.get("area"), fit.get("conductance_over_P")
    if not {"area", "conductance_over_P", "status"}.issubset(fit):
        return False
    if status == "UNRESOLVED":
        return area is None and g is None
    if status in ("CONTACT", "GAP"):
        finite = isinstance(area, (int, float)) and math.isfinite(area) and g == area
        return finite and (area > 0 if status == "CONTACT" else area == 0)
    return False


def evaluate_fixture(spec, config):
    """Score one input; exceptions remain explicit operational failures."""
    started = time.monotonic()
    record = dict(spec=spec, operational_error=None)
    try:
        fields, axes = generate_fixture(spec, config)
        record["input"] = dict(field_sha256=hashlib.sha256(fields.tobytes()).hexdigest(),
                               shape=list(fields.shape), dtype=str(fields.dtype),
                               axes=[dict(first=float(a[0]), last=float(a[-1]), count=len(a),
                                          spacing=float(a[1] - a[0])) for a in axes],
                               epsilon=config["epsilon"])
        from embryo.contact_reconstruction import reconstruct
        # No spec, true pose, radius, gap label or reference face enters this call.
        record["fit"] = reconstruct(fields, axes, config["epsilon"])
        if not _valid_result(record["fit"]):
            raise ValueError("Malformed decoder status/area/conductance contract")
        record["truth"] = geometric_truth(spec, config)
    except Exception as exc:
        record["operational_error"] = f"{type(exc).__name__}: {exc}"
        record["fit"] = _unresolved(record["operational_error"])
        record.setdefault("truth", dict(area=None, category="unknown"))
    record["wall_seconds"] = time.monotonic() - started
    return record


def summarize(records, config):
    """Apply registered coverage/accuracy gates without imputing unresolved area."""
    gates = config["gates"]
    rows = []
    touching = {}
    for record in records:
        s, fit = record["spec"], record["fit"]
        status, area = fit.get("status"), fit.get("area")
        resolved = status in ("CONTACT", "GAP") and area is not None
        finite = resolved and _valid_result(fit)
        if s["kind"] == "core" and s["gap_ratio"] == 0 and finite:
            touching[(s["dx"], s["radius"], s["normal"], s["shift"])] = area
        record["resolved"] = bool(finite)
    for record in records:
        s, fit, truth = record["spec"], record["fit"], record["truth"]
        area = fit.get("area")
        ok = not record["operational_error"]
        if s["kind"] == "off_model":
            passed = ok and fit.get("status") == "UNRESOLVED" and _valid_result(fit)
            rows.append(dict(case_id=s["case_id"], kind=s["kind"], passed=bool(passed)))
            continue
        zero = touching.get((s["dx"], s["radius"], s["normal"], s["shift"]))
        metric = None
        if record["resolved"]:
            metric = abs(area / truth["area"] - 1) if s["gap_ratio"] == 0 else area / zero if zero else None
        bound = gates["area_relative"] if s["gap_ratio"] == 0 else gates["gap_retention"]
        required_status = "CONTACT" if s["gap_ratio"] == 0 else "GAP"
        passed = ok and fit.get("status") == required_status and metric is not None and metric <= bound and truth.get("supplied_face_passed") is True
        row = dict(case_id=s["case_id"], kind=s["kind"], resolved=record["resolved"],
                   metric="relative_area_error" if s["gap_ratio"] == 0 else "gap_retention",
                   value=metric, passed=bool(passed))
        if record["resolved"]:
            ratio = area / (math.pi * s["radius"] ** 2)
            row["half_time_ratio"] = 1 / ratio if s["gap_ratio"] == 0 and ratio > 0 else None
            row["false_contrast_loss"] = -math.expm1(-math.log(2) * ratio) if s["gap_ratio"] > 0 else None
        rows.append(row)
    core = [r for r in rows if r["kind"] == "core"]
    off = [r for r in rows if r["kind"] == "off_model"]
    mesh, poses = [], []
    touch_records = [r for r in records if r["spec"]["kind"] == "core" and r["spec"]["gap_ratio"] == 0]
    for radius in config["radii"]:
        for normal in config["normals"]:
            for shift in config["shifts_voxels"]:
                selected = [r for r in touch_records if (r["spec"]["radius"], r["spec"]["normal"], r["spec"]["shift"]) == (radius, normal, shift)]
                values = [r["fit"]["area"] for r in sorted(selected, key=lambda r: r["spec"]["dx"]) if r["resolved"]]
                error = abs(values[1] / values[0] - 1) if len(values) == 2 and min(values) > 0 else None
                mesh.append(dict(radius=radius, normal=normal, shift=shift, relative_error=error,
                                 passed=error is not None and error <= gates["mesh_relative"]))
        for dx in config["spacings"]:
            selected = [r for r in touch_records if (r["spec"]["radius"], r["spec"]["dx"]) == (radius, dx)]
            values = [r["fit"]["area"] for r in selected if r["resolved"]]
            error = (max(values) - min(values)) / min(values) if len(values) == 8 and min(values) > 0 else None
            poses.append(dict(radius=radius, dx=dx, relative_error=error,
                              passed=error is not None and error <= gates["pose_relative"]))
    expected = {spec["case_id"]: spec for spec in fixture_specs(config)}
    complete = (len(records) == 144 and len(core) == 128 and len(off) == 16
                and len({r["spec"]["case_id"] for r in records}) == 144
                and all(r["spec"] == expected.get(r["spec"]["case_id"]) for r in records))
    return dict(complete=complete, n_core=len(core), n_off_model=len(off),
                core_resolved=sum(r["resolved"] for r in core),
                off_model_unresolved=sum(r["passed"] for r in off),
                operational_errors=sum(bool(r["operational_error"]) for r in records),
                cases=rows, mesh_and_sampling=mesh, pose_comparisons=poses,
                mesh_note="Voxel-relative offsets change physical shift with dx; this is mesh plus sampling, not pure mesh convergence.",
                conditional_profile_passed=bool(complete and all(r["passed"] for r in rows + mesh + poses)),
                developmental_promotion_allowed=False)


def prepare(output, config_path):
    """Create a new prospective run directory and hash every consumed source."""
    output, config_path = Path(output), Path(config_path).resolve()
    config = json.loads(config_path.read_text())
    specs = fixture_specs(config)
    sources = [Path(__file__).resolve(), ROOT / "embryo/contact_reconstruction.py",
               ROOT / "docs/contact_reconstruction.md", ROOT / "embryo/interface_contact_reference.py",
               ROOT / "embryo/doublet_calibration.py", ROOT / "embryo/surface_contact_screen.py",
               ROOT / "embryo/surface_contact_3d.py", config_path]
    pins = [dict(path=str(path), sha256=sha256(path)) for path in sources]
    from embryo.contact_reconstruction import protocol as candidate_protocol
    parameters = candidate_protocol()
    if config.get("candidate_parameters") and config["candidate_parameters"] != parameters:
        raise ValueError("Configured candidate parameters disagree with pinned decoder protocol")
    output.mkdir(parents=True, exist_ok=False)
    protocol = dict(created_utc=utcnow(), config=config, config_path=str(config_path), pins=pins,
                    fixtures=specs, candidate_parameters=parameters,
                    interpretation="conditional cylindrical-profile measurement audit; not generic contact recovery",
                    developmental_promotion_allowed=False)
    write_json(output / "protocol.json", protocol)
    write_json(output / "progress.json", dict(state="prepared", completed=0, total=len(specs), updated_utc=utcnow()))
    return protocol


def validate_pins(output):
    protocol = json.loads((Path(output) / "protocol.json").read_text())
    for pin in protocol["pins"]:
        if sha256(pin["path"]) != pin["sha256"]:
            raise ValueError(f"Frozen source changed: {pin['path']}")
    return protocol


def run(output, workers=4):
    """Resume validated per-case checkpoints; write aggregate only when complete."""
    output = Path(output)
    protocol = validate_pins(output)
    protocol_sha = sha256(output / "protocol.json")
    config, specs = protocol["config"], protocol["fixtures"]
    cases_dir = output / "cases"
    cases_dir.mkdir(exist_ok=True)
    records, pending = [], []
    for spec in specs:
        path = cases_dir / (spec["case_id"] + ".json")
        if path.exists():
            record = json.loads(path.read_text())
            if record.get("source_protocol_sha256") != protocol_sha or record["spec"] != spec:
                raise ValueError(f"Checkpoint protocol mismatch: {path}")
            records.append(record)
        else:
            pending.append(spec)
    started = time.monotonic()
    def progress(state):
        write_json(output / "progress.json", dict(state=state, completed=len(records), total=len(specs),
                   operational_errors=sum(bool(r["operational_error"]) for r in records),
                   run_wall_seconds=time.monotonic() - started, workers=workers,
                   source_protocol_sha256=protocol_sha, updated_utc=utcnow()))
    progress("running")
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futures = {pool.submit(evaluate_fixture, spec, config): spec for spec in pending}
        for future in as_completed(futures):
            spec = futures[future]
            try:
                record = future.result()
            except Exception as exc:
                message = f"{type(exc).__name__}: {exc}"
                record = dict(spec=spec, operational_error=message, fit=_unresolved(message),
                              truth=dict(area=None, category="unknown"), wall_seconds=None)
            record["source_protocol_sha256"] = protocol_sha
            write_json(cases_dir / (spec["case_id"] + ".json"), record)
            records.append(record)
            progress("running")
    records.sort(key=lambda r: r["spec"]["case_id"])
    result = dict(source_protocol_sha256=protocol_sha, candidate_parameters=protocol["candidate_parameters"],
                  source_pins=protocol["pins"], reviewed_utc=utcnow(), summary=summarize(records, config))
    write_json(output / "review.json", result)
    progress("complete")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("prepare")
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--config", type=Path, required=True)
    p = sub.add_parser("run")
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.command == "prepare":
        result = prepare(args.output, args.config)
        print(json.dumps(dict(state="prepared", cases=len(result["fixtures"]))))
    else:
        if args.workers < 1:
            parser.error("workers must be positive")
        result = run(args.output, args.workers)
        print(json.dumps({key: result["summary"][key] for key in ("complete", "conditional_profile_passed", "developmental_promotion_allowed")}))


if __name__ == "__main__":
    main()
