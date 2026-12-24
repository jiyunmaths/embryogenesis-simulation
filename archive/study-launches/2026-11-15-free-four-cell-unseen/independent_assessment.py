"""Read-only structural and numerical review of the registered unseen panel.

This is a supplementary reader, not the full independent parent mechanics audit.
It does not execute mechanics or recreate the quadratic-rim and collision tests.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import numpy as np

REPO = Path(__file__).resolve().parents[3]
EXPECTED_CASES = {f"n{n}_{clock}" for n in (6, 9, 12) for clock in ("base", "refined")}
REPLACED = {"raw_facet_rim_force_rms_scaled", "late_rms_speed_scaled"}
CASE_KEYS = set("""interface_area_relative free_area_relative total_energy_relative sphere_radius_relative fitted_young_angle_absolute raw_facet_rim_force_rms_scaled triple_angle_rms sphere_rms_scaled interface_planarity_rms_scaled envelope_axis_ratio volume_relative late_rms_speed_scaled late_energy_span_relative whole_budget_relative minimum_triangle_quality maximum_gram_condition pressure_relative pressure_spread_relative initial_distortion endpoint_energy_identity triangle_area edge_length finite_saved_states endpoint_volume_rate horizon local_energy_accounting no_shape_projection energy_nonincreasing positive_whole_loss mesh_poststep_energy_nonincreasing no_mesh_map_failure mesh_map_count cumulative_mesh_energy_initial cumulative_mesh_energy_work cumulative_mesh_patch_area""".split())
PAIR_KEYS = set("""actual_clock endpoint_energy endpoint_area endpoint_angle endpoint_position_diagnostic_only endpoint_radius endpoint_volume transient_energy transient_free_area transient_interface_area transient_position_diagnostic_only same_sample_times same_cell_topology identical_initial""".split())
MESH_KEYS = set("""interface_area_relative_decreases total_energy_relative_decreases sphere_radius_relative_decreases fitted_young_angle_absolute_decreases medium_fine_energy medium_fine_free_area medium_fine_interface_area medium_fine_radius medium_fine_angle""".split())


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def finite(x):
    if isinstance(x, dict):
        return all(finite(v) for v in x.values())
    if isinstance(x, list):
        return all(finite(v) for v in x)
    return not isinstance(x, (float, int)) or math.isfinite(x)


def decision(protocol, result):
    """Recompute aggregate and replacement tests from declared reported metrics."""
    issues = []
    try:
        summary, extra, recorded = result["harness_summary"], result["corrected"], result["decision"]
        rows = summary["cases"]
        ids = [r["spec"]["case_id"] for r in rows]
        if len(ids) != 6 or set(ids) != EXPECTED_CASES:
            issues.append("case identities are missing, duplicated, or unexpected")
        by_id = {r["spec"]["case_id"]: r for r in rows}
        pairs = summary["paired_clock_checks"]
        pair_ids = [p["subdivisions"] for p in pairs]
        if len(pair_ids) != 3 or set(pair_ids) != {6, 9, 12}:
            issues.append("paired-clock identities are missing, duplicated, or unexpected")
        if set(extra) != EXPECTED_CASES:
            issues.append("corrected case identities mismatch")
        case_pass = []
        rules = protocol["replacement_gates"]
        for cid in sorted(EXPECTED_CASES):
            if cid not in by_id or cid not in extra:
                case_pass.append(False)
                continue
            row, e = by_id[cid], extra[cid]
            n = cid.split("_")[0][1:]
            checks = row.get("checks") or {}
            if set(checks) != CASE_KEYS or any(type(v) is not bool for v in checks.values()):
                issues.append(f"{cid}: missing, unexpected or non-boolean original gates")
            if not row.get("trajectory_complete") or row.get("operational_error") is not None:
                issues.append(f"{cid}: path incomplete or operational error")
            if not finite(row.get("metrics", {})) or not finite(e):
                issues.append(f"{cid}: non-finite metrics")
            replacement = {
                "quadratic_rim": bool(e.get("complete") and e["quadratic_max"] <= rules["quadratic_rim_limits"][n]),
                "remaining_speed": bool(e.get("complete") and e["remaining_max"] <= rules["remaining_speed_max"]),
                "exact_embedding": bool(e.get("complete") and e["nonlocal_total"] == 0),
                "exact_clock": bool(e.get("complete") and abs(e["exact_interval_sum_error"]) <= rules["exact_clock_absolute"]),
                "reconstruction": bool(e.get("complete") and e["reconstruction_energy_relative_max"] <= rules["reconstruction_relative"] and e["reconstruction_volume_relative_max"] <= rules["reconstruction_relative"]),
            }
            if recorded["per_case"][cid]["replacement"] != replacement:
                issues.append(f"{cid}: replacement decision differs")
            complete = row.get("trajectory_complete") is True and row.get("operational_error") is None
            passed = complete and set(checks) == CASE_KEYS and all(checks[k] is True for k in CASE_KEYS - REPLACED) and all(replacement.values())
            if recorded["per_case"][cid]["complete"] != complete or recorded["per_case"][cid]["passed"] != passed:
                issues.append(f"{cid}: recorded case decision differs")
            case_pass.append(passed)
        for pair in pairs:
            checks = pair.get("checks") or {}
            if set(checks) != PAIR_KEYS or any(type(v) is not bool for v in checks.values()):
                issues.append(f"n{pair.get('subdivisions')}: paired gate coverage invalid")
            if pair.get("passed") != bool(checks and all(checks.values())):
                issues.append(f"n{pair.get('subdivisions')}: paired decision differs")
        mesh = summary["mesh_checks"]
        if set(mesh) != MESH_KEYS or any(type(v) is not bool for v in mesh.values()):
            issues.append("mesh gate coverage invalid")
        vals = [extra.get(f"n{n}_refined", {}).get("quadratic_max", float("nan")) for n in (6, 9, 12)]
        trend = vals[0] > vals[1] > vals[2]
        paired = len(pair_ids) == 3 and set(pair_ids) == {6, 9, 12} and all(p.get("passed") is True for p in pairs)
        mesh_ok = set(mesh) == MESH_KEYS and all(v is True for v in mesh.values())
        qualified = len(case_pass) == 6 and all(case_pass) and paired and mesh_ok and trend and not issues
        if recorded["qualified"] != qualified:
            issues.append("overall recorded qualification differs from independently reconstructed decision")
        return {"integrity_pass": not issues, "reconstructed_qualified": qualified, "issues": issues,
                "paired_clock_passed": paired, "mesh_checks_passed": mesh_ok, "quadratic_trend_decreasing": trend}
    except (KeyError, TypeError, ValueError, IndexError) as error:
        return {"integrity_pass": False, "reconstructed_qualified": False, "issues": issues + [f"malformed result: {error}"]}


def audit(root, registration, report):
    root, registration, report = map(Path, (root, registration, report))
    if report.exists():
        raise FileExistsError("Refusing to overwrite audit report")
    protocol = json.loads(registration.read_text())
    result_path = root / "result.json"
    result, receipt = json.loads(result_path.read_text()), json.loads((root / "receipt.json").read_text())
    config = json.loads((root / "resolved_config.json").read_text())
    assessed = decision(protocol, result)
    issues = assessed["issues"]
    expected_registration = "c6fad2c5b9a89ae4be477e1b9c34e0758bb69e1add2ec455cdac2e9d055e89d3"
    if sha(registration) != expected_registration or sha(root / "registration.json") != expected_registration or result.get("registration_sha256") != expected_registration:
        issues.append("registration hash mismatch")
    if receipt.get("result_sha256") != sha(result_path) or receipt.get("qualified") != result["decision"]["qualified"]:
        issues.append("result receipt hash or decision mismatch")
    for name, digest in {**protocol["sources"], **protocol["frozen_inputs"]}.items():
        path = Path(name) if Path(name).is_absolute() else REPO / name
        if not path.is_file() or sha(path) != digest:
            issues.append(f"source or input pin mismatch: {name}")
        if not Path(name).is_absolute():
            frozen = root / "source" / name
            if not frozen.is_file() or sha(frozen) != digest:
                issues.append(f"archived source mismatch: {name}")
    case_results = {}
    for row in result["harness_summary"]["cases"]:
        cid = row["spec"]["case_id"]
        if cid not in EXPECTED_CASES:
            continue
        case_receipt = root / "cases" / (cid + ".json")
        if not case_receipt.is_file() or json.loads(case_receipt.read_text()) != row:
            issues.append(f"{cid}: case receipt disagrees with aggregate")
        for key, value in row.get("metrics", {}).items():
            if key not in config["gates"]:
                continue
            threshold = config["gates"][key]
            if isinstance(threshold, list):
                threshold = threshold[row["spec"]["mesh_index"]]
            expected = value >= threshold if key == "minimum_triangle_quality" else value <= threshold
            if row.get("checks", {}).get(key) is not expected:
                issues.append(f"{cid}: reported {key} gate differs from metric and registered threshold")
        path = root / "cases" / (cid + ".npz")
        if not path.is_file() or sha(path) != row.get("arrays_sha256"):
            issues.append(f"{cid}: raw-array hash mismatch")
            continue
        with np.load(path, allow_pickle=False) as z:
            required = ("times", "states", "vertices", "sample_energy", "sample_volumes", "target_volumes", "diag__accepted_dt", "final_time")
            if not all(k in z and np.all(np.isfinite(z[k])) for k in required):
                issues.append(f"{cid}: missing or non-finite required raw array")
                continue
            t, dt = z["times"], z["diag__accepted_dt"]
            clock = float(sum((Fraction(float(x)) for x in dt), Fraction(0)) - Fraction(protocol["horizon"]))
            late = int(np.count_nonzero(t >= protocol["late_window"][0]))
            valid = (bool(z["complete"]) and len(t) == 721 and late == 41 and np.all(np.diff(t) > 0) and np.all(dt > 0)
                     and abs(clock) <= protocol["replacement_gates"]["exact_clock_absolute"]
                     and abs(float(z["final_time"]) - protocol["horizon"]) <= 1e-10
                     and np.array_equal(z["states"], z["vertices"])
                     and np.all(z["sample_energy"] > 0) and np.all(z["target_volumes"] > 0))
            case_results[cid] = {"raw_valid": bool(valid), "exact_clock_error": clock, "saved_frames": len(t), "late_frames": late}
            if not valid:
                issues.append(f"{cid}: raw data numerical validity failed")
            if abs(clock - result["corrected"][cid]["exact_interval_sum_error"]) > 1e-15:
                issues.append(f"{cid}: saved clock differs from corrected report")
    assessed.update(integrity_pass=not issues, case_arrays=case_results,
                    limitations=["Aggregate reader uses producer's measured gates and corrected observables; it does not independently recompute force, surface position, collisions or quadratic-rim estimators.",
                                 "Collision checks apply only at saved frames; six paths represent one engineered fixed-topology preparation."])
    report.parent.mkdir(parents=True, exist_ok=True)
    report.write_text(json.dumps(assessed, indent=2, allow_nan=False) + "\n")
    return assessed


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", required=True)
    parser.add_argument("--registration", default=str(REPO / "docs/free_four_cell_unseen_protocol.json"))
    parser.add_argument("--report", required=True)
    args = parser.parse_args()
    output = audit(args.root, args.registration, args.report)
    print(json.dumps(output, indent=2))
    raise SystemExit(0 if output["integrity_pass"] else 1)
