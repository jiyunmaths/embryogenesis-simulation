"""Reanalyse pinned contact fixtures; no mechanics or chemistry fit is run.

Run with the project Python and --output <directory>. See
docs/mechanics_contact_scorecard.md for interpretation and stopping rules.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.linalg import expm


ROOT = Path(__file__).resolve().parents[1]
SOURCES = {
    "target": (
        "archive/study-runs/2026-11-08-doublet-calibration/experimental_target.json",
        "e44a472d0153708197a83e3308c8c47266af70e9e7c7fa88a49cac3960558ffa",
    ),
    "fixtures": (
        "archive/study-runs/2026-11-08-doublet-calibration/contact_preflight.json",
        "632bf71dec8a70f7cf27270e5720fda2a24216922c2733c42cec36090c4533a2",
    ),
    "mechanics": (
        "archive/study-reviews/2026-11-08-doublet-calibration/mechanical_review.json",
        "caf0e8244a878e2c1092161e6975e3e16afaf6acfec337a83fb27acf5ee1e3e7",
    ),
    "contact_review": (
        "archive/study-reviews/2026-11-08-doublet-calibration/contact_review.json",
        "79fc3099fe3e62aacf8d193e5b2b61575c1582fc4b00af565cc7c6ec5a1df172",
    ),
}
AREA_TOL = 0.05  # Existing doublet_calibration.md limits, not fitted here.
GAP_RETENTION_TOL = 0.01
ALGEBRA_TOL = 1e-12
ESTIMATORS = ("overlap_area", "rim_half", "dominance")


def load_sources():
    inputs, manifest = {}, {}
    for name, (relative, expected) in SOURCES.items():
        raw = (ROOT / relative).read_bytes()
        actual = hashlib.sha256(raw).hexdigest()
        if actual != expected:
            raise ValueError(f"Pinned input changed: {relative}")
        inputs[name] = json.loads(raw)
        manifest[name] = {"path": relative, "sha256": actual}
    if inputs["contact_review"]["manufactured"] != inputs["fixtures"]:
        raise ValueError("Archived contact review and fixture inputs disagree")
    return inputs, manifest


def analyse(inputs, manifest):
    volumes = np.array([1.0, 2.0])
    initial = np.array([1.0, 0.0])
    permeability = 1.0
    mean = float(volumes @ initial / volumes.sum())
    mass0 = float(volumes @ initial)
    cases = inputs["fixtures"]["cases"]
    if len(cases) != 16:
        raise ValueError("Expected the registered 16 manufactured fixtures")
    touching = {(c["radius"], c["dx"]): c for c in cases if c["gap_over_epsilon"] == 0}
    rows = []
    max_error = max_mass_error = max_reference_error = 0.0
    minimum_concentration = math.inf
    comparison_count = reference_count = 0
    for case in cases:
        true_area = math.pi * case["radius"] ** 2
        reference_half_time = math.log(2) / (permeability * true_area * np.sum(1 / volumes))
        for name in ESTIMATORS:
            area = float(case["areas"][name])
            area0 = float(touching[case["radius"], case["dx"]]["areas"][name])
            if not math.isfinite(area) or area < 0 or not math.isfinite(area0) or area0 <= 0:
                raise ValueError("Invalid area in pinned fixture")
            ratio = area / true_area
            g = permeability * area
            generator = np.array([[-g / volumes[0], g / volumes[0]],
                                  [g / volumes[1], -g / volumes[1]]])
            rate = g * np.sum(1 / volumes)
            for half_times in (0.0, 0.25, 1.0, 2.0):
                time = half_times * reference_half_time
                q = (initial[0] - initial[1]) * math.exp(-rate * time)
                analytic = mean + q * np.array([volumes[1], -volumes[0]]) / volumes.sum()
                matrix = expm(generator * time) @ initial
                max_error = max(max_error, float(np.max(np.abs(matrix - analytic))))
                max_mass_error = max(max_mass_error, abs(float(volumes @ matrix) - mass0) / mass0)
                minimum_concentration = min(minimum_concentration, float(matrix.min()))
                comparison_count += 1
                if case["gap_over_epsilon"] > 0:
                    reference = expm(np.zeros((2, 2)) * time) @ initial
                    max_reference_error = max(max_reference_error, float(np.max(np.abs(reference - initial))))
                    reference_count += 1
            loss = -math.expm1(-math.log(2) * ratio)
            is_touch = case["gap_over_epsilon"] == 0
            # Every gap is compared to the *matched estimator's* zero-gap area
            # for the old gate, and to pi R^2 for the physical consequence.
            rows.append({
                "radius": case["radius"], "dx": case["dx"],
                "gap_over_epsilon": case["gap_over_epsilon"], "estimator": name,
                "true_touch_area": true_area, "estimated_area": area,
                "area_over_true_touch": ratio,
                "area_over_estimator_touch": area / area0,
                "true_touch_half_time_model_units": reference_half_time,
                "touch_half_time_ratio": 1 / ratio if is_touch and ratio > 0 else None,
                "contrast_loss_at_touch_half_time": loss,
                "false_contrast_loss": None if is_touch else loss,
                "false_amount_transferred": None if is_touch else float(np.prod(volumes) / volumes.sum() * (initial[0] - initial[1]) * loss),
                "existing_area_gate_passed": abs(ratio - 1) <= AREA_TOL if is_touch else None,
                "existing_gap_gate_passed": area / area0 <= GAP_RETENTION_TOL if not is_touch else None,
            })
    algebra = {
        "matrix_comparisons": comparison_count, "zero_flux_comparisons": reference_count,
        "max_concentration_error": max_error, "max_relative_amount_error": max_mass_error,
        "max_zero_flux_reference_error": max_reference_error,
        "minimum_concentration": minimum_concentration,
        "tolerance": ALGEBRA_TOL,
        "passed": bool(max_error <= ALGEBRA_TOL and max_mass_error <= ALGEBRA_TOL
                       and max_reference_error == 0 and minimum_concentration >= 0),
    }
    if not algebra["passed"]:
        raise ValueError(f"Transport algebra audit failed: {algebra}")
    target, mech = inputs["target"], inputs["mechanics"]
    return {
        "schema": "mechanics-contact-scorecard-v1",
        "created_utc": datetime.now(timezone.utc).isoformat(), "sources": manifest,
        "implementation_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "scope": "Saved-fixture reanalysis; no new developmental histories, fits, or mechanics trajectories",
        "assumptions": {"volumes": volumes.tolist(), "initial_concentrations": initial.tolist(),
                        "permeability": permeability, "conductance": "g=P*A; positive sharp gaps have zero direct-contact g",
                        "physical_time_calibrated": False},
        "existing_limits": {"relative_area_error_max": AREA_TOL,
                            "positive_gap_retention_inclusive_max": GAP_RETENTION_TOL,
                            "boundary_note": "Preserve original implementation <=0.01; registered prose says below 1%. No current fixture is at the boundary."},
        "derived_bounds_if_both_existing_gates_pass": {
            "touch_half_time_ratio_min": 1 / (1 + AREA_TOL),
            "touch_half_time_ratio_max": 1 / (1 - AREA_TOL),
            "false_contrast_loss_inclusive_max": -math.expm1(-math.log(2) * (1 + AREA_TOL) * GAP_RETENTION_TOL),
        },
        "calibration": {
            "unit": target["unit"], "n_embryos": target["n_embryos"], "n_sessions": target["n_sessions"],
            "alpha": target["alpha"], "alpha_bootstrap95": target["alpha_bootstrap95"],
            "prototype_gain": target["free_gain"], "prototype_gain_interval": target["gain_bootstrap95"],
            "sharp_angle_degrees": target["symmetric_angle"],
            "max_angle_residual_degrees": max(c["sharp_angle_max_residual"] for c in mech["paths"]),
            "max_mesh_angle_difference_degrees": max(c["angle_difference"] for c in mech["mesh"]),
            "max_clock_angle_difference_degrees": max(c["angle_difference"] for c in mech["paired"]),
            "mechanical_realization_passed": mech["mechanical_realization_passed"],
            "independent_experimental_validation": mech["independent_experimental_validation"],
        },
        "estimator_joint_physical_gate_passed": {
            name: all((r["existing_area_gate_passed"] if r["gap_over_epsilon"] == 0 else r["existing_gap_gate_passed"])
                      for r in rows if r["estimator"] == name) for name in ESTIMATORS
        },
        "algebra_validation": algebra, "cases": rows,
        "developmental_promotion_allowed": False,
        "stopping_decision": "Close the local-defect sweep. Contact accuracy and moving-material qualification remain blockers; no developmental promotion.",
    }


def plot(report, output):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    rows = [r for r in report["cases"] if r["radius"] == 0.2 and r["dx"] == 0.0105]
    time = np.linspace(0, 2, 201)
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.8), sharey=True, layout="constrained")
    labels = {"overlap_area": "Shell overlap", "rim_half": "Medium-0.5 rim", "dominance": "Dominance rim"}
    for ax, gap in zip(axes, (0.0, 1.0)):
        truth = 2 ** (-time) if gap == 0 else np.ones_like(time)
        ax.plot(time, truth, color="black", linestyle="--", label="Sharp-contact truth")
        for name in ESTIMATORS:
            row = next(r for r in rows if r["gap_over_epsilon"] == gap and r["estimator"] == name)
            ax.plot(time, 2 ** (-row["area_over_true_touch"] * time), label=labels[name])
        ax.set(title="Touching cells" if gap == 0 else "Gap = one interface width",
               xlabel="Time / true touching half-time", ylim=(0, 1.04), xlim=(0, 2))
        ax.grid(alpha=0.2)
    axes[0].set_ylabel("Remaining concentration contrast / initial contrast")
    axes[0].legend(fontsize=8)
    fig.suptitle("Known contact geometry: reproducible area estimates can bias exchange\nManufactured fixture; radius 0.2, grid spacing 0.0105; model units", fontsize=11)
    for extension in ("png", "pdf"):
        fig.savefig(output / f"contact-exchange-consequences.{extension}", dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    inputs, manifest = load_sources()
    report = analyse(inputs, manifest)
    args.output.mkdir(parents=True, exist_ok=False)
    (args.output / "report.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    plot(report, args.output)
    print(json.dumps({"output": str(args.output), "cases": len(report["cases"]),
                      "algebra": report["algebra_validation"],
                      "joint_gates": report["estimator_joint_physical_gate_passed"]}, indent=2))


if __name__ == "__main__":
    main()
