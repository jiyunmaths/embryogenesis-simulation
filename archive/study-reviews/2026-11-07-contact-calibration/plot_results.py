#!/usr/bin/env python3
"""Plot saved synthetic contact-calibration histories without integrating a model.

Usage:
    python archive/study-reviews/2026-11-07-contact-calibration/plot_results.py

Requires NumPy and Matplotlib. The source study and registered numerical gates
are not modified. Every curve is one deterministic preparation, not an embryo
history or an ensemble average.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


ROOT = Path(
    "/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/"
    "contact-force-20261107"
)
REPO = Path(__file__).resolve().parents[3]
BRANCHES = (
    ("repulsion_only", "Repulsion only: A=0, r=3", "#0072B2"),
    ("legacy", "Legacy amplitude: A=4, r=3", "#009E73"),
    ("area_scaled", "Area scaled: A=8, r=6", "#D55E00"),
    ("stronger", "Stronger attraction: A=32, r=3", "#CC79A7"),
)


def load_history(root: Path, key: str) -> list[dict]:
    history = json.loads((root / "cases" / key / "history.json").read_text())
    result = json.loads((root / "cases" / key / "result.json").read_text())
    if not result["complete"] or not result["passed"]:
        raise ValueError(f"Incomplete or numerically rejected source case: {key}")
    times = np.asarray([row["time"] for row in history])
    if len(history) != 41 or not np.all(np.diff(times) > 0):
        raise ValueError(f"Unexpected observation schedule: {key}")
    if not np.isclose(times[0], 0) or not np.isclose(times[-1], 3):
        raise ValueError(f"Unexpected duration: {key}")
    return history


def rhs_max(history: list[dict]) -> np.ndarray:
    return np.asarray([
        max(row["physical_rhs_effective"]["max_abs"],
            row["physical_rhs_visible"]["max_abs"])
        for row in history
    ])


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--output", type=Path,
                        default=REPO / "docs/images/contact-calibration-20261107.png")
    args = parser.parse_args()
    protocol = json.loads((args.root / "protocol.json").read_text())
    audit = json.loads((args.root / "review-execution.json").read_text())
    if not audit["complete"] or not audit["passed"]:
        raise ValueError("The independent saved-field audit must be complete and passed")
    isolated = load_history(args.root, "single_isolated_isolated_g160_fine")
    times = np.asarray([row["time"] for row in isolated])
    isolated_energy = np.asarray([row["energy"]["total"] for row in isolated])
    if np.any(isolated_energy <= 0):
        raise ValueError("Matched isolated reference has non-positive energy")
    # Registered geometry, clock, and threshold; intentionally do not fit them.
    config = protocol["config"]
    radius = config["radius"]
    force_limit = config["limits"]["force_candidate"]
    late_window = (config["end"] - config["limits"]["late_window"], config["end"])
    if (radius != 0.2 or config["interface_width"] != 0.0425
            or config["clocks"]["fine"] != 0.0009375 or force_limit != 1e-4):
        raise ValueError("Source protocol differs from the registered figure labels")
    with plt.rc_context({
        "font.family": "DejaVu Sans", "font.size": 10,
        "axes.titlesize": 12, "axes.labelsize": 11,
        "xtick.labelsize": 10, "ytick.labelsize": 10,
        "axes.spines.top": False, "axes.spines.right": False,
        "savefig.facecolor": "white", "figure.facecolor": "white",
    }):
        fig, axes = plt.subplots(1, 3, figsize=(15, 6.2))
        for branch, label, color in BRANCHES:
            for preparation, linestyle in (("tangent", "-"), ("overlap", "--")):
                key = f"doublet_{preparation}_{branch}_g160_fine"
                history = load_history(args.root, key)
                case_times = np.asarray([row["time"] for row in history])
                if not np.array_equal(times, case_times):
                    raise ValueError(f"Unmatched isolated-reference time points: {key}")
                if any(not row["axial_contour_geometry"]["resolved"] for row in history):
                    raise ValueError(f"Unresolved axial gap: {key}")
                gap = np.asarray([row["axial_contour_geometry"]["gap"]
                                  for row in history]) / radius
                energy = np.asarray([row["energy"]["total"] for row in history])
                excess = 100 * (energy - 2 * isolated_energy) / (2 * isolated_energy)
                values = (gap, excess, rhs_max(history))
                for ax, y in zip(axes, values):
                    if not np.isfinite(y).all():
                        raise ValueError(f"Nonfinite plotted values: {key}")
                    ax.plot(times, y, color=color, linestyle=linestyle, linewidth=1.9)

        axes[0].set_title("A   Isosurface gap", loc="left", fontweight="bold")
        axes[0].set_ylabel(r"Axial $\phi=0.5$ gap / $R$")
        axes[0].axhline(0, color="#777777", linewidth=0.8, zorder=0)
        axes[0].text(0.04, 0.05, "Positive gap: separated contours", transform=axes[0].transAxes,
                     fontsize=9, color="#444444")
        axes[1].set_title("B   Finite-time excess energy", loc="left", fontweight="bold")
        axes[1].set_ylabel(r"$100(E_{\rm pair}-2E_{\rm single})/(2E_{\rm single})$ (%)")
        axes[1].axhline(0, color="#777777", linewidth=0.8, zorder=0)
        axes[1].text(0.97, 0.94, "Matched isolated reference at each time", transform=axes[1].transAxes,
                     fontsize=9, color="#444444", ha="right")
        axes[2].set_title("C   Physical force residual", loc="left", fontweight="bold")
        axes[2].set_ylabel(r"$\max_{i,\mathbf{x}} |\partial_t\phi_i|$ (model time$^{-1}$)")
        axes[2].set_yscale("log")
        axes[2].plot(times, rhs_max(isolated), color="#666666", linewidth=1.5,
                     linestyle=(0, (2, 2)), label="Isolated control")
        axes[2].axhline(force_limit, color="#222222", linestyle=":", linewidth=1.4)
        axes[2].text(0.13, force_limit * 1.3, r"Registered screen: $10^{-4}$", fontsize=9)
        axes[2].text(0.97, 0.94, "Larger of visible / carry-reconstructed RHS", transform=axes[2].transAxes,
                     fontsize=8.7, color="#444444", ha="right")
        for ax in axes:
            ax.set_xlim(0, 3)
            ax.set_xlabel("Physical model time, t")
            ax.axvspan(*late_window, color="#777777", alpha=0.075, zorder=-1)
            ax.grid(axis="y", color="#D9DDE1", linewidth=0.6, alpha=0.7)
        axes[2].text(2.84, 0.69, "Late\nwindow", ha="center", fontsize=8, color="#666666")
        fig.suptitle("Thin-interface contact calibration", fontsize=18, fontweight="bold", y=0.98)
        fig.text(0.5, 0.915,
                 r"Saved grid-160, fine-clock paths ($\Delta t=0.0009375$, $\epsilon=0.0425$, $R=0.2$)",
                 ha="center", fontsize=11, color="#444444")
        handles = [Line2D([0], [0], color=color, linewidth=2.2, label=label)
                   for _, label, color in BRANCHES]
        handles.extend([
            Line2D([0], [0], color="#333333", linewidth=1.9, label="Tangent start"),
            Line2D([0], [0], color="#333333", linestyle="--", linewidth=1.9,
                   label="Overlapping start"),
            Line2D([0], [0], color="#666666", linestyle=(0, (2, 2)), linewidth=1.5,
                   label="Isolated control (C only)"),
        ])
        fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.075),
                   ncol=4, frameon=False, handlelength=2.4, columnspacing=1.7, fontsize=9.5)
        fig.text(0.5, 0.025,
                 "Eight deterministic synthetic doublet preparations and one isolated control; no ensemble or error bars.\n"
                 "Negative excess energy is not proof of binding; all doublets exceed the registered late-force screen.",
                 ha="center", fontsize=9, color="#444444", linespacing=1.45)
        fig.subplots_adjust(left=0.065, right=0.985, bottom=0.28, top=0.84, wspace=0.3)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(args.output, dpi=180)
        plt.close(fig)
    print(json.dumps({"output": str(args.output), "source_paths": 9,
                      "observations_per_path": len(times), "new_integration": False,
                      "audit_schema": audit["schema"], "protocol_schema": protocol.get("schema")}, indent=2))


if __name__ == "__main__":
    main()
