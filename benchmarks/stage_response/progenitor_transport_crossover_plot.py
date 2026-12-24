"""Cohort figures for the registered common-state transport crossover.

All points represent preparations, not independent cells. The strict-band
panels complement the continuous readout; crossing a band is not state erasure.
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


CONTEXT_NAMES = {"shared": "Shared pool", "ring": "Ring", "degree_six": "Degree six"}
CONTEXT_COLORS = {"shared": "#5b6776", "ring": "#187d9e", "degree_six": "#bb6541"}
BAND_NAMES = ["N", "G", "Coactive", "Other"]


def _save(fig, root, stem):
    for suffix in ("png", "svg"):
        fig.savefig(root / f"{stem}.{suffix}", dpi=200, facecolor="white")
    plt.close(fig)


def plot(root):
    """Write two figures from saved results without changing scientific data."""
    root = Path(root)
    cfg = json.loads((root / "registration.json").read_text())
    result = json.loads((root / "result.json").read_text())
    status_note = ""
    if not result.get("numerical_pass", False):
        status_note = "PROVISIONAL — registered numerical qualification failed\n"
    else:
        audit_path = root / "independent_audit.json"
        if not audit_path.exists() or not json.loads(audit_path.read_text()).get("qualified", False):
            status_note = "PROVISIONAL — independent qualification incomplete\n"
    with np.load(root / "initial.npz", allow_pickle=False) as z:
        initial = dict(z)
    with np.load(root / "arrays.npz", allow_pickle=False) as z:
        window = z["window_GN"].copy()
    contexts = cfg["contexts"]
    total = cfg["populations"]
    readtimes = np.asarray(cfg["readout_times"], float)
    donor_codes = np.asarray(result["donor_codes"], int)
    codes = np.asarray(result["codes"], int)
    distance = np.asarray(result["gn_to_shared"], float)
    opposing = np.asarray(result["opposing"], bool)
    retained = np.asarray(result["retained"], bool)
    source_opposing = ((donor_codes == 0).sum(-1) >= 2) & ((donor_codes == 1).sum(-1) >= 2)
    if distance.shape != (2, len(readtimes), len(contexts), total):
        raise ValueError("Unexpected saved continuous-readout shape")
    if window.shape != (2, len(readtimes), len(contexts), total, cfg["cells"], 2):
        raise ValueError("Unexpected saved marker-window shape")
    if int(source_opposing.sum()) != result["source_opposing_count"]:
        raise ValueError("Source-pattern denominator disagrees with saved result")

    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.titlesize": 11, "axes.labelsize": 10,
        "svg.fonttype": "none", "savefig.bbox": "tight",
    })
    fig, axes = plt.subplots(2, 2, figsize=(11.6, 8.4), constrained_layout=True)
    local = [c for c, name in enumerate(contexts) if name != "shared"]
    jitter = np.linspace(-0.14, 0.14, total)
    # A deterministic, fixed preparation order gives every preparation the same
    # horizontal displacement in all panels. No outcome-selected illustration.
    ymax = max(0.04, float(distance.max()) * 1.26)
    for ti, ax in enumerate(axes[0]):
        for xi, ci in enumerate(local):
            name = contexts[ci]
            values = distance[0, ti, ci]
            se = values.std(ddof=1) / np.sqrt(total)
            mean = values.mean()
            coarse_mean = distance[1, ti, ci].mean()
            ax.scatter(xi + jitter, values, s=22, c=CONTEXT_COLORS[name], alpha=0.5,
                       edgecolors="none", zorder=2)
            ax.errorbar(xi, mean, yerr=se, color="#202a34", marker="o",
                        markersize=6, capsize=5, linewidth=1.5, zorder=4)
            ax.scatter(xi, coarse_mean, marker="D", s=65, facecolors="none",
                       edgecolors="#202a34", linewidths=1.1, zorder=5)
            ax.text(xi, ymax * 0.93, f"{mean:.3f} ± {se:.3f}", ha="center", fontsize=9)
        ax.axhline(0.03, ls=":", lw=1.1, color="#858b93")
        ax.set(xticks=range(len(local)), xticklabels=[CONTEXT_NAMES[contexts[c]] for c in local],
               xlim=(-0.55, len(local) - 0.45), ylim=(-0.002, ymax),
               title=f"{'A' if ti == 0 else 'B'}  Context effect at elapsed {readtimes[ti]:g}",
               ylabel="RMS normalized G/N difference\nfrom matched shared continuation")
        ax.grid(axis="y", alpha=0.15)
    handles = [
        Line2D([], [], ls="none", marker="o", color="#8b939b", markersize=5,
               label="Individual preparation"),
        Line2D([], [], color="#202a34", marker="o", markersize=5, label="Fine mean ± SE"),
        Line2D([], [], ls="none", marker="D", markerfacecolor="none", color="#202a34",
               markersize=6, label="Coarse mean"),
        Line2D([], [], ls=":", color="#858b93", label="Declared effect floor (0.03)"),
    ]
    axes[0, 0].legend(handles=handles, loc="upper left", bbox_to_anchor=(0, -0.13),
                      frameon=False, fontsize=8, ncol=2)

    ax = axes[1, 0]
    times = np.r_[0, readtimes]
    for ci, name in enumerate(contexts):
        fine_counts = np.r_[source_opposing.sum(), opposing[0, :, ci].sum(-1)]
        coarse_counts = np.r_[source_opposing.sum(), opposing[1, :, ci].sum(-1)]
        ax.plot(times, fine_counts, "o-", lw=1.7, color=CONTEXT_COLORS[name],
                markersize=5, label=CONTEXT_NAMES[name])
        ax.scatter(times, coarse_counts, s=64, facecolors="none",
                   edgecolors=CONTEXT_COLORS[name], linewidths=1, zorder=4)
    ax.set(xticks=times, xlabel="Elapsed time after context switch",
           ylabel=f"Preparations with opposing bands (of {total})",
           ylim=(-0.7, total + 0.9), title="C  Strict-band pattern at each readout")
    ax.set_yticks(np.arange(0, total + 1, 4))
    ax.grid(axis="y", alpha=0.15)
    ax.legend(frameon=False, fontsize=9, loc="best")

    ax = axes[1, 1]
    # All categories use all preparations. A donor-pattern preparation that
    # returns only at the final readout is explicitly not counted as retained.
    category_colors = ["#278b70", "#d79a67", "#487eb0", "#d6dce2"]
    category_labels = ["Retained at both readouts", "Source pattern; not retained",
                       "Late formation by final readout", "No source/final pattern"]
    values = []
    for ci in range(len(contexts)):
        keep = retained[0, ci]
        late = (~source_opposing) & opposing[0, -1, ci]
        values.append([keep.sum(), (source_opposing & ~keep).sum(), late.sum(),
                       ((~source_opposing) & ~opposing[0, -1, ci]).sum()])
    values = np.asarray(values, int)
    if not np.all(values.sum(-1) == total):
        raise ValueError("Cohort outcome categories do not partition all preparations")
    base = np.zeros(len(contexts))
    for bi, label in enumerate(category_labels):
        ax.bar(np.arange(len(contexts)), values[:, bi], bottom=base, width=0.62,
               color=category_colors[bi], label=label)
        for ci, count in enumerate(values[:, bi]):
            if count:
                ax.text(ci, base[ci] + count / 2, str(count), va="center", ha="center",
                        fontsize=10, color="white" if bi in (0, 2) else "#202a34")
        base += values[:, bi]
    ax.set(xticks=range(len(contexts)), xticklabels=[CONTEXT_NAMES[c] for c in contexts],
           ylabel="Number of preparations", ylim=(0, total + 0.8),
           title="D  Maintenance and late formation")
    ax.set_yticks(np.arange(0, total + 1, 4))
    ax.legend(loc="upper left", bbox_to_anchor=(-0.01, -0.13), frameon=False,
              fontsize=8, ncol=2)
    fig.suptitle(status_note + "Matched chemical states, three subsequent transport contexts\n"
                 f"All {total} matched preparations; noise off; source physical time = {cfg['source']['time']:g}",
                 fontsize=13)
    fig.supxlabel("Opposing pattern: ≥2 N-band and ≥2 G-band cells. Retained: source and both later readouts.\n"
                  f"Source opposing-pattern denominator: {source_opposing.sum()}/{total}. "
                  "Bands describe chemical profiles, not validated cell identities.", fontsize=9)
    _save(fig, root, "progenitor-transport-crossover-summary")

    p = cfg["parameters"]
    bounds = np.array([(p["vsg1"] + p["vsg2"]) / p["kdg"],
                       (p["vsn1"] + p["vsn2"]) / p["kdn"]])
    fig, axes = plt.subplots(1, len(contexts), figsize=(12.8, 5.2), constrained_layout=True)
    for ci, name in enumerate(contexts):
        if result["rows"][ci]["context"] != name:
            raise ValueError("Stored context order does not match the protocol")
        transitions = np.asarray(result["rows"][ci]["steps"][0]["transitions"], int).sum(0)
        if transitions.shape != (4, 4) or transitions.sum() != total * cfg["cells"]:
            raise ValueError("Unexpected saved cell transition table")
        totals = transitions.sum(-1)
        fractions = np.divide(transitions, totals[:, None], out=np.zeros((4, 4)),
                              where=totals[:, None] > 0)
        image = axes[ci].imshow(fractions, vmin=0, vmax=1, cmap="Blues", aspect="equal")
        for before in range(4):
            for after in range(4):
                axes[ci].text(after, before, str(transitions[before, after]) if totals[before] else "—",
                              ha="center", va="center", fontsize=10,
                              color="white" if fractions[before, after] > 0.55 else "#202a34")
        gone_other = (donor_codes == 1) & (codes[0, -1, ci] == 3)
        num_other = int(gone_other.sum())
        if num_other:
            gn = (window[0, -1, ci][gone_other] / bounds).mean(0)
            note = f"G → Other: {num_other} cells; mean (g, n) = ({gn[0]:.3f}, {gn[1]:.3f})"
        else:
            note = "No donor G-band cells end in Other"
        axes[ci].set(title=CONTEXT_NAMES[name], xticks=np.arange(4), xticklabels=BAND_NAMES,
                     yticks=np.arange(4), yticklabels=[f"{band} (n={n})" for band, n in zip(BAND_NAMES, totals)],
                     xlabel=f"Band at elapsed {readtimes[-1]:g}")
        axes[ci].text(0.5, -0.23, note, transform=axes[ci].transAxes,
                      ha="center", va="top", fontsize=8)
        axes[ci].set_xticks(np.arange(-0.5, 4, 1), minor=True)
        axes[ci].set_yticks(np.arange(-0.5, 4, 1), minor=True)
        axes[ci].grid(which="minor", color="white", linewidth=1)
        axes[ci].tick_params(which="minor", bottom=False, left=False)
    axes[0].set_ylabel("Donor band (before the context switch)")
    fig.colorbar(image, ax=axes, shrink=0.65, label="Within-donor-band cell fraction")
    fig.suptitle(status_note + "Donor-to-final chemical-band transitions under each transport context\n"
                 "Numbers are pooled cell counts; n labels the source-row denominator", fontsize=13)
    fig.supxlabel(f"All {total} preparations, {cfg['cells']} cells each; fine timestep; "
                  "10-unit mean G/N profiles. Cells are nested within preparations.\n"
                  "g and n are production-bound-normalized G and N. Other is the band complement; "
                  "a band crossing is not chemical-state erasure.", fontsize=9)
    _save(fig, root, "progenitor-transport-crossover-transitions")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True, type=Path)
    plot(parser.parse_args().root)
