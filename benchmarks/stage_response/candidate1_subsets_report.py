"""Summarize the nominated switches and plot independent-history confirmation counts."""
import json
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from benchmarks.stage_response import candidate1_subsets as study


def main():
    selection = study.read(study.DATA / "selection.json")
    confirmation = study.read(study.DATA / "confirmation.json")
    audit = study.read(study.DATA / "audit.json")
    assert audit["confirmation_sha256"] == study.sha(study.DATA / "confirmation.json")
    nominees = selection["nominations"]
    displayed = [
        (0, "Unchanged"),
        (study.FULL, "All 18 changes"),
        (nominees["size1_h24"], "vsn1"),
        (nominees["size2_h24"], "Kin2 + vsn1"),
        (nominees["size3_h24"], "Kag2 + Kin2 + vsn1"),
        (nominees["smallest_joint_on_path"], "Kaf + Kin2 + va + vsn1"),
        (nominees["backward_h24"], "Eight-change set"),
    ]
    assert set(nominees.values()) <= {m for m, _ in displayed}
    summary = {}
    for mask, label in displayed:
        row = audit["arms"][str(mask)]
        path = study.DATA / "confirmed" / f"{mask}.npz"
        assert row["sha256"] == study.sha(path)
        with np.load(path) as data:
            classes = data["cls"][0]
            n_cells = (classes == 0).sum(axis=-1)
            g_cells = (classes == 1).sum(axis=-1)
            hours = data["times"] * 2.3 / np.log(2)
            mixed = (n_cells >= 2) & (g_cells >= 2)
            uninterrupted = int(mixed[:, study.H24:study.H40 + 1].all(axis=1).sum())
            assert uninterrupted == confirmation["stats"][str(mask)][0]["continuous"]
            summary[label] = dict(
                parameters=row["names"],
                mixed_at_24=int(mixed[:, study.H24].sum()),
                mixed_at_40=int(mixed[:, study.H40].sum()),
                mixed_at_every_reading=uninterrupted,
                any_GATA6_dominant_by_8h=int((g_cells[:, hours <= 8] > 0).any(axis=1).sum()),
                median_NANOG_dominant_at_40=float(np.median(n_cells[:, study.H40])),
                median_GATA6_dominant_at_40=float(np.median(g_cells[:, study.H40])),
            )
    review = study.REVIEW
    (review / "selected_outcomes.json").write_text(json.dumps(summary, indent=2) + "\n")
    fig, axes = plt.subplots(1, 2, figsize=(9.0, 4.6), sharey=True)
    y = np.arange(len(displayed))
    for ax, deadline, color in zip(axes, ("24", "40"), ("#176886", "#984e28")):
        windows = [audit["arms"][str(m)]["windows"][deadline] for m, _ in displayed]
        successes = np.array([w["n"] for w in windows])
        intervals = np.array([w["wilson"] for w in windows]) * 48
        for j, (lo, hi) in enumerate(intervals):
            ax.plot([lo, hi], [j, j], lw=2.2, color=color)
        ax.scatter(successes, y, s=38, color=color, zorder=3)
        for j, count in enumerate(successes):
            ax.text(52, j, str(count), va="center", ha="right", fontsize=9)
        ax.set(title=f"Near {deadline} hours", xticks=[0, 12, 24, 36, 48], xlim=(-2, 54))
        ax.spines[["left", "top", "right"]].set_visible(False)
        ax.grid(axis="x", color="#ddd", linewidth=0.6)
        ax.tick_params(axis="both", length=0)
        ax.set_axisbelow(True)
    axes[0].set_yticks(y, [label for _, label in displayed])
    axes[0].invert_yaxis()
    fig.suptitle("Preparations with at least two cells of each marker state", fontsize=15)
    fig.supxlabel("Successful preparations out of 48  •  whiskers show 95% Wilson intervals",
                  fontsize=10, y=0.035)
    fig.subplots_adjust(left=0.25, right=0.99, bottom=0.15, top=0.83, wspace=0.09)
    fig.savefig(Path(study.ROOT) / "docs/figures/candidate1_subsets.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
