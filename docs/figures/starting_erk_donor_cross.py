"""Plot the observed outcome regions and the eight native starting ERK levels."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter
import numpy as np


def main():
    root = Path(__file__).resolve().parents[2]
    study = "2026-11-26-starting-erk-donor-cross"
    summary = json.loads((root/"archive/study-reviews"/study/"assessment.json").read_text())["fine"]
    spec = json.loads((root/"archive/study-launches"/study/"registration.json").read_text())
    colors = {"NANOG": "#236b98", "double_positive": "#cb7341"}
    labels = {"NANOG": "Recovered NANOG dominance", "double_positive": "Stayed double-positive"}
    lower, upper = summary["minimum"], summary["maximum"]
    fig, ax = plt.subplots(figsize=(9, 3.9), layout="constrained")
    row_labels = []
    for i, arm in enumerate(summary["arms"]):
        row_labels.append(f"{arm['nanog']} / {arm['receptor']}")
        transitions = arm["transitions"]
        state = transitions[0]["before"] if transitions else next(iter(arm["counts"]))
        left = lower
        for step in transitions:
            ax.plot([left, step["lower"]], [i, i], lw=11, solid_capstyle="butt", color=colors[state])
            ax.plot(step["upper"], i, "|", ms=16, mew=1.5, color="#252525", zorder=4)
            state, left = step["after"], step["upper"]
        ax.plot([left, upper], [i, i], lw=11, solid_capstyle="butt", color=colors[state])
    native = spec["panels"]["fine"]["observed_erk"]
    ax.plot(native, np.full(len(native), 4), "|", color="#292929", ms=11)
    ax.set_xlim(lower-0.000014, upper+0.000014)
    ax.set_ylim(4.55, -0.6)
    ax.set_yticks(range(5), row_labels+["Eight recipients"])
    ax.set_ylabel("Donor of NANOG / receptor")
    ax.set_xlabel("Starting active ERK (model units)")
    ax.xaxis.set_major_formatter(FormatStrFormatter("%.4f"))
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.set_title("Which starting ERK levels allow NANOG recovery?", loc="left", pad=10)
    handles = [Line2D([0], [0], lw=6, color=color, label=labels[key]) for key, color in colors.items()]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5,-0.23), ncol=2, frameon=False)
    fig.savefig(Path(__file__).with_suffix(".png"), dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
