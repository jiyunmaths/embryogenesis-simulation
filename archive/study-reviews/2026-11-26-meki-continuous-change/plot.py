"""Plot the paired change-forecast errors for the three embryos."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

here = Path(__file__).resolve().parent
results = json.loads((here / "score.json").read_text())
fig, axes = plt.subplots(2, 2, figsize=(8.2, 5.4), sharex="col", sharey=True)
colors = ["#006F76", "#D67726", "#72519A"]
for row, (mode, calibration) in enumerate((("transported", "Entry-distribution transfer"),
                                            ("raw", "Direct raw-unit transfer"))):
    for col, marker in enumerate(("NANOG", "GATA6")):
        ax = axes[row, col]
        ax.axvline(0, color="#74808B", lw=1)
        for j, hour in enumerate(("8", "16")):
            measure = results["summaries"][mode][hour]["all"][marker]
            vals = measure["paired_gains"]
            y = 1 - j
            ax.plot([min(vals), max(vals)], [y, y], color="#BEC7CF", lw=1.2)
            for k, val in enumerate(vals):
                ax.scatter(val, y + (k - 1) * .085, c=colors[k], s=35, zorder=3)
            ax.scatter(measure["gain"], y - .22, c="#182C37", marker="D", s=30, zorder=3)
        ax.set_title(f"{marker} · {calibration}", fontsize=10, loc="left")
        ax.set_ylim(-.5, 1.4)
        ax.set_yticks([0, 1], ["16 h", "8 h"])
        ax.spines[["left","right","top"]].set_visible(False)
        ax.tick_params(axis="y",length=0)
        ax.grid(axis="x", color="#E4E8EB", lw=.6)
        ax.set_axisbelow(True)
fig.suptitle("Does the circuit reduce lineage forecast error?", x=.07, ha="left", fontsize=15)
handles = [Line2D([], [], marker="o", ls="", color=c, label=f"MEKi-{i}") for i,c in enumerate(colors,1)]
handles.append(Line2D([], [], marker="D", ls="", color="#182C37", label="Embryo mean"))
fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.5,.91), ncols=4, frameon=False)
fig.supxlabel("Baseline error minus circuit error (calibrated marker units)\nPositive values favor the circuit", fontsize=10)
fig.subplots_adjust(left=.08, right=.97, top=.76, bottom=.17, hspace=.48, wspace=.15)
fig.savefig(here / "paired_errors.png", dpi=180, bbox_inches="tight")
