"""Plot the endpoint constructions and independently simulated circuit crossings."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import TwoSlopeNorm


folder = Path(__file__).resolve().parent
record = json.loads((folder / "result.json").read_text())
pop = record["population"]
fig, (paths, times) = plt.subplots(1, 2, figsize=(10.4, 4.3), layout="constrained")
colors = ["#007c78", "#985323", "#666666"]
for (arm, route, label, style), color in zip([
    ("pulse", "NANOG_first", "Pulse, NANOG first", "-"),
    ("pulse", "GATA6_loss_first", "Pulse, GATA6 loss first", "--"),
    ("vehicle", "NANOG_first", "Vehicle", ":"),
], colors, strict=True):
    trace = pop["arms"][arm]["profiles"][route]
    paths.plot([p["hour"] for p in trace], [100*p["all"][1] for p in trace],
               style, color=color, linewidth=2.5, label=label)
means = pop["embryo_mean_fractions"]
paths.scatter([0, 2, 2], [100*means[key][1] for key in ("start", "pulse", "vehicle")],
              color="black", zorder=5, label="Measured embryo means")
paths.set(xlabel="Hours from late pulse or vehicle addition",
          ylabel="ICM cells expressing both markers (%)", xlim=(-.07, 2.07),
          ylim=(7, 28), xticks=[0, .5, 1, 1.5, 2], yticks=[10, 15, 20, 25])
paths.set_title("Two paths fit the same endpoints", loc="left", fontweight="bold")
paths.legend(frameon=False, fontsize=8.5, loc="lower left")
paths.spines[["right", "top"]].set_visible(False)

arm = record["circuit"]["arms"]["ideal_blockade"]
lags = np.subtract.outer(arm["G_loss_model_times"], arm["N_gain_model_times"])
norm = TwoSlopeNorm(vmin=-np.max(abs(lags)), vcenter=0., vmax=np.max(abs(lags)))
times.imshow(lags, cmap="BrBG", norm=norm, origin="lower")
for i, j in np.ndindex(3, 3):
    times.text(j, i, f"{lags[i,j]:+.2f}", ha="center", va="center", fontsize=12,
               color="white" if abs(lags[i,j])>2.6 else "#202020")
times.set(xticks=[0, 1, 2], yticks=[0, 1, 2], xticklabels=["25%", "50%", "75%"],
          yticklabels=["25%", "50%", "75%"], xlabel="NANOG detection threshold",
          ylabel="GATA6 detection threshold")
times.set_title("Which marker crosses first?", loc="left", fontweight="bold")
times.text(.5, -.22, "Lag in model time units\n+ NANOG first     − GATA6 loss first",
           transform=times.transAxes, ha="center", va="top", fontsize=9)
fig.savefig(folder / "marker_order.png", dpi=180, bbox_inches="tight")
