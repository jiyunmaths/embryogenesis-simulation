"""Show outcomes and forecast disagreements by history pair in the fresh cutoff exchange."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch, Rectangle
import numpy as np

root = Path(__file__).resolve().parents[2]
launch = root/"archive/study-launches/2026-11-25-fresh-cutoff-swap"
run = Path("/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fresh-cutoff-swap-v1")
with np.load(launch/"fine_predictions.npz") as design, np.load(run/"fine.npz") as sim:
    h, d, f = design["state_history"], design["donor_history"], design["native_ligand"]
    near_ids = set(h[design["near"]])
    ids = sorted(np.unique(h), key=lambda k: (np.median(f[h==k]),k))
    cls, simple = sim["marker"], design["cutoff"]
    assert np.array_equal(cls,design["joint"])
    grid = np.full((len(ids),len(ids)),4)
    for i,state in enumerate(ids):
        for j,ligand in enumerate(ids):
            if state == ligand:
                continue
            sel = (h==state)&(d==ligand)
            values = np.unique((cls[sel]==2).astype(int)+2*(simple[sel]!=cls[sel]))
            assert len(values)==1
            grid[i,j] = values.item()
    cut = json.loads((launch/"registration.json").read_text())["cutoff"]
    nlow = sum(np.median(f[h==k])<=cut for k in ids)

colors = ["#bad6eb","#ece8df","#186aa2","#a94337","#ffffff"]
fig, ax = plt.subplots(figsize=(8.6,7.2), layout="constrained")
ax.imshow(grid, cmap=ListedColormap(colors), vmin=-.5, vmax=4.5)
ax.set_xticks(range(len(ids)),ids,rotation=55,ha="right")
ax.set_yticks(range(len(ids)),ids)
ax.set_xticks(np.arange(len(ids)+1)-.5,minor=True)
ax.set_yticks(np.arange(len(ids)+1)-.5,minor=True)
ax.grid(which="minor",color="white",lw=1.05)
ax.tick_params(which="both",length=0)
ax.axvline(nlow-.5,color="#303030",ls="--",lw=1)
near = [i for i,k in enumerate(ids) if k in near_ids]
assert near==list(range(min(near),max(near)+1))
ax.add_patch(Rectangle((min(near)-.48,min(near)-.48),len(near)-.04,len(near)-.04,
                       fill=False,edgecolor="#222222",lw=1.6))
ax.set(xlabel="Ligand donor history (ordered by original ligand level)",ylabel="Intracellular state donor history")
ax.set_title("NANOG recovery after exchanging intracellular state and ligand",loc="left",fontweight="bold",pad=13)
labels=["Both predicted NANOG","Both predicted double-positive","Only full predictor identified NANOG",
        "Only full predictor identified double-positive","Same history, excluded"]
handles=[Patch(facecolor=c,edgecolor="#bbbbbb" if j==4 else "none",label=labels[j]) for j,c in enumerate(colors)]
ax.legend(handles=handles,loc="upper left",bbox_to_anchor=(1.015,.92),frameon=False,fontsize=8.5)
ax.text(1.025,.53,"Outline: primary window\nDashed line: ligand cutoff",transform=ax.transAxes,va="top",fontsize=9)
fig.savefig(Path(__file__).with_suffix(".png"),dpi=180,bbox_inches="tight")
