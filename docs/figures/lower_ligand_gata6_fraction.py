"""Display the first tested persistent GATA6 fraction for every selected pairing."""
from pathlib import Path
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import numpy as np

root=Path(__file__).resolve().parents[2]
path=root/"archive/study-reviews/2026-11-26-lower-ligand-gata6-fraction/pair_thresholds.csv"
with path.open() as f:
    rows=list(csv.DictReader(f))
recipients=sorted({int(r["recipient_history"]) for r in rows})
donors=sorted({int(r["donor_history"]) for r in rows})
grid=np.full((len(recipients),len(donors)),np.nan)
for r in rows:
    grid[recipients.index(int(r["recipient_history"])),donors.index(int(r["donor_history"]))]=float(r["pass_pct"])
cmap=plt.get_cmap("viridis").copy()
cmap.set_bad("#f2f2f0")
norm=Normalize(5*np.floor(np.nanmin(grid)/5),5*np.ceil(np.nanmax(grid)/5))
fig,ax=plt.subplots(figsize=(11,4.9),layout="constrained")
im=ax.imshow(np.ma.masked_invalid(grid),aspect="auto",cmap=cmap,norm=norm)
for i,j in zip(*np.nonzero(np.isfinite(grid)),strict=True):
    value=grid[i,j]
    col=cmap(norm(value))[:3]
    linear=[v/12.92 if v<=.04045 else ((v+.055)/1.055)**2.4 for v in col]
    luminance=np.dot(linear,[.2126,.7152,.0722])
    ax.text(j,i,f"{value:.2f}",ha="center",va="center",fontsize=8.5,
            color="black" if luminance>.18 else "white")
ax.set(xticks=range(len(donors)),xticklabels=donors,yticks=range(len(recipients)),yticklabels=recipients,
       xlabel="Donor history",ylabel="Recipient history")
ax.set_xticks(np.arange(len(donors)+1)-.5,minor=True)
ax.set_yticks(np.arange(len(recipients)+1)-.5,minor=True)
ax.grid(which="minor",color="white",lw=1.3)
ax.tick_params(which="both",length=0)
ax.set_title("Starting GATA6 needed to stay double-positive for 1,111 hours",loc="left",fontsize=14,pad=12)
fig.colorbar(im,ax=ax,pad=.02,label="Percent of donor–recipient GATA6 gap")
ax.text(0.,-.2,"Fine formation inputs. Blank cells are outside the 56 selected pairings.",transform=ax.transAxes,fontsize=9)
fig.savefig(Path(__file__).with_suffix(".png"),dpi=180,bbox_inches="tight")
