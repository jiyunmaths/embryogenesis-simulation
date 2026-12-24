"""Draw the observed persistent double-positive outcomes for all matched donors and recipients."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np

root=Path(__file__).resolve().parents[2]
with (root/"archive/study-reviews/2026-11-26-lower-ligand-double-swap/pairs.csv").open() as f:
    rows=list(csv.DictReader(f))
recipients=sorted({int(r["recipient_history"]) for r in rows})
donors=sorted({int(r["donor_history"]) for r in rows})
patterns={(1,1,1):0,(0,1,1):1,(0,0,1):2,(0,0,0):3}
arms=("GATA6","GATA6_NANOG","GATA6_receptor")
grid=np.full((len(recipients),len(donors)),-1)
for r in rows:
    i=recipients.index(int(r["recipient_history"]))
    j=donors.index(int(r["donor_history"]))
    grid[i,j]=patterns[tuple(int(r[k+"_persistent_DP"]) for k in arms)]
assert (grid>=0).all()
colors=["#273e58","#33898e","#ecad60","#e7e8e6"]
labels=["GATA6 alone and both combinations","Either addition to GATA6",
        "Only the receptor addition","Recovery in all three arms"]
fig,ax=plt.subplots(figsize=(9,4.6),layout="constrained")
ax.imshow(grid,cmap=ListedColormap(colors),vmin=-.5,vmax=3.5,aspect="auto")
ax.set(xticks=np.arange(len(donors)),xticklabels=donors,yticks=np.arange(len(recipients)),yticklabels=recipients,
       xlabel="Donor history",ylabel="Recovering recipient history")
ax.set_xticks(np.arange(len(donors)+1)-.5,minor=True)
ax.set_yticks(np.arange(len(recipients)+1)-.5,minor=True)
ax.grid(which="minor",color="white",lw=1)
ax.tick_params(which="both",length=0)
ax.tick_params(axis="x",labelrotation=55)
ax.set_title("Which transfers kept each recipient double-positive?",loc="left",fontweight="bold",pad=12)
ax.legend(handles=[Patch(color=c,label=f"{label} ({np.sum(grid==k)})") for k,(c,label) in enumerate(zip(colors,labels))],
          loc="upper center",bbox_to_anchor=(.5,-.25),ncol=2,frameon=False,fontsize=9)
fig.savefig(Path(__file__).with_suffix(".png"),dpi=175,bbox_inches="tight")
