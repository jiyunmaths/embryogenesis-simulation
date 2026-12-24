"""Plot endpoint transfers and the two directions of every GATA6 swap."""
import csv
import gzip
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np

root=Path(__file__).resolve().parents[2]
review=root/"archive/study-reviews/2026-11-25-lower-ligand-component-swap"
data=json.loads((review/"assessment.json").read_text())
with gzip.open(review/"swaps.csv.gz","rt") as f:
    gata6=[row for row in csv.DictReader(f) if row["component"]=="GATA6"]
gain=[r for r in gata6 if r["recipient_native"]=="double_positive"]
loss={int(r["pair"]):r for r in gata6 if r["recipient_native"]=="NANOG"}
recoverers=sorted({int(r["donor_history"]) for r in gain})
false_calls=sorted({int(r["recipient_history"]) for r in gain})
grid=np.full((len(recoverers),len(false_calls)),-1)
for r in gain:
    pair=int(r["pair"])
    restored=r["observed"]=="NANOG"
    blocked=loss[pair]["observed"]=="double_positive"
    grid[recoverers.index(int(r["donor_history"])),false_calls.index(int(r["recipient_history"]))]=int(restored)+2*int(blocked)
assert (grid>=0).all()
fig,(left,right)=plt.subplots(1,2,figsize=(11.0,4.0),gridspec_kw={"width_ratios":[.95,1.65]},layout="constrained")
components=["GATA6","NANOG","receptor","ERK"]
colors=["#27778b","#ab522f"]
ys=np.arange(len(components))
for shift,direction,color,label in [(-.18,"gain_NANOG",colors[0],"Gained NANOG recovery"),
                                    (.18,"lose_NANOG",colors[1],"Lost NANOG recovery")]:
    counts=[data["components"][k][direction]["donor_endpoint"] for k in components]
    bars=left.barh(ys+shift,counts,height=.32,color=color,label=label)
    left.bar_label(bars,padding=3,fontsize=9)
left.set(yticks=ys,yticklabels=["GATA6","NANOG","Receptor","Active ERK"],xlim=(0,190),
         xlabel="Pairings that changed endpoint (of 171)")
left.invert_yaxis()
left.spines[["right","top"]].set_visible(False)
left.grid(axis="x",alpha=.16)
left.set_axisbelow(True)
left.set_title("One concentration exchanged",loc="left",fontweight="bold",pad=10)
left.legend(loc="upper left",bbox_to_anchor=(0,-.18),frameon=False,fontsize=9)
palette=["#f1f0eb","#77b5c1","#cc825e","#36435e"]
right.imshow(grid,vmin=-.5,vmax=3.5,cmap=ListedColormap(palette),aspect="auto")
right.set(yticks=np.arange(len(recoverers)),yticklabels=recoverers,
          xticks=np.arange(len(false_calls)),xticklabels=false_calls,
          ylabel="Originally recovered (history)",xlabel="Originally double-positive (history)")
right.tick_params(axis="x",labelrotation=65,labelsize=8)
right.tick_params(axis="y",labelsize=8)
right.set_xticks(np.arange(len(false_calls)+1)-.5,minor=True)
right.set_yticks(np.arange(len(recoverers)+1)-.5,minor=True)
right.grid(which="minor",color="white",lw=.7)
right.tick_params(which="both",length=0)
right.set_title("Reciprocal GATA6 swaps",loc="left",fontweight="bold",pad=10)
right.legend(handles=[Patch(color=palette[i],label=t) for i,t in
                      [(1,"Gain only"),(2,"Loss only"),(3,"Both directions")]],
             loc="upper left",bbox_to_anchor=(0,-.25),ncol=3,frameon=False,fontsize=9)
fig.savefig(Path(__file__).with_suffix(".png"),dpi=180,bbox_inches="tight")
