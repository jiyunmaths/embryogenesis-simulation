"""Summarize final concentration of water and the number of surviving pockets."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from run import HERE

base=json.loads((HERE/"results.json").read_text())
high=json.loads((HERE/"high_curvature.json").read_text())
main=[x for x in base["cases"] if x["rms"]==.002 and x["exchange"]==1.]
rows=main+high["cases"]
fig,(a,b)=plt.subplots(1,2,figsize=(8.9,3.45),layout="constrained")
for graph,name,color in [("nearest","Nearest neighbors","#376c8d"),("all_pairs","All pairs","#aa5737")]:
    matched=[x for x in rows if x["graph"]==graph]
    ratios=sorted({x["ratio"] for x in matched})
    for ax,field in [(a,"final_share"),(b,"wet_final")]:
        measure=np.array([[x[field] for x in matched if x["ratio"]==k] for k in ratios])
        if ax is a: measure*=100
        low=measure.min(axis=1);hi=measure.max(axis=1)
        ax.fill_between(ratios,low,hi,color=color,alpha=.12)
        ax.plot(ratios,np.median(measure,axis=1),"o-",ms=3.3,color=color,label=name)
for ax in (a,b):
    ax.axvspan(4.25,16.2,color="#a1a8ac",alpha=.12)
    ax.axvline(1,color="#79838a",ls=":",lw=1)
    ax.spines[["top","right"]].set_visible(False)
    ax.set(xlabel="Curvature relative to instability threshold",xlim=(-.2,16.2),xticks=[0,1,3,6,10,16])
a.axhline(80,color="#505960",ls="--",lw=.85)
a.set(ylabel="Largest share of retained water (%)",ylim=(0,106))
b.set(ylabel="Pockets with added water",ylim=(0,13))
a.legend(frameon=False,fontsize=8,loc="lower right")
b.text(.98,.96,"Shading at right marks the stronger-curvature test",ha="right",va="top",
       transform=b.transAxes,fontsize=7)
fig.savefig(HERE/"competing_pockets.png",dpi=165)
