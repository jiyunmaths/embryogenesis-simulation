"""Plot independent preparation and cell outcomes from the registered restoration assays."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
review=ROOT/"archive/study-reviews/2026-11-25-restoration-components-fresh"
data=json.loads((review/"assessment.json").read_text())
colors=["#24578A","#678774","#AF581E"]
fig,(left,right)=plt.subplots(1,2,figsize=(10.8,4.1),layout="constrained",
                              gridspec_kw={"width_ratios":[1.1,1]})
keys=["restore_quiet","restore_noise","sham_quiet","sham_noise"]
names=["Full feedback, quiet","Full feedback, noise","Reduced feedback, quiet","Reduced feedback, noise"]
for row,key in enumerate(keys):
    arm=data["focal"]["fine"][key]["eligible_targets"]
    start=0
    for j,name in enumerate(["NANOG","double_positive","GATA6"]):
        value=arm.get(name,0)
        left.barh(row,value,left=start,color=colors[j],height=.55,
                  label=["NANOG","Both markers","GATA6"][j] if row==0 else None)
        if value>=15:
            left.text(start+value/2,row,str(value),ha="center",va="center",color="white")
        if 0<value<15:
            left.annotate(str(value),(start+value/2,row),xytext=(3,7),textcoords="offset points",
                          color=colors[j],fontweight="bold")
        start+=value
left.set(yticks=range(4),yticklabels=names,xlim=(0,217),xlabel="Targets (209 across 34 preparations)")
left.invert_yaxis()
left.legend(loc="upper left",bbox_to_anchor=(0,-.20),ncol=3,frameon=False,fontsize=9)
left.set_title("After GATA6 feedback restoration",loc="left",fontweight="bold",pad=12)
ys=np.arange(4)
for j,key in enumerate(["pulse_quiet","pulse_noise","sham_quiet","sham_noise"]):
    arm=data["whole_tissue"][key]["fine"]
    n=arm["origins"]["NANOG"]
    g=arm["origins"]["GATA6"]
    values=[arm["both_histories"]/arm["total"], n.get("NANOG",0)/sum(n.values()),
            g.get("GATA6",0)/sum(g.values())]
    for i,(v,c) in enumerate(zip(values,["#30333B",colors[0],colors[2]],strict=True)):
        right.plot(v*100,j+(i-1)*.19,"o",color=c,markersize=7,
                   label=["Both groups present","NANOG origins recovered","GATA6 origins recovered"][i] if j==0 else None)
right.set(yticks=ys,yticklabels=["High pulse, quiet","High pulse, noise","Sham, quiet","Sham, noise"],
          xlim=(-5,105),xticks=[0,25,50,75,100],xlabel="Percent of preparations or tagged cells")
right.invert_yaxis()
right.legend(loc="upper left",bbox_to_anchor=(0,-.20),frameon=False,fontsize=9)
right.set_title("After an intact-tissue pulse",loc="left",fontweight="bold",pad=12)
for ax in (left,right):
    ax.spines[["top","right","left"]].set_visible(False)
    ax.tick_params(axis="y",length=0)
    ax.grid(axis="x",alpha=.16)
    ax.set_axisbelow(True)
fig.savefig(Path(__file__).with_suffix(".png"),dpi=175,bbox_inches="tight")
