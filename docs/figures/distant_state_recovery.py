"""Forecast accuracy at the cutoff and the conditioning route that produced errors."""
import csv
import gzip
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

root = Path(__file__).resolve().parents[2]
file = root/"archive/study-reviews/2026-11-25-distant-state-recovery/assignments.csv.gz"
with gzip.open(file,"rt") as stream:
    rows = list(csv.DictReader(stream))
primary = [r for r in rows if r["primary"]=="True"]
names = ["NANOG","double_positive"]
matrix = np.array([[sum(r["observed"]==obs and r["full_forecast"]==pred for r in primary)
                    for pred in names] for obs in names])
fig,(left,right) = plt.subplots(1,2,figsize=(9.3,3.8),gridspec_kw={"width_ratios":[.95,1.35]},
                               layout="constrained")
left.imshow([[0,1],[1,0]],cmap=matplotlib.colors.ListedColormap(["#d6e8ef","#faf5f0"]))
for (i,j),value in np.ndenumerate(matrix):
    left.text(j,i,str(value),ha="center",va="center",fontsize=18,fontweight="bold" if i==j else "normal")
left.set(xticks=[0,1],yticks=[0,1],xticklabels=["NANOG","Double-positive"],
         yticklabels=["NANOG","Double-positive"],xlabel="Frozen forecast",ylabel="Observed endpoint")
left.tick_params(length=0)
left.set_title("446 challenges at the cutoff",fontsize=13,pad=12)
levels=["below","cutoff","above"]
forecast,actual=[],[]
for level in levels:
    subset=[r for r in rows if r["clamp"]==level and r["qualified_state"]=="double_positive"
            and float(r["distance4"])>=.1 and r["conditioning"]=="GATA6" and float(r["fractional_change"])==.03]
    assert len(subset)==34
    forecast.append(sum(r["full_forecast"]=="NANOG" for r in subset))
    actual.append(sum(r["observed"]=="NANOG" for r in subset))
pos=np.arange(3)
for shift,values,color,label in [(-.18,forecast,"#af603b","Forecast"),(.18,actual,"#246988","Observed")]:
    bars=right.bar(pos+shift,values,width=.33,color=color,label=label)
    right.bar_label(bars,padding=3)
right.set(xticks=pos,xticklabels=["0.057906","0.058352\n(cutoff)","0.058799"],ylim=(0,35),
          yticks=[0,10,20,30],ylabel="NANOG recoveries out of 34",xlabel="Fixed ligand concentration")
right.set_title("After 3% higher GATA6 production",fontsize=13,pad=12)
right.set_axisbelow(True)
right.grid(axis="y",alpha=.18)
right.spines[["top","right"]].set_visible(False)
right.legend(frameon=False)
fig.savefig(Path(__file__).with_suffix(".png"),dpi=180,bbox_inches="tight")
