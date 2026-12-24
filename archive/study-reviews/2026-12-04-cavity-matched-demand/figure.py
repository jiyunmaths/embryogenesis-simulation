"""Plot the matched demand scenarios on common concentration scales."""
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from run import HERE

with (HERE/"scores.csv").open() as f:
    rows=[r for r in csv.DictReader(f) if r["h_um"]=="1.5" and r["cavity_threshold"]=="1.8"
          and r["cortex_threshold"]=="2.0" and r["da"]=="0.3" and r["outer_P"]=="transparent"]
colors={"removed":"#7a8b9f","nearby":"#a75c39","distributed":"#357769"}
labels={"removed":"Uptake removed","nearby":"Uptake moved nearby","distributed":"Uptake spread through tissue"}
arms=list(colors)
fig,(a,b)=plt.subplots(1,2,figsize=(9,3.9),layout="constrained",width_ratios=[1,1.35])
categories=[("oxygen","1.5","transparent"),("glucose","3.0","0.3"),("glucose","3.0","transparent")]
for i,arm in enumerate(arms):
    selected=[next(r for r in rows if (r["species"],r["ratio"],r["P"],r["assignment"])==(*x,arm)) for x in categories]
    a.bar(np.arange(3)+(i-1)*.23,[float(r["gain_pp_near_mean"]) for r in selected],width=.21,color=colors[arm],label=labels[arm])
    cases=[r for r in rows if r["ratio"]=="3.0" and r["species"]=="glucose" and
           r["assignment"]==arm and r["P"]!="transparent"]
    b.plot([float(r["P"]) for r in cases],[float(r["gain_pp_near_mean"]) for r in cases],"o-",color=colors[arm],ms=4,label=labels[arm])
a.set_title("Moderate demand in September e1")
a.set_xticks(np.arange(3),["Oxygen","Glucose\nlow transfer","Glucose\ntransparent"])
a.set_ylabel("Near-cavity concentration change (pp of bath)")
b.set(xscale="log",xlabel="Lumen–tissue permeability (P R / Dₜ)",title="Glucose sensitivity")
for panel in (a,b):
    panel.axhline(0,color="#404a51",lw=.8)
    panel.spines[["top","right"]].set_visible(False)
lims=(min(a.get_ylim()[0],b.get_ylim()[0]),max(a.get_ylim()[1],b.get_ylim()[1]))
a.set_ylim(lims)
b.set_ylim(lims)
b.legend(frameon=False,fontsize=8)
fig.savefig(HERE/"matched_demand.png",dpi=160)
