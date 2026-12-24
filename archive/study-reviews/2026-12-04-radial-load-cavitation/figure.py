"""Plot the stress-sensitive load interval and the isolated peripheral regime."""
import csv
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from run import HERE, local_load

j=json.loads((HERE/"results.json").read_text())
with (HERE/"load_windows.csv").open() as f:
    window=list(csv.DictReader(f))
r=np.array(sorted({float(v["r_R"]) for v in window}))
maxima=[max(float(v["width"]) for v in window if float(v["r_R"])==x) for x in r]
counts=[sum(float(v["width"])>1e-12 for v in window if float(v["r_R"])==x) for x in r]
with (HERE/"amplitude_screen.csv").open() as f:
    rows=[v for v in csv.DictReader(f) if v["transport"]=="upper_central" and v["load"]=="annular"]
fig,(ax,bx)=plt.subplots(1,2,figsize=(9.2,3.55),layout="constrained")
ax.bar(r,maxima,width=.036,color="#4b7b91")
for x,y,c in zip(r,maxima,counts): ax.annotate(str(c),(x,y),xytext=(0,4),textcoords="offset points",ha="center",fontsize=8)
ax.set(xlabel="Contact radius / embryo radius",ylabel="Largest demand-sensitive load interval",
       title="Where demand can affect opening",ylim=(0,.57))
ax.text(.27,.92,"Labels count cases with a window (of 432)",transform=ax.transAxes,fontsize=8)
colors={"inner_first":"#477093","peripheral_first":"#2c8c68"}
labels={"inner_first":"Inner contact first","peripheral_first":"Peripheral contact first"}
for status in colors:
    samples=[v for v in rows if v["status"]==status and float(v["amplitude"])>=.388]
    bx.scatter([float(v["amplitude"]) for v in samples],[float(v["first_radius"]) for v in samples],
        color=colors[status],s=24,label=labels[status])
bx.axhline(.65,ls=":",color="#666",lw=.8)
_,mean=local_load("annular",.7,0.)
healthy_limit=(1.-.78)/(1.-mean)
bx.axvspan(healthy_limit,.404,color="#f3d1bb",label="Already open at initial demand")
bx.set(xlim=(.388,.404),ylim=(-.04,.76),xlabel="Annular load amplitude",ylabel="First opening radius / embryo radius",
       title="A narrow peripheral-first interval")
bx.legend(frameon=False,fontsize=8,loc="center right")
for a in (ax,bx): a.spines[["top","right"]].set_visible(False)
fig.savefig(HERE/"radial_load.png",dpi=165)
