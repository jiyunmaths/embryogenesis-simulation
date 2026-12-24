"""Plot 2.5 h resource scores and the depth control for the known cavity direction."""
import csv
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from forecast import HERE

s=json.loads((HERE/"scores.json").read_text())
label="t2.5_h1.5_c2.0"
with (HERE/"controls.csv").open() as f:
    rows=[r for r in csv.DictReader(f) if r["entry"]==label and r["scenario"]=="moderate"]
r=next(r for r in s["comparisons"] if r["entry"]==label and r["scenario"]=="moderate" and r["cavity_threshold"]==1.8)
observed=np.array(next(x["axis"] for x in s["survey"] if x["k"]=="1.8"))
xyz=np.array([[float(q[f"dir_{axis}"]) for axis in "zyx"] for q in rows])
angle=np.rad2deg(np.arccos(np.clip(xyz@observed,-1,1)))
fig,(a,b)=plt.subplots(1,2,figsize=(9.5,3.5),layout="constrained")
common=dict(s=19,alpha=.6,color="#486d91",linewidths=0)
c=np.array([100*float(q["concentration"]) for q in rows])
depth=np.array([float(q["depth_um"]) for q in rows])
residual=np.array([100*float(q["depth_adjusted"]) for q in rows])
a.scatter(depth,c,**common,label="Comparison sector")
a.scatter(r["depth"]["observed_value"],100*r["raw"]["observed_value"],marker="D",lw=1.,zorder=3,
          color="#b45835",s=56,label="Future cavity sector")
a.set(xlabel="Mean depth below the surface (µm)",ylabel="Concentration (% of bath)",title="Before accounting for depth")
a.legend(loc="upper right",fontsize=8,frameon=False)
b.scatter(angle,residual,**common)
b.axhline(0,color="#343b3b",lw=.8,ls="--")
b.scatter(0,100*r["adjusted"]["observed_value"],marker="D",color="#b45835",s=56,zorder=3)
b.set(xlabel="Angle from future cavity (degrees)",ylabel="Concentration minus depth trend (pp)",title="After accounting for depth")
for ax in (a,b): ax.spines[["top","right"]].set_visible(False)
fig.savefig(HERE/"site_comparison.png",dpi=165)
