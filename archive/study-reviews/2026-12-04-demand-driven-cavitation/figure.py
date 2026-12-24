"""Show how demand threshold and sustained inflation depend on contact depth."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from run import HERE

j=json.loads((HERE/"results.json").read_text())
r=j["radii"]
fig,(left,right)=plt.subplots(1,2,figsize=(9.3,3.7),layout="constrained")
series=(("primary","Uniform, primary"),("upper_uniform","Uniform, restricted supply"),
        ("primary_central","Core-only, primary"),("upper_central","Core-only, restricted supply"))
for (key,label),color in zip(series,("#405c82","#5386ae","#9b6747","#2e776b")):
    y=[v if v is not None else np.nan for v in j["oxygen_thresholds_fmol_s"][key]]
    left.plot(r,y,"o-",color=color,ms=3.5,label=label)
left.axhspan(1.37,5.51,color="#98a3ae",alpha=.22,label="Blastocyst mean ± SD")
left.set(yscale="log",xlabel="Contact radius / embryo radius",ylabel="Oxygen uptake to open (fmol/s)",
         title="Demand required to open a contact")
left.legend(frameon=False,fontsize=7)
for e,name,color in [(0,"Fixed pump","#405c82"),(1,"Resource-dependent","#2e776b"),(2,"Stronger dependence","#a16343")]:
    data=[d for d in j["dynamic"] if d["id"]==j["named"]["upper_central"] and d["pump_exponent"]==e]
    right.plot([d["r_R"] for d in data],[d["final_volume"] for d in data],"o-",ms=3.5,color=color,label=name)
right.axhline(.02,ls=":",color="#777",lw=.9,label="Inflation score")
right.set(xlabel="Contact radius / embryo radius",ylabel="Added cavity volume at time 30",
          title="Filling under the core-only upper case")
right.legend(frameon=False,fontsize=8)
for ax in (left,right):
    ax.spines[["top","right"]].set_visible(False)
fig.savefig(HERE/"demand_thresholds.png",dpi=165)
