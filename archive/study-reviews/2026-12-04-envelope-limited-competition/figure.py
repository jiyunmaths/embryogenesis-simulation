"""Plot how collective pressure and slack affect single-pocket dominance."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from run import HERE,STIFFNESS

j=json.loads((HERE/"results.json").read_text())
fig,(ax,bx)=plt.subplots(1,2,figsize=(8.9,3.55),layout="constrained")
rows=[r for r in j["records"] if r["ratio"]==10 and r["slack"]==1 and r["seed"] is not None and not r["pressure_floor"]]
for eta,color in [(.1,"#327c83"),(1.,"#b06443")]:
    vals=[[r for r in rows if r["eta"]==eta and r["stiffness"]==K] for K in STIFFNESS]
    ax.plot(range(len(STIFFNESS)),[sum(r["persistent_dominance"] for r in v) for v in vals],
            "o-",c=color,label=f"Pump multiplier {eta:g}",ms=4)
ax.legend(frameon=False,fontsize=8)
ax.set(xticks=range(len(STIFFNESS)),xticklabels=[f"{k:g}" for k in STIFFNESS],
       xlabel="Shared envelope stiffness",ylabel="Dominant runs out of 12",ylim=(-.2,12.8),
       title="Dominance with pumping active")
for k,color in [(30.,"#3c7995"),(100.,"#9a5b45")]:
    grid=(1.,1.05,1.1,1.25)
    vals=[[r for r in j["records"] if r["ratio"]==10 and r["slack"]==s and r["stiffness"]==k
              and r["eta"]==1 and r["seed"] is not None and not r["pressure_floor"]] for s in grid]
    shares=np.array([[100*r["final_share"] for r in a] for a in vals])
    xp=(np.array(grid)-1)*100
    bx.fill_between(xp,shares.min(axis=1),shares.max(axis=1),color=color,alpha=.16)
    bx.plot(xp,np.median(shares,axis=1),"o-",c=color,ms=4,label=f"Stiffness {k:g}")
bx.axhline(80,ls="--",c="#6c767d",lw=.8)
bx.axvline((next(x["total_turn_relative"] for x in j["analytical"] if x["ratio"]==10 and x["slack"]==1)-1)*100,
          ls=":",c="#6c767d",lw=1.,label="Two-pocket turnover")
bx.set(xlabel="Free expansion above starting water (%)",ylabel="Largest pocket's final water share (%)",
       title="Effect of slack before pressure builds",ylim=(0,106))
bx.legend(frameon=False,fontsize=8,loc="lower left")
for a in (ax,bx):
    a.spines[["top","right"]].set_visible(False)
fig.savefig(HERE/"shared_confinement.png",dpi=165)
