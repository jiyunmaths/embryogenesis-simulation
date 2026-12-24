"""Show the effect of pumping during competition and after dominance."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from run import HERE

j=json.loads((HERE/"results.json").read_text())
data=[r for r in j["records"] if r["ratio"]==10 and r["G"]==.3 and r["residual"]==1
      and r["seed"] is not None and not r["pressure_floor"]]
fig,(a,b)=plt.subplots(1,2,figsize=(8.8,3.6),layout="constrained")
levels=[0.,.03,.1,.3,1.]
for phase,name,c in (("formation","Supply active during competition","#3d7596"),
                     ("maintenance","Supply restored after dominance","#b76440")):
    for fig_ax,key,scale in ((a,"final_share",100),(b,"total_final",1)):
        groups=[([x[key]*scale for x in data if x["phase"]==phase and x["eta"]==eta],i)
                for i,eta in enumerate(levels)]
        groups=[(z,i) for z,i in groups if z]
        xp=[i for z,i in groups]
        lo=[min(z) for z,i in groups];hi=[max(z) for z,i in groups]
        med=[np.median(z) for z,i in groups]
        fig_ax.fill_between(xp,lo,hi,color=c,alpha=.13)
        fig_ax.plot(xp,med,"o-",label=name,color=c,ms=4)
for ax in (a,b):
    ax.spines[["top","right"]].set_visible(False)
    ax.set(xlabel="Bath exchange and pump multiplier",xticks=range(len(levels)),
           xticklabels=[f"{x:g}" for x in levels])
a.axhline(80,color="#666",lw=.9,ls="--")
a.set_title("Dominance at the end of the run")
a.set_ylabel("Largest pocket's water share (%)")
a.set_ylim(0,107)
a.legend(fontsize=7,frameon=False,loc="lower left")
b.set_title("Total water in all pockets")
b.set_ylabel("Added water volume (model units)")
b.axhline(data[0]["total_initial"],color="#68737c",lw=.8,ls=":")
fig.savefig(HERE/"pumped_competition.png",dpi=165)
