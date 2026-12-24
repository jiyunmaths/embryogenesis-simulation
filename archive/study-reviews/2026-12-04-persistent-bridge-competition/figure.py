"""Show the dependence of dominance on bridge conductance and persistence."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from run import HERE,PERSISTENCE,RATE

p=json.loads((HERE/"results.json").read_text())
primary=[r for r in p["cases"] if r["ratio"]==10 and r["end"]==300 and r["seed"] is not None]
n=np.array([[sum(r["persistent_dominance"] for r in primary if r["G"]==G and r["residual_fraction"]==e)
             for G in RATE] for e in PERSISTENCE])
fig,(ax,bx)=plt.subplots(1,2,figsize=(8.8,3.65),layout="constrained",width_ratios=[1.15,1])
pic=ax.imshow(n,cmap="BuGn",aspect="auto",vmin=0,vmax=12,origin="lower")
for i in range(n.shape[0]):
    for j in range(n.shape[1]):
        ax.text(j,i,str(n[i,j]),ha="center",va="center",color="white" if n[i,j]>7 else "#183b45",fontsize=9)
ax.set(xticks=range(len(RATE)),xticklabels=[f"{g:g}" for g in RATE],yticks=range(len(PERSISTENCE)),
       yticklabels=[f"{x:.0%}" for x in PERSISTENCE],xlabel="Bridge conductance multiplier",
       ylabel="Conductance retained after drainage",title="Seeds with dominance by time 300")
ax.tick_params(axis="x",labelsize=8)
fig.colorbar(pic,ax=ax,shrink=.88,label="Seeds out of 12")
for label,key,clr in [
        ("Bridges close","0.03_0_3000","#7a746f"),
        ("Persistent, G = 0.003","0.003_1_3000","#456c9c"),
        ("Persistent, G = 0.03","0.03_1_3000","#2f8c6c")]:
    q=p["trajectories"][key]
    time=np.array(q["time"])
    bx.plot(time[1:],np.array(q["leader_share"])[1:]*100,label=label,color=clr,lw=1.7)
bx.axhline(80,ls="--",color="#666",lw=.9)
bx.axvline(300,ls=":",color="#666",lw=.9)
bx.set(xscale="log",xlabel="Model time",ylabel="Largest pocket's water share (%)",ylim=(0,104),
       title="Delayed competition with weak bridges")
bx.legend(frameon=False,fontsize=8,loc="lower right")
bx.spines[["top","right"]].set_visible(False)
fig.savefig(HERE/"persistent_bridges.png",dpi=165)
