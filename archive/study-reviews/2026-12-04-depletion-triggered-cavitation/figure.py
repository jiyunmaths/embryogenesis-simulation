"""Show the supply regimes and the separation of opening from inflation."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,BoundaryNorm
from matplotlib.patches import Patch
from run import HERE

r=json.loads((HERE/"results.json").read_text())
s=r["supply"]
cmap=ListedColormap(["#dce4eb","#edb768","#2e877b"])
norm=BoundaryNorm([-.5,.5,1.5,2.5],cmap.N)
fig,axs=plt.subplots(1,4,figsize=(12.5,3.6),layout="constrained",width_ratios=[1,1,1,1.6])
for i, ax in enumerate(axs[:3]):
    ax.pcolormesh(s,s,r["steady_regimes"][str(i)],cmap=cmap,norm=norm,shading="nearest")
    ax.set(xlabel="Nutrient supply",aspect="equal",xlim=(.25,1),ylim=(.25,1))
    ax.set_title(["Fixed pumping","Resource-dependent pumping","Stronger dependence"][i],fontsize=10)
    if i==0: ax.set_ylabel("Oxygen supply")
    else: ax.set_yticklabels([])
    ax.plot([.74,.32],[.74,.32],"o",mfc="white",mec="#283f42",ms=4)
handles=[Patch(fc=cmap(i),label=l) for i,l in enumerate(["Closed","Open, small or dry","Inflated"])]
axs[0].legend(handles=handles,fontsize=7,frameon=False,loc="upper right")
ax=axs[-1]
for label,key,clr,ls in [
        ("Moderate depletion, fixed pump","joint_moderate_0","#31677f","-"),
        ("Moderate depletion, dependent pump","joint_moderate_1","#318d7e","-"),
        ("Severe depletion, dependent pump","joint_severe_1","#a5623f","--"),
        ("Moderate depletion, pump off","pump_off_0","#66568c",":")]:
    path=r["trajectories"][key]
    ax.plot(path["t"],path["v"],ls=ls,color=clr,lw=1.6,label=label)
ax.set(xlim=(1,16),xlabel="Model time",ylabel="Added cavity volume",title="Inflation after contact opening")
ax.axhline(r["volume_readout"],color="#909090",lw=.8,ls=":")
ax.legend(fontsize=7,frameon=False)
fig.savefig(HERE/"mechanism.png",dpi=165)
