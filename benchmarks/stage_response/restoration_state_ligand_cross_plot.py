"""Map reciprocal-cross outcomes across the original switching and retaining preparations."""
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np

from benchmarks.stage_response import restoration_state_ligand_cross as s


def main():
    with (s.REVIEW/"preparation_pairs.csv").open() as stream:
        rows=[r for r in csv.DictReader(stream) if r["panel"]=="fine"]
    switches=sorted({int(r["switching_history"]) for r in rows})
    retainers=sorted({int(r["retaining_history"]) for r in rows})
    categories={"both_switching_inputs_required":("Both switching inputs required","#467c9e"),
                "either_switching_input_sufficient":("Either switching input sufficient","#d38046"),
                "ligand":("Follows ligand","#548461"),"state":("Follows intracellular state","#9b6f9c")}
    colors=[v[1] for v in categories.values()]
    grid=np.zeros((len(switches),len(retainers)),int)
    fig,ax=plt.subplots(figsize=(11,3.65),layout="constrained")
    for r in rows:
        i=switches.index(int(r["switching_history"]))
        j=retainers.index(int(r["retaining_history"]))
        grid[i,j]=list(categories).index(r["classification"])
        if r["primary"]=="True":
            ax.scatter(j,i,marker="*",s=95,facecolor="white",edgecolor="#202832",linewidth=.7)
    ax.imshow(grid,cmap=ListedColormap(colors),vmin=-.5,vmax=3.5,aspect="auto",interpolation="nearest")
    ax.set_xticks(range(len(retainers)),retainers,fontsize=8)
    ax.set_yticks(range(len(switches)),switches)
    ax.set_ylabel("Switching preparation")
    ax.set_xlabel("Retaining preparation")
    ax.set_xticks(np.arange(len(retainers)+1)-.5,minor=True)
    ax.set_yticks(np.arange(len(switches)+1)-.5,minor=True)
    ax.grid(which="minor",color="white",lw=.7)
    ax.tick_params(which="both",length=0)
    ax.set_title("Outcome of reciprocal exchanges under restored GATA6 feedback",loc="left",fontsize=13)
    handles=[Patch(color=color,label=label) for label,color in categories.values()]
    handles.append(plt.Line2D([],[],marker="*",markerfacecolor="white",markeredgecolor="#202832",
                              linestyle="none",markersize=11,label="Preregistered primary pair"))
    ax.legend(handles=handles,loc="upper center",bbox_to_anchor=(.5,-.25),ncol=3,frameon=False,fontsize=9)
    fig.savefig(s.p.ROOT/"docs/figures/restoration_state_ligand_cross.png",dpi=180)
    plt.close(fig)


if __name__=="__main__":
    main()
