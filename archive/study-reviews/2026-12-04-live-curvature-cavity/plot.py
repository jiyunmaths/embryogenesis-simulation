"""Plot resolved openings and fluid concentration under live motion."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

HERE=Path(__file__).resolve().parent
CONTROL=HERE.parent/"2026-12-04-early-pocket-necks"


def trace(episodes):
    changes={}
    for e in episodes:
        a,b=round(e["start"],9),round(e["end"],9)
        changes[a]=changes.get(a,0)+1
        changes[b]=changes.get(b,0)-1
    times,levels=[14.],[0]
    for t,d in sorted(changes.items()):
        times.append(t)
        levels.append(levels[-1]+d)
    return times+[36.],levels+levels[-1:]


def main():
    fig,axs=plt.subplots(2,2,figsize=(9.6,5.),sharey="row",sharex=True,gridspec_kw={"height_ratios":[1,1.35]})
    for k,step in enumerate((.5,.25)):
        modified=json.loads((HERE/"branches"/f"1314-{step:g}-4.json").read_text())
        nominal=json.loads((CONTROL/"branches"/f"1314-first_wet-{step:g}.json").read_text())
        axs[0,k].set_title(f"Coupling step {step:g}")
        for row,style,color,label,episodes in ((nominal,"--","#52666f","Nominal curvature","edge_episodes"),
            (modified,"-","#a34735","4× curvature","edge_episodes")):
            axs[0,k].step(*trace(row[episodes]),where="post",lw=1.6,ls=style,color=color)
            snap=row["snapshots"]
            axs[1,k].plot([s["t"] for s in snap],[100*s["share"] for s in snap],lw=1.8,ls=style,color=color,label=label)
        axs[1,k].axvspan(31,36,color="#e5eaee",zorder=0)
        axs[1,k].axhline(80,color="#7a838c",lw=1,ls=":")
        axs[1,k].set_xlabel("Model time")
        axs[1,k].set_ylim(0,103)
        axs[0,k].yaxis.set_major_locator(MaxNLocator(integer=True))
        for ax in axs[:,k]:
            ax.set_xlim(14,36)
            ax.set_xticks([14,18,24,30,36])
            ax.axvline(18,color="#a1a9b0",lw=1,ls=":")
            ax.spines[["top","right"]].set_visible(False)
            ax.grid(axis="y",alpha=.19)
    axs[0,0].set_ylabel("Physical slits open\n between wet pockets")
    axs[1,0].set_ylabel("Water in leading\ncomponent (%)")
    fig.suptitle("Fourfold curvature in the live 3D trajectory")
    handles,labels=axs[1,0].get_legend_handles_labels()
    fig.legend(handles,labels,ncol=2,frameon=False,loc="lower center")
    fig.tight_layout(rect=(0,.08,1,.95))
    fig.savefig(HERE/"live_curvature.png",dpi=170,bbox_inches="tight")


if __name__=="__main__":
    main()
