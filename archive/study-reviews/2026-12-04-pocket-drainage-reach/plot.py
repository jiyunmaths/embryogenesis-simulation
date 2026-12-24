"""Compare ideal route lengths and the shared-path transport controls."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
COLORS={"hop1":"#9ba2a8","hop2":"#567183","hop3":"#387b75","hop4":"#b05d20","hop6":"#963e35",
        "1":"#39464f","4":"#963e35"}


def read(seed,mode,curvature):
    return json.loads((HERE/"branches"/f"{seed}-0.25-{mode}-{curvature}.json").read_text())


def draw(ax,row,label,color):
    trace=row["exchange_trace"]
    line,=ax.plot([s["t"] for s in trace], [100*s["individual_share"] for s in trace],
                  label=label,color=color,lw=1.8)
    return line


def main():
    fig,axs=plt.subplots(1,3,figsize=(12.5,4.1),sharey=True,sharex=True)
    lengths=[]
    for n in (1,2,3,4,6):
        mode=f"hop{n}"
        lengths.append(draw(axs[0],read(1314,mode,4),str(n),COLORS[mode]))
    for ax,h in zip(axs[1:],(1314,1315),strict=True):
        for factor in (1,4):
            draw(ax,read(h,"series-low",factor),f"{factor}×",COLORS[str(factor)])
        ax.legend(frameon=False,loc="upper left",title="Curvature",ncol=2,fontsize=8)
    titles=("1314 · Maximum route length", "1314 · Shared-path resistance", "1315 · Shared-path resistance")
    for ax,title in zip(axs,titles,strict=True):
        ax.set_title(title,fontsize=10)
        ax.axvspan(31.,36.,color="#e6ebef",zorder=0)
        ax.axvline(18.,color="#9ba1a8",linestyle=":",linewidth=1)
        ax.axhline(80.,color="#66707a",linestyle=":",linewidth=1)
        ax.set_xticks([14,18,24,30,36])
        ax.set_xlim(14,36)
        ax.set_ylim(0,103)
        ax.set_xlabel("Model time")
        ax.grid(alpha=.18,axis="y")
        ax.spines[["top","right"]].set_visible(False)
    axs[0].set_ylabel("Water in largest individual pocket (%)")
    axs[0].legend(handles=lengths,frameon=False,loc="upper left",title="Shared edges",
                  ncol=3,fontsize=8)
    fig.suptitle("Cavity dominance with drainage constrained to shared contacts")
    fig.tight_layout()
    fig.savefig(HERE/"drainage_reach.png",dpi=175,bbox_inches="tight")


if __name__=="__main__":
    main()
