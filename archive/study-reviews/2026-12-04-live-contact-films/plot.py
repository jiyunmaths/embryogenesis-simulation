"""Display formed films, drainage through sub-wet sites and the cavity gate."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
COLORS={.004:"#2c7271",.007:"#9b4937"}


def read(step,gap):
    return json.loads((HERE/"branches"/f"1314-{step:g}-{gap:g}.json").read_text())


def main():
    fig,axes=plt.subplots(2,3,figsize=(11.5,6),sharey="col")
    for i,step in enumerate((.5,.25)):
        opened,drained,share=axes[i]
        for gap,color in COLORS.items():
            row=read(step,gap)
            trace=row["film_trace"]
            time=[s["t"] for s in trace]+[36.]
            opened.plot(time[:-1],[s["completed"] for s in trace],color=color,lw=1.6,label=f"{gap:g} radii")
            drained.plot(time,[s["dry_flow"] for s in trace]+[row["film_dry_gross"]],color=color,lw=1.6)
            tail=row["individual_tail"]
            share.plot([s["t"] for s in tail]+[36.],
                       [100*s["share"] for s in tail]+[100*row["final_film_free_share"]],color=color,lw=1.6)
        for ax in (opened,drained):
            ax.set_xlim(18,36)
            ax.set_xticks((18,24,30,36))
        share.set_xlim(31,36)
        share.set_xticks((31,33,35,36))
        share.set_ylim(0,102)
        share.axhline(80.,color="#71808a",lw=1,ls=":")
        opened.set_ylabel(f"Coupling step {step:g}")
        for ax in axes[i]:
            ax.grid(axis="y",alpha=.22)
            ax.spines[["top","right"]].set_visible(False)
            if i:
                ax.set_xlabel("Model time")
    for ax,title in zip(axes[0],("Fully filled contact films","Water moved via drained sites","Water in largest bulk pocket (%)"),strict=True):
        ax.set_title(title,fontsize=10)
    handles,labels=axes[0,0].get_legend_handles_labels()
    fig.legend(handles,labels,loc="lower center",ncol=2,frameon=False,title="Assumed film gap")
    fig.suptitle("Wetting and drainage in live 3D history 1314")
    fig.tight_layout(rect=(0,.10,1,.94))
    fig.savefig(HERE/"contact_films.png",dpi=170,bbox_inches="tight")


if __name__=="__main__":
    main()
