"""Compare marker-band entry and circuit settlement after feedback restoration."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from benchmarks.stage_response import gata6_feedback_restoration as s


def main():
    with np.load(s.OUT/"fine_restore.npz") as z:
        x=z["state"]
        event,_=s.events(x,z["normalized_rate"],z["prior_bands"])
    band=s.labels(x)
    hours=np.arange(401)
    fig,axes=plt.subplots(1,2,figsize=(9,3.8),sharex=True,layout="constrained")
    for ax,(code,title) in zip(axes,((2,"Retained double positivity"),(0,"Switched to NANOG dominance")),strict=True):
        members=event["final"]==code
        entry=s.persistent_hour((band[:,members]==code).all(axis=2))
        settled=event["settled_final"][members]
        for times,color,style,caption in (
                (entry,"#157368","--","Markers stay in final band"),
                (settled,"#72446d","-","Circuit also settles")):
            counts=(hours[:,None]>=times).sum(axis=1)
            ax.step(hours,counts,where="post",color=color,ls=style,lw=2,label=caption)
            last=int(times.max())
            ax.scatter(last,members.sum(),s=25,c=color,zorder=3)
            ax.annotate(f"{last} h",(last,members.sum()),xytext=(4,6),textcoords="offset points",color=color)
        ax.set_title(f"{title} ({members.sum()} targets)",fontsize=11,loc="left")
        ax.set_xlim(-4,402)
        ax.set_ylim(-members.sum()*.02,members.sum()*1.15)
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="y",alpha=.16)
    axes[0].set_ylabel("Number of targets")
    axes[0].legend(loc="center left",frameon=False,fontsize=9)
    fig.supxlabel("Simulated hours since original GATA6 feedback was restored",fontsize=10)
    fig.savefig(s.p.ROOT/"docs/figures/gata6_feedback_restoration.png",dpi=180)
    plt.close(fig)


if __name__=="__main__":
    main()
