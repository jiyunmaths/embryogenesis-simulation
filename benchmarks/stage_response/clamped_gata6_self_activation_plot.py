"""Show the trade-off between relaxation time and double-positive retention."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from benchmarks.stage_response import clamped_gata6_self_activation as s
from benchmarks.stage_response import clamped_gata6_followup as finer


def main():
    results=s.read(s.REVIEW/"assessment.json")["fine"] | s.read(finer.REVIEW/"assessment.json")["fine"]
    fig,axes=plt.subplots(2,2,figsize=(10,5.6),sharex="col",sharey="row",layout="constrained")
    for col,(kind,title) in enumerate((("direct","Reduce GATA6 self-production"),
                                      ("matched","Keep handoff production, weaken feedback"))):
        items=sorted([(1.,results["intact_1"])]+[(float(k.split("_")[1]),v) for k,v in results.items()
                     if k.startswith(kind+"_")],reverse=True,key=lambda i:i[0])
        x=np.arange(len(items))
        last=np.array([item["gata6_time"]["last"] for _,item in items],dtype=float)
        censored=last<0
        last[censored]=np.nan
        retained=[item["all_dp_preparations"] for _,item in items]
        ax=axes[0,col]
        ax.axhline(674,color="0.65",lw=1,ls="--")
        ax.plot(x,last,"o-",color="#9c4724",lw=1.2,ms=5)
        if censored.any():
            ax.scatter(x[censored],[1280]*int(censored.sum()),marker="^",color="#9c4724")
            ax.annotate("still drifting",(int(x[censored][0]),1280),xytext=(7,-2),textcoords="offset points",fontsize=8)
        ax.set_title(title,fontsize=11,loc="left")
        ax.set_ylim(0,1380)
        lower=axes[1,col]
        lower.plot(x,retained,"o-",color="#167364",lw=1.3,ms=5)
        lower.set_ylim(-1.5,43)
        lower.set_yticks([0,10,20,30,40])
        lower.set_xticks(x,[f"{(1-w)*100:g}" for w,_ in items],rotation=45)
        for panel in axes[:,col]:
            panel.grid(axis="y",alpha=.15)
            panel.spines[["top","right"]].set_visible(False)
    axes[0,0].set_ylabel("Hours until last GATA6 rate settles")
    axes[1,0].set_ylabel("Preparations with all targets\nsettled double-positive (of 40)")
    fig.supxlabel("Reduction in GATA6 self-activation (%) · tested doses",fontsize=10)
    fig.savefig(s.p.ROOT/"docs/figures/clamped_gata6_self_activation.png",dpi=180)
    plt.close(fig)


if __name__=="__main__":
    main()
