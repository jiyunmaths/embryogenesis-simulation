"""Display the two timing origins and the number of targets still double-positive."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from benchmarks.stage_response import gata6_feedback_ramp as s


def main():
    results=s.read(s.REVIEW/"assessment.json")["fine"]
    arms=[results[str(d)]["prior_switchers"] for d in s.DURATIONS]
    xx=np.arange(len(arms))
    fig,axes=plt.subplots(2,1,figsize=(7.0,5.2),sharex=True,layout="constrained")
    axes[0].plot(xx,[a["dp_at_full"] for a in arms],"o-",color="#277568",label="At the instant full feedback returns")
    axes[0].plot(xx,[a["final_endpoints"].get("double_positive",0) for a in arms],"s--",
                 color="#824965",label="At the end of follow-up",ms=4)
    axes[0].set_ylim(-1.5,31)
    axes[0].set_yticks([0,6,15,27])
    axes[0].set_ylabel("Double-positive targets (of 27)")
    axes[0].legend(frameon=False,loc="upper right",fontsize=9)
    times=np.array([a["wait_after_full"]["range"] for a in arms])
    axes[1].fill_between(xx,times[:,0],times[:,1],color="#b6cbe0")
    axes[1].plot(xx,times[:,1],"o-",color="#305a82",label="Last target")
    axes[1].plot(xx,times[:,0],"o--",lw=1.2,ms=3,color="#6389af",label="First target")
    axes[1].set_ylabel("Hours to settle NANOG-dominant\nafter full feedback returns")
    axes[1].set_ylim(0,103)
    axes[1].legend(frameon=False,loc="lower left",fontsize=9)
    axes[1].set_xticks(xx,list(map(str,s.DURATIONS)))
    axes[1].set_xlabel("Linear ramp duration (simulated hours)")
    for ax in axes:
        ax.grid(axis="y",alpha=.15)
        ax.spines[["right","top"]].set_visible(False)
    fig.savefig(s.p.ROOT/"docs/figures/gata6_feedback_ramp.png",dpi=180)
    plt.close(fig)


if __name__=="__main__":
    main()
