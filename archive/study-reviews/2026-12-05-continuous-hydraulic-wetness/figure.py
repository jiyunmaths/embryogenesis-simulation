"""Plot cavity maintenance, timestep differences and reporting-only changes."""
import json
from pathlib import Path

import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent


def load(step,cutoff=.001):
    return json.loads((HERE/f"shared-report-{cutoff:g}/replay/branches"/f"{step:g}.json").read_text())


def main():
    s=json.loads((HERE/"summary.json").read_text())
    fig,axes=plt.subplots(1,3,figsize=(14.,4.3),layout="constrained")
    colors=("#acb9c3","#79a9b2","#3c8496","#175b74","#11384f","#b47640","#964939")
    for row,color in zip(s["branches"],colors):
        x=load(row["step"])
        times={round(r["t"],9):r for r in x["micro"]+x["boundaries"]}
        t=sorted(times)
        axes[0].plot(t,[100.*times[z]["share"] for z in t],color=color,lw=1.4,label=f"dt {row['step']:g}")
    axes[0].axhline(80.,ls=":",color="#555e67",lw=1.)
    axes[0].set(xlabel="Model time",ylabel="Largest bulk cavity / all liquid (%)",
                title="Continuous wetness on one moving path")
    axes[0].legend(fontsize=7,framealpha=.95,loc="lower left",ncol=2)
    c=s["comparisons"]
    axes[1].plot([x["fine"] for x in c],[100.*x["maximum_common_share_difference"] for x in c],"o-",color="#39788c",label="Maximum at common times")
    axes[1].plot([x["fine"] for x in c],[100.*x["final_share_difference"] for x in c],"s--",color="#b07843",label="At t = 48")
    axes[1].axhline(1.,ls=":",color="#555e67",lw=1.)
    axes[1].set_xscale("log",base=2)
    axes[1].invert_xaxis()
    axes[1].set(xlabel="Finer timestep",ylabel="Difference (percentage points)",title="Successive timestep refinement")
    axes[1].legend(fontsize=8,frameon=False)
    for cutoff,color in ((.0005,"#39788c"),(.001,"#a77a4b"),(.002,"#7b567c")):
        x=load(.000625,cutoff)
        times={round(r["t"],9):r for r in x["micro"]+x["boundaries"]}
        t=sorted(times)
        axes[2].plot(t,[times[z]["wet"] for z in t],color=color,lw=1.3,label=f"Cutoff {cutoff:g}")
    axes[2].set(xlabel="Model time",ylabel="Reported wet pockets",title="Same physics, different reporting cutoffs")
    axes[2].legend(fontsize=8,frameon=False)
    for ax in axes:
        ax.spines[["right","top"]].set_visible(False)
        ax.grid(axis="y",alpha=.2)
    fig.savefig(HERE/"continuous_wetness_refinement.png",dpi=180)


if __name__=="__main__": main()
