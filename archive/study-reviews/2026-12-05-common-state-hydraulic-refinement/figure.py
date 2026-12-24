"""Plot one-geometry hydraulic refinement and distances between successive clocks."""
import json
from pathlib import Path

import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent


def main():
    s=json.loads((HERE/"summary.json").read_text())
    fig,axes=plt.subplots(1,2,figsize=(10.4,4.2),layout="constrained")
    colors=("#b7c4cc","#77a2ac","#39788c","#123e5b","#b07843","#934b3d")
    for row,color in zip(s["branches"],colors):
        x=json.loads((HERE/"replay/branches"/f"{row['step']:g}.json").read_text())
        by_time={round(r["t"],9):r for r in x["micro"]+x["boundaries"]}
        times=sorted(by_time)
        axes[0].plot(times,[100.*by_time[t]["share"] for t in times],color=color,
                     label=f"dt = {row['step']:g}",lw=1.7)
    axes[0].axhline(80.,color="#637381",ls=":",lw=1.)
    axes[0].axvline(43.5,color="#637381",ls="--",lw=.8)
    axes[0].set(xlabel="Model time",ylabel="Largest bulk cavity / all liquid (%)",
                title="Same pre-loss state and moving geometry")
    axes[0].legend(frameon=False,fontsize=8)
    c=s["successive_comparisons"]
    axes[1].plot([r["fine"] for r in c],[100.*r["max_common_share_difference"] for r in c],
                 "o-",color="#39788c",label="Maximum at common times")
    axes[1].plot([r["fine"] for r in c],[100.*r["final_share_difference"] for r in c],
                 "s--",color="#b07843",label="At t = 48")
    axes[1].set_xscale("log",base=2)
    axes[1].invert_xaxis()
    axes[1].set(xlabel="Finer hydraulic timestep",ylabel="Difference (percentage points)",
                title="Successive timestep comparison")
    axes[1].legend(frameon=False,fontsize=8)
    for ax in axes:
        ax.spines[["right","top"]].set_visible(False)
        ax.grid(axis="y",alpha=.25)
    fig.savefig(HERE/"common_state_refinement.png",dpi=180)


if __name__=="__main__": main()
