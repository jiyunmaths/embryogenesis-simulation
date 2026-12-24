"""Show call-dependent capture timing and the attracting wet/dry cutoff."""
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE=Path(__file__).resolve().parent


def main():
    summary=json.loads((HERE/"summary.json").read_text())
    probes=json.loads((HERE/"probe-summary.json").read_text())
    fig,axes=plt.subplots(1,3,figsize=(14.,4.3),layout="constrained")
    a=summary["traced"]
    steps=[x["step"] for x in a]
    axes[0].loglog(steps,[x["first_film"]-43.5 for x in a],"o-",color="#39788c",label="First film opens")
    axes[0].loglog(steps,[x["first_donor"]-43.5 for x in a],"s--",color="#b07843",label="First donor active")
    axes[0].set(xlabel="Hydraulic timestep",ylabel="Delay after t = 43.5",title="Legacy capture depends on call frequency")
    axes[0].legend(frameon=False,fontsize=8)
    old=json.loads((HERE/"replay/branches/0.00125.json").read_text())
    rows=sorted(old["micro"]+old["boundaries"],key=lambda r:r["t"])
    axes[1].plot([r["t"] for r in rows],[100.*r["share"] for r in rows],color="#a5adb5",lw=1.,label="Legacy dt 0.00125, complete")
    colors=("#39788c","#b07843","#8b493b","#173c5c")
    for x,color in zip(summary["aligned"],colors):
        p=HERE/"aligned"/f"{x['step']:g}-{x['event_tolerance']:g}.json"
        data=json.loads(p.read_text())
        by_time={round(r["t"],12):r for r in data["micro"]+data["boundaries"]+data["zero_rows"]}
        times=sorted(by_time)
        axes[1].plot(times,[100.*by_time[t]["share"] for t in times],color=color,lw=1.3,
                     label=f"Aligned {x['step']:g} / {x['event_tolerance']:g}")
        axes[1].plot(times[-1],100.*by_time[times[-1]]["share"],"x",color=color,ms=6)
    axes[1].axhline(80.,color="#637381",ls=":",lw=1.)
    axes[1].set(xlabel="Model time",ylabel="Dominant bulk share (%)",title="Alignment stops before t = 48",xlim=(43.,48.))
    axes[1].legend(frameon=False,fontsize=6.5,loc="lower right")
    below=[next(p["free_rate"] for p in x["probes"] if p["epsilon"]==1e-9 and p["side"]==-1 and p["probe_step"]==5e-10) for x in probes]
    above=[next(p["free_rate"] for p in x["probes"] if p["epsilon"]==1e-9 and p["side"]==1 and p["probe_step"]==5e-10) for x in probes]
    ix=np.arange(4)
    axes[2].bar(ix-.18,below,.36,color="#39788c",label="Just below wet cutoff")
    axes[2].bar(ix+.18,above,.36,color="#b07843",label="Just above wet cutoff")
    axes[2].axhline(0.,color="#637381",lw=.8)
    axes[2].set(xticks=ix,xticklabels=["0.00125\n1e-6","0.0025\n1e-6","0.0025\n5e-7","0.005\n1e-6"],
                xlabel="Maximum step / event tolerance",ylabel="Free-water rate (model units)",
                title="Both sides push toward the cutoff")
    axes[2].legend(frameon=False,fontsize=8,loc="lower left")
    for ax in axes:
        ax.spines[["right","top"]].set_visible(False)
        ax.grid(axis="y",alpha=.2)
    fig.savefig(HERE/"event_alignment_diagnostic.png",dpi=180)


if __name__=="__main__": main()
