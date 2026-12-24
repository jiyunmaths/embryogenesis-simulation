"""Compare visible marker profiles with full circuit settlement across preparations."""
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from benchmarks.stage_response import post_handoff_settling as s


def main():
    with (s.REVIEW/"targets.csv").open() as stream:
        rows=[r for r in csv.DictReader(stream) if r["panel"]=="fine_focal"]
    fig, axes=plt.subplots(1,2,figsize=(9.0,3.8),sharex=True,sharey=True,layout="constrained")
    for ax,(origin,title) in zip(axes,[("NANOG","High pulse · double-positive"),("GATA6","Low pulse · GATA6-dominant")],strict=True):
        local=[r for r in rows if r["origin"]==origin]
        preps=sorted({r["preparation"] for r in local})
        for field,color,style,label in [
                ("durable_marker_entry_since_handoff","#00836c","--","Marker profile persists"),
                ("durable_settlement_since_handoff","#72345f","-","Marker profile persists and circuit settles")]:
            per_prep=np.array([max(int(r[field]) for r in local if r["preparation"]==i) for i in preps])
            hours=np.arange(551)
            ax.step(hours,(per_prep[:,None]<=hours).sum(axis=0),where="post",color=color,
                    linestyle=style,label=label,linewidth=2)
            last=int(per_prep.max())
            ax.scatter(last,40,color=color,zorder=3,s=28)
            ax.annotate(f"{last} h",(last,40),xytext=(4,5),textcoords="offset points",
                        ha="left",color=color,fontsize=9)
        ax.set_title(title,fontsize=11,loc="left")
        ax.set_xlim(-6,555)
        ax.set_ylim(-1,45)
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="y",alpha=.17)
    axes[0].set_ylabel("Preparations with every target qualifying (of 40)")
    axes[1].legend(loc="lower right",fontsize=8,frameon=False)
    fig.supxlabel("Simulated hours after the ligand handoff",fontsize=10)
    fig.savefig(s.p.ROOT/"docs/figures/post_handoff_settling.png",dpi=180)
    plt.close(fig)


if __name__=="__main__":
    main()
