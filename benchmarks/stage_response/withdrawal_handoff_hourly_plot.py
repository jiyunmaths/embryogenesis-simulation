"""Plot paired preparation outcomes around the two hourly handoff boundaries."""
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

from benchmarks.stage_response import withdrawal_handoff_hourly as s


def main():
    with (s.REVIEW/"hourly_counts.csv").open() as stream:
        rows = [r for r in csv.DictReader(stream) if r["clock"]=="fine" and r["solver"]=="DOP853"
                and r["splice"]=="sharp" and r["endpoint_hour"]=="1440"]
    fig, axes = plt.subplots(1,2,figsize=(9,4.1),layout="constrained")
    panels = [("NANOG", "High pulse · double-positive endpoint", (156,162), "#764070"),
              ("GATA6", "Low pulse · GATA6-dominant endpoint", (120,128), "#127468")]
    for ax,(origin,title,(lo,hi),color) in zip(axes,panels,strict=True):
        pts = [(int(r["handoff_hour"]),int(r["unanimous_preparations"])) for r in rows
               if r["origin"]==origin and lo<=int(r["handoff_hour"])<=hi]
        hours,counts = zip(*pts,strict=True)
        ax.scatter(hours,counts,c=color,s=42,zorder=3)
        ax.plot(hours,counts,c=color,alpha=.45,linewidth=1.3)
        ax.axhline(40,color=".7",ls="--",lw=.8)
        ax.set_title(title,loc="left",fontsize=11)
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
        ax.set_ylim((-.8,44) if origin=="NANOG" else (36.5,40.55))
        ax.set_yticks([0,10,20,30,40] if origin=="NANOG" else [37,38,39,40])
        first = next(h for h,c in pts if c==40)
        ax.annotate(f"+{first} h",(first,40),xytext=(0,10),textcoords="offset points",
                    ha="center",color=color,fontweight="bold",fontsize=10)
        ax.spines[["right","top"]].set_visible(False)
        ax.grid(axis="y",alpha=.15)
    fig.supylabel("Preparations where all targets reach the stated endpoint",fontsize=10)
    fig.supxlabel("Hour of the whole-to-single ligand handoff after withdrawal",fontsize=10)
    fig.savefig(s.p.ROOT/"docs/figures/withdrawal_handoff_hourly.png",dpi=180)
    plt.close(fig)


if __name__=="__main__":
    main()
