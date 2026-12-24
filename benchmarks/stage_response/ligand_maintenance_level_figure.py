"""Plot maintenance of each marker group across paired constant-ligand doses."""
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from benchmarks.stage_response import ligand_maintenance_level as M


def run():
    with (M.REVIEW/"doses.csv").open() as f:
        rows = list(csv.DictReader(f))
    results = M.S.read(M.REVIEW/"assessment.json")["summary"]
    fig, axes = plt.subplots(1,2,figsize=(10.6,4.3), sharey=True, layout="constrained")
    for ax, axis, title, unit in zip(axes,("absolute","fraction"),
            ("One concentration for all preparations","Each preparation’s own plateau rise"),
            ("Shared ligand concentration (model units)","Baseline-to-plateau rise retained (%)")):
        subset = [r for r in rows if r["level"]=="fine" and r["axis"]==axis]
        factor = 100 if axis=="fraction" else 1
        x = [float(r["dose"])*factor for r in subset]
        assert all(r["GATA6"] == r["both"] for r in subset)
        for key,label,color,style in (("NANOG","NANOG group","#23686b","--"),
                                     ("both","GATA6 group and both groups","#382c60","-")):
            ax.plot(x,[int(r[key]) for r in subset],style,lw=2 if key!="both" else 1.6,
                    color=color,label=label,marker="." if key=="both" else None,ms=3)
        threshold = results[axis]["both_steps"]["thresholds"]["both"]["48"]
        if threshold:
            at = threshold["lowest"]*factor
            ax.axvline(at,color=".5",lw=.8,ls="--",zorder=0)
            ax.plot(at,48,marker="o",mfc="white",mec="#382c60",ms=6,zorder=4)
            fmt = f"{at:g}" if axis=="absolute" else f"{at:g}%"
            ax.annotate(f"48/48 at {fmt}",(at,48),xytext=(10,-30),textcoords="offset points",
                        ha="left",va="center",fontsize=9,arrowprops={"arrowstyle":"-","color":".45"})
        ax.set(title=title,xlabel=unit,ylim=(-1,51),yticks=[0,12,24,36,48])
        ax.grid(axis="y",alpha=.16)
        ax.spines[["top","right"]].set_visible(False)
    axes[0].set_ylabel("Preparations retaining the same cells for 24 h")
    handles,labels=axes[0].get_legend_handles_labels()
    fig.legend(handles,labels,loc="outside lower center",ncols=3,frameon=False)
    fig.savefig(M.T.L.ROOT/"docs/figures/ligand_maintenance_level.png",dpi=180)
    plt.close(fig)


if __name__=="__main__":
    run()
