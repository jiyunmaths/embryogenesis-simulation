"""Show the applied ligand and completion of sustained recovery in each history."""
import csv

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from benchmarks.stage_response import ligand_dip_rise as D


def main():
    with (D.OUT/"histories.csv").open() as f:
        rows=list(csv.DictReader(f))
    settings=[("flat","Neither (fixed)","#626770",":"),
              ("dip","Dip alone","#b55324","--"),
              ("rise","Rise alone","#675394","-."),
              ("sequence","Dip then rise","#166c76","-")]
    fig,axes=plt.subplots(1,2,figsize=(9.6,4.1))
    for arm,label,color,style in settings:
        with np.load(D.OUT/f"{arm}_fine.npz") as f:
            ligand=np.median(f["ligand"],axis=1)
        starts=np.array([int(r["any_first_durable_start"]) for r in rows if r["condition"]==arm])
        qualified=starts>=0
        counts=((starts[qualified,None]+24)<=D.L.HOURS).sum(axis=0)
        axes[0].plot(D.L.HOURS,ligand,color=color,ls=style,lw=2,label=label)
        axes[1].step(D.L.HOURS,counts,color=color,ls=style,lw=2.2,where="post")
    axes[0].set(title="Median ligand across preparations",ylabel="Ligand concentration (model units)",
                xlim=(70,194),xticks=[72,96,120,144,168,192])
    axes[1].set(title="Preparations completing a 24-hour recovery",ylabel="Preparations out of 48",
                xlim=(69,339),xticks=[72,120,168,216,264,336],yticks=[0,12,24,36,48],ylim=(-1.5,50))
    for ax in axes:
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="y",linewidth=.6,color="#ddd")
    fig.legend(*axes[0].get_legend_handles_labels(),loc="upper center",ncol=4,frameon=False)
    fig.supxlabel("Simulated hours after the kinetic changes were withdrawn",fontsize=11,y=.03)
    fig.subplots_adjust(left=.085,right=.969,top=.78,bottom=.19,wspace=.30)
    fig.savefig(D.L.ROOT/"docs/figures/ligand_dip_rise.png",dpi=170)
    plt.close(fig)


if __name__=="__main__":
    main()
