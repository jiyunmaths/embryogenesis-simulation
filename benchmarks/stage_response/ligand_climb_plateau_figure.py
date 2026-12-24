"""Plot the per-history ligand interventions and 24-hour recovery frequency."""
import csv

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from benchmarks.stage_response import ligand_climb_plateau as C


def main():
    stats=C.S.read(C.OUT/"assessment.json")["arms"]
    with (C.OUT/"histories.csv").open() as f:
        rows=list(csv.DictReader(f))
    styles=[("climb","Climb, then baseline","#ae4c23","--"),("step_now","Step at +72 h","#665090","-."),
            ("climb_plateau","Climb, then plateau","#146b72","-"),("flat","Fixed baseline","#626771",":")]
    fig,ax=plt.subplots(1,2,figsize=(9.7,4.05))
    for arm,label,color,style in styles:
        with np.load(C.data_path(arm,0)) as f:
            med=np.median(f["ligand"],axis=1)
        st=np.array([int(r["any_first_durable_start"]) for r in rows if r["arm"]==arm])
        assert len(st)==48
        completed=((st[st>=0,None]+24)<=C.L.HOURS).sum(axis=0)
        assert completed[-1] == stats[arm+"_fine"]["events"]["any_first_durable_start"]["n"]
        ax[0].plot(C.L.HOURS,med,color=color,ls=style,lw=2,label=label)
        ax[1].step(C.L.HOURS,completed,where="post",color=color,ls=style,lw=2.1)
    ax[0].set(title="Median imposed ligand",ylabel="Ligand concentration (model units)",
              xlim=(70,338),xticks=[72,120,168,240,336])
    ax[1].set(title="Completed a 24-hour recovery",ylabel="Preparations out of 48",ylim=(-1.7,50),
              yticks=[0,12,24,36,48],xlim=(70,338),xticks=[72,120,168,240,336])
    for panel in ax:
        panel.grid(axis="y",lw=.6,color="#ddd")
        panel.spines[["top","right"]].set_visible(False)
    fig.legend(*ax[0].get_legend_handles_labels(),loc="upper center",ncol=4,frameon=False,fontsize=9.5)
    fig.supxlabel("Simulated hours after withdrawal of the kinetic changes",fontsize=10.5,y=.03)
    fig.subplots_adjust(left=.085,right=.965,top=.77,bottom=.19,wspace=.3)
    fig.savefig(C.L.ROOT/"docs/figures/ligand_climb_plateau.png",dpi=170)
    plt.close(fig)


if __name__=="__main__":
    main()
