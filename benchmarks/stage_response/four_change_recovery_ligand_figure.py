"""Compare actual imposed ligand and longitudinal mixed-group prevalence."""
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from benchmarks.stage_response import four_change_recovery_ligand as R
from benchmarks.stage_response import long_kinetics_withdrawal_score as Q


def main():
    report = R.S.read(R.OUT/"assessment.json")["conditions"]
    labels = [("live","Live and own-trajectory replay","#164e68","-"),
              ("fixed72","Fixed at +72 h","#a54625","--"),
              ("matched","Fixed at matched exposure","#675094","-.")]
    fig,axes = plt.subplots(1,3,figsize=(11.4,3.85),sharex=True)
    for arm,label,color,style in labels:
        with np.load(R.OUT/f"{arm}_fine.npz") as data:
            ligand=data["ligand"]
            cls=R.S.classify(data["states"])
        mixed=Q.group([cls==0,cls==1])
        by_time=np.maximum.accumulate(mixed,axis=0).sum(axis=1)
        stats=report[arm+"_fine"]["events"]
        assert by_time[-1]==stats["any_first"]["n"] and mixed[-1].sum()==stats["any_at_end"]
        for ax,y in zip(axes,[np.median(ligand,axis=1),by_time,mixed.sum(axis=1)],strict=True):
            ax.plot(R.L.HOURS,y,ls=style,color=color,lw=2.1,label=label)
    for ax in axes:
        ax.set(xlim=(69,338),xticks=[72,120,168,240,336])
        ax.spines[["right","top"]].set_visible(False)
        ax.grid(axis="y",linewidth=.65,color="#dedede")
    axes[0].set(ylabel="Ligand concentration (model units)",title="Median shared ligand")
    for ax,title in zip(axes[1:],["Ever recovered by this hour","Mixed at this hour"],strict=True):
        ax.set(ylim=(-1.5,50),yticks=[0,12,24,36,48],ylabel="Preparations out of 48",title=title)
    fig.legend(*axes[0].get_legend_handles_labels(),loc="upper center",ncol=3,frameon=False)
    fig.supxlabel("Simulated hours after the kinetic changes were withdrawn",fontsize=10,y=.035)
    fig.subplots_adjust(top=.77,bottom=.2,left=.072,right=.975,wspace=.32)
    fig.savefig(R.L.ROOT/"docs/figures/four_change_recovery_ligand.png",dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    main()
