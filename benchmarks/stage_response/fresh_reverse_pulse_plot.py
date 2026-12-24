"""Plot the hourly marker bands of the two original cohorts after the 48-hour pulse."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from benchmarks.stage_response import fresh_reverse_pulse as s


def main():
    fig,axes=plt.subplots(3,1,figsize=(9.5,6.3),sharex=True)
    fig.subplots_adjust(left=.13,right=.961,top=.80,bottom=.115,hspace=.50)
    colors=("#276980","#b55632","#74936c","#dedad2")
    labels=("NANOG-dominant","GATA6-dominant","Double-positive","Intermediate")
    for ax,(env,origin,title) in zip(axes,(
            ("native",0,"NANOG origins   ·   endogenous ligand after withdrawal"),
            ("native",1,"GATA6 origins   ·   endogenous ligand after withdrawal"),
            ("common",0,"NANOG origins   ·   fixed ligand after withdrawal")),strict=True):
        with np.load(s.OUT/f"fine_DOP853_{env}_high48.npz") as f:
            band=np.concatenate([f["pulse"][:-1],f["follow"]])
            tagged=f["origins"]==origin
        curves=[(((band==k)&tagged).sum(-1)/tagged.sum(-1)).mean(1) for k in range(4)]
        times=np.arange(len(band))-48
        ax.stackplot(times,*curves,colors=colors,labels=labels,linewidth=0,step="post")
        ax.axvline(0,color="#302f2c",ls="--",lw=1.1)
        ax.set(title=title,ylim=(0,1),yticks=[0,.5,1],yticklabels=["0","50","100"])
        ax.title.set_fontsize(10)
        ax.spines[["top","right"]].set_visible(False)
    axes[1].set_ylabel("Tagged cells in each band (%)")
    axes[-1].set_xscale("symlog",linthresh=60)
    axes[-1].set_xlim(-48,1440)
    axes[-1].set_xticks([-48,0,24,48,96,240,480,960,1440],["−48","0","24","48","96","240","480","960","1440"])
    axes[-1].set_xlabel("Hours from pulse withdrawal (dashed line)")
    fig.suptitle("Responses to the same 48-hour high-ligand pulse",x=.04,y=.98,ha="left",fontsize=16,weight="bold")
    handles,_=axes[0].get_legend_handles_labels()
    fig.legend(handles,labels,loc="upper left",bbox_to_anchor=(.03,.934),ncol=4,frameon=False)
    fig.savefig(s.parent.ROOT/"docs/figures/fresh_reverse_pulse.png",dpi=155)
    plt.close(fig)


if __name__=="__main__":
    main()
