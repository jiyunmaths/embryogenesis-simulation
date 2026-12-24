"""History-balanced marker trajectories in the four post-withdrawal swaps."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from benchmarks.stage_response import withdrawal_ligand_swap as s


def main():
    fig,axes=plt.subplots(2,2,figsize=(10.2,6.55),sharex=True,sharey=True)
    fig.subplots_adjust(left=.19,right=.96,bottom=.13,top=.77,hspace=.25,wspace=.12)
    time=np.arange(len(s.GRID))
    colors=("#23677f","#a64b2b")
    for row,origin in enumerate(("NANOG","GATA6")):
        histories=[]; traces=[]
        for path in sorted(s.OUT.glob(f"{origin}_fine_DOP853_*.npz")):
            with np.load(path) as f:
                histories.extend(f["histories"])
                traces.append(f["trace"][...,:2]/s.p.BOUNDS[:2])
        hist=np.asarray(histories)
        x=np.concatenate(traces,axis=1)
        for col,(r,d) in enumerate(((0,1),(1,0))):
            ax=axes[row,col]
            target=x[:,:,r,d]
            median_by_history=np.stack([np.median(target[:,hist==h],axis=1) for h in np.unique(hist)])
            lo,med,hi=np.quantile(median_by_history,[.25,.5,.75],axis=0)
            for channel,color,label in ((1,colors[0],"NANOG"),(0,colors[1],"GATA6")):
                ax.fill_between(time,lo[:,channel],hi[:,channel],color=color,alpha=.14)
                ax.plot(time,med[:,channel],color=color,lw=2,label=label)
            ax.set_xscale("symlog",linthresh=42)
            ax.set_xlim(0,1440);ax.set_ylim(-.02,1.03)
            ax.set_yticks([0,.25,.5,.75,1])
            ax.spines[["top","right"]].set_visible(False)
            if not row:
                ax.set_title(("Whole-preparation signal to\na singly pulsed cell",
                              "Single-cell signal to\na whole-preparation pulse target")[col],fontsize=11)
            if row:
                ticks=[0,24,72,240,720,1440]
                ax.set_xticks(ticks,list(map(str,ticks)))
    axes[0,0].set_ylabel("NANOG origin\n48-hour high pulse",labelpad=9,fontweight="semibold")
    axes[1,0].set_ylabel("GATA6 origin\n24-hour low pulse",labelpad=9,fontweight="semibold")
    fig.suptitle("Swapping the ligand signal after pulse withdrawal",x=.055,y=.98,ha="left",fontsize=16,fontweight="bold")
    fig.text(.055,.91,"Marker levels as fractions of their reference maxima. Lines and bands show the median and middle half of 40 preparations.",fontsize=9)
    fig.legend(*axes[0,0].get_legend_handles_labels(),loc="upper left",bbox_to_anchor=(.044,.895),frameon=False,ncol=2)
    fig.supxlabel("Simulated hours after withdrawal",y=.045,fontsize=11)
    fig.savefig(s.p.ROOT/"docs/figures/withdrawal_ligand_swap.png",dpi=150)
    plt.close(fig)


if __name__=="__main__":
    main()
