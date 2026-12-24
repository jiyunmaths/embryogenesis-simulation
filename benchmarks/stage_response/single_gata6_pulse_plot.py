"""Track the same GATA6-origin targets and their endogenous ligand pools."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from benchmarks.stage_response import single_gata6_pulse as s


def main():
    ids,_,tag=s.cohort.source("fine")
    times=np.arange(-s.HOURS,max(s.cohort.HORIZONS)+1)
    hist=[]; local=[]; pool=[]
    for path in sorted(s.OUT.glob("fine_DOP853_*.npz")):
        with np.load(path) as z:
            cells=z["targets"]; row=np.arange(len(cells))
            hist.extend(z["histories"])
            local.append(np.concatenate((z["pulse"][:-1,row,cells],z["follow"][:,row,cells])))
            pool.append(np.concatenate((z["pulse_ligand"][:-1],z["ligand"])))
    history=np.array(hist)
    local=np.concatenate(local,axis=1); pool=np.concatenate(pool,axis=1)
    local_frac=np.stack([(local[:,history==h]==0).mean(1) for h in ids],axis=1)
    local_pool=np.stack([pool[:,history==h].mean(1) for h in ids],axis=1)
    with np.load(s.paired.control_path("fine","DOP853","low24")) as z:
        classes=np.concatenate((z["pulse"][:-1],z["follow"]))
        whole_pool=np.concatenate((z["pulse_ligand"][:-1],z["ligand"]))
    whole_frac=np.stack([(classes[:,j,tag[j]==1]==0).mean(1) for j in range(len(ids))],axis=1)
    with np.load(s.paired.control_path("fine","DOP853","sham")) as z:
        classes=z["classes"][:len(times)]
        sham_frac=np.stack([(classes[:,j,tag[j]==1]==0).mean(1) for j in range(len(ids))],axis=1)
        sham_pool=z["ligand"][:len(times)]
    fig,axes=plt.subplots(2,1,figsize=(9.1,5.9),sharex=True)
    fig.subplots_adjust(top=.80,left=.13,right=.96,bottom=.13,hspace=.34)
    for name,color,style,fraction,signal in (
        ("Single-cell pulse","#16677b","-",local_frac,local_pool),
        ("Whole-preparation pulse","#a44a21","--",whole_frac,whole_pool),
        ("Untreated","#666666",":",sham_frac,sham_pool)):
        axes[0].plot(times,100*fraction.mean(1),color=color,linestyle=style,lw=2,label=name)
        lo,med,hi=np.quantile(signal,[.25,.5,.75],axis=1)
        axes[1].plot(times,med,color=color,linestyle=style,lw=2)
        axes[1].fill_between(times,lo,hi,color=color,alpha=.10)
    for ax in axes:
        ax.axvspan(-s.HOURS,0,color="#d8d8d8",alpha=.24,zorder=-1)
        ax.axvline(0,color="#303030",ls=":",lw=.9)
        ax.spines[["right","top"]].set_visible(False)
    axes[0].set(ylim=(-4,104),yticks=[0,50,100],ylabel="Targets in NANOG band (%)")
    axes[1].set_ylabel("Shared ligand (model units)")
    axes[1].set_xscale("symlog",linthresh=48)
    ticks=[-24,0,24,48,96,240,480,960,1440]
    axes[1].set(xlim=(times[0],times[-1]),xticks=ticks,xticklabels=list(map(str,ticks)),
                xlabel="Simulated hours from pulse withdrawal")
    fig.suptitle("GATA6-origin cells after a 24-hour low-ligand pulse",x=.035,y=.975,
                 ha="left",weight="bold",fontsize=16)
    fig.legend(*axes[0].get_legend_handles_labels(),loc="upper left",bbox_to_anchor=(.025,.92),
               ncol=3,frameon=False)
    fig.savefig(s.p.ROOT/"docs/figures/single_gata6_pulse.png",dpi=150)
    plt.close(fig)


if __name__=="__main__":
    main()
