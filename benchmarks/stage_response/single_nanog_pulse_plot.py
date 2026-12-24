"""History-balanced marker-band and extracellular ligand comparisons."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from benchmarks.stage_response import single_nanog_pulse as study


def main():
    cohort=study.cohort
    ids,_,origins=cohort.source("fine")
    bands=[]; pools=[]; histories=[]
    for path in sorted(study.OUT.glob("fine_DOP853_*.npz")):
        with np.load(path) as f:
            c=f["targets"]; r=np.arange(len(c))
            histories.extend(f["histories"])
            bands.append(np.concatenate((f["pulse"][:-1,r,c],f["follow"][:,r,c])))
            pools.append(np.concatenate((f["pulse_ligand"][:-1],f["ligand"])))
    single=np.concatenate(bands,axis=1)
    local_pool=np.concatenate(pools,axis=1)
    histories=np.array(histories)
    with np.load(study.control_path("fine","DOP853","high48")) as f:
        whole=np.concatenate((f["pulse"][:-1],f["follow"]))
        whole_pool=np.concatenate((f["pulse_ligand"][:-1],f["ligand"]))
    with np.load(study.control_path("fine","DOP853","sham")) as f:
        untreated_pool=f["ligand"][:len(single)]
    times=np.arange(len(single))-48
    fig,axes=plt.subplots(3,1,figsize=(9.6,6.7),sharex=True,
                          gridspec_kw={"height_ratios":[1,1,1.5]})
    fig.subplots_adjust(top=.79,bottom=.11,left=.105,right=.96,hspace=.63)
    colors=("#276980","#b55632","#74936c","#dedad2")
    labels=("NANOG-dominant","GATA6-dominant","Double-positive","Intermediate")
    for k,ax in enumerate(axes[:2]):
        rates=[]
        for t in range(4):
            if k==0:
                by_hist=np.stack([(single[:,histories==h]==t).mean(1) for h in ids])
            else:
                by_hist=np.stack([(whole[:,j,origins[j]==0]==t).mean(1) for j in range(len(ids))])
            rates.append(by_hist.mean(0))
        ax.stackplot(times,*rates,colors=colors,linewidth=0,step="post",labels=labels)
        ax.set_ylim(0,1); ax.set_yticks([0,1],["0%","100%"])
        ax.set_title(("NANOG-origin targets in single-cell pulses","Same targets in whole-preparation pulses")[k],
                     fontsize=11,loc="left",weight="semibold")
    local_by_hist=np.stack([local_pool[:,histories==h].mean(1) for h in ids],axis=1)
    ligand_ax=axes[-1]
    for values,color,name,style in ((local_by_hist,"#9c482e","Single-cell pulse","-"),
                                    (whole_pool,"#216679","Whole-preparation pulse","-"),
                                    (untreated_pool,"#605b61","Untreated","--")):
        lo,med,hi=np.quantile(values,[.25,.5,.75],axis=1)
        ligand_ax.fill_between(times,lo,hi,color=color,alpha=.11)
        ligand_ax.plot(times,med,c=color,ls=style,lw=1.8,label=name)
    ligand_ax.set_title("Shared ligand across preparations",fontsize=11,loc="left",weight="semibold")
    ligand_ax.set_ylabel("Ligand (model units)")
    ligand_ax.legend(frameon=False,ncol=3,fontsize=8,loc="upper right")
    for ax in axes:
        ax.spines[["top","right"]].set_visible(False)
        ax.axvline(0,color="#302f2c",ls=":",lw=1.)
    ligand_ax.set_xscale("symlog",linthresh=60)
    ticks=[-48,0,24,48,96,240,480,960,1440]
    ligand_ax.set(xlim=(-48,1440),xticks=ticks,xticklabels=[str(x) for x in ticks],
                  xlabel="Simulated hours from withdrawal")
    fig.suptitle("One targeted cell and a whole-tissue pulse have different outcomes",
                 x=.03,y=.975,ha="left",fontsize=15,weight="bold")
    fig.legend(*axes[0].get_legend_handles_labels(),ncol=4,frameon=False,loc="upper left",bbox_to_anchor=(.025,.92))
    fig.savefig(study.p.ROOT/"docs/figures/single_nanog_pulse.png",dpi=150)
    plt.close(fig)


if __name__=="__main__":
    main()
