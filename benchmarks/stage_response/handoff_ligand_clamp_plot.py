"""Show paired ligand histories and intracellular rates in previously slow targets."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from benchmarks.stage_response import handoff_ligand_clamp as s


def main():
    s.verify()
    fig,axes=plt.subplots(2,2,sharex=True,figsize=(9,5.3),layout="constrained")
    for column,(origin,direction,component) in enumerate((("NANOG","High pulse","GATA6"),("GATA6","Low pulse","ERK"))):
        # First member (by preparation and cell ID) of the previously tied slowest set.
        prior=s.read(s.base.REVIEW/"assessment.json")[origin]["fine_focal"]["last_targets"]
        h,c=min((r["preparation"],r["cell"]) for r in prior)
        for stem,ids,cells,_,signals,*_ in s.model.chunks(origin,"fine","DOP853"):
            selected=np.flatnonzero((ids==h)&(cells==c))
            if not len(selected):
                continue
            j=selected.item()
            cut=s.base.CUT[origin]
            hours=np.arange(721)
            name=f"{origin}_fine_focal_{stem}.npz"
            with s.reference(name) as recorded, np.load(s.OUT/name) as held:
                for data,color,style,label in ((recorded,"#285f9c","-","Recorded ligand"),
                                               (held,"#b64b18","--","Ligand held fixed")):
                    signal=(signals[cut+hours,j,0] if label=="Recorded ligand" else
                            np.full(len(hours),held["handoff_ligand"][j]))
                    axes[0,column].plot(hours,signal,color=color,linestyle=style,label=label,lw=2)
                    rates=data["normalized_rate"][:,j,:,s.COMPONENT[origin]]
                    rate=np.max(np.abs(rates),axis=1)
                    settled=int(s.quiet_after(rate[:,None],1e-6)[0])
                    ax=axes[1,column]
                    ax.semilogy(hours,np.maximum(rate[hours],1e-12),linestyle=style,color=color,lw=1.8)
                    ax.scatter(settled,rate[settled],color=color,s=28,zorder=4)
                    ax.annotate(f"{settled} h",(settled,rate[settled]),xytext=(0,9),
                                textcoords="offset points",ha="center",color=color,fontsize=9)
            axes[0,column].set_title(f"{direction} · preparation {h}, cell {c}",fontsize=10,loc="left")
            axes[0,column].ticklabel_format(axis="y",style="plain",useOffset=False)
            axes[1,column].set_ylabel(f"Absolute normalized {component} rate")
            axes[1,column].set_ylim(1e-9,1e-1)
            axes[1,column].axhline(1e-6,color=".45",ls=":",zorder=0)
            break
    axes[0,0].set_ylabel("Ligand at the target")
    axes[0,1].legend(loc="center right",frameon=False,fontsize=8)
    for ax in axes.flat:
        ax.set_xlim(0,720)
        ax.spines[["top","right"]].set_visible(False)
    fig.supxlabel("Simulated hours after handoff",fontsize=10)
    fig.savefig(s.p.ROOT/"docs/figures/handoff_ligand_clamp.png",dpi=180)
    plt.close(fig)


if __name__=="__main__":
    main()
