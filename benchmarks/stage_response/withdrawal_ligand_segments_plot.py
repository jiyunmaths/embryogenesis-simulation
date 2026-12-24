"""Final marker groups for early-only and late-only ligand exchanges."""
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch,Rectangle

from benchmarks.stage_response import withdrawal_ligand_segments as study

PALETTE=(("NANOG","#23677f"),("GATA6","#aa502c"),("double_positive","#759368"),("other","#b3a9bd"),
         ("drifting","#dbbe70"),("variable","#ccc9c2"))


def main():
    data=json.loads((study.REVIEW/"assessment.json").read_text())
    fig,axes=plt.subplots(2,1,figsize=(9,6.5),sharex=True)
    fig.subplots_adjust(left=.255,right=.965,top=.77,bottom=.14,hspace=.52)
    arms=[("single","early"),("single","late"),("whole","early"),("whole","late")]
    used=set()
    for ax,origin,title in zip(axes,("NANOG","GATA6"),
                              ("NANOG-origin cells after a high pulse","GATA6-origin cells after a low pulse"),strict=True):
        rows=data["results"][f"{origin}_fine_DOP853_sharp"]
        for j,(recipient,swap) in enumerate(arms):
            for k,cut in enumerate(study.SPLITS):
                record=next(r for r in rows if r["horizon"]==1440 and r["recipient"]==recipient and r["swap"]==swap and r["split"]==cut)
                x=k-.45
                for label,col in PALETTE:
                    count=record["endpoints"].get(label,0)
                    if count:
                        width=.90*count/record["targets"]
                        ax.add_patch(Rectangle((x,j-.37),width,.74,facecolor=col,lw=0))
                        x+=width; used.add(label)
        ax.set_title(title,loc="left",fontsize=12,weight="semibold",pad=8)
        ax.set_yticks(range(4),["Single pulse · early swap","Single pulse · late swap",
                                "Whole pulse · early swap","Whole pulse · late swap"])
        ax.set_xlim(-.55,len(study.SPLITS)-.45); ax.set_ylim(3.55,-.58)
        ax.axhline(1.5,color="#c7c7c7",lw=.8)
        ax.tick_params(axis="both",length=0)
        ax.set_xticks(range(len(study.SPLITS)),[str(x) for x in study.SPLITS])
        ax.tick_params(axis="x",labelbottom=True)
        ax.get_xticklabels()[study.SPLITS.index(study.PRIMARY)].set_fontweight("bold")
        for spine in ax.spines.values():
            spine.set_visible(False)
    fig.suptitle("Which part of the ligand signal changes the final marker state?",
                 x=.035,y=.98,ha="left",fontsize=15,weight="bold")
    fig.text(.035,.916,"Color shows the state at +1440 hours. Mixed colors show the fraction of targets in each state.",fontsize=10)
    handles=[Patch(facecolor=c,label={"NANOG":"NANOG-dominant","GATA6":"GATA6-dominant","double_positive":"Double-positive"}.get(label,label))
             for label,c in PALETTE if label in used]
    fig.legend(handles=handles,loc="upper left",bbox_to_anchor=(.025,.895),frameon=False,ncol=len(handles))
    axes[-1].set_xlabel("Boundary between early and late signal (simulated hours after withdrawal)",labelpad=9)
    fig.savefig(study.p.ROOT/"docs/figures/withdrawal_ligand_segments.png",dpi=155)
    plt.close(fig)


if __name__=="__main__":
    main()
