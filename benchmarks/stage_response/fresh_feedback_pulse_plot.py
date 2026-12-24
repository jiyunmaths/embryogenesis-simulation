"""Plot formation by preparation and the intact cohort's tracked pulse responses."""
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from benchmarks.stage_response import fresh_feedback_pulse as s


def main():
    results = json.loads((s.REVIEW/"assessment.json").read_text())
    fig, axes = plt.subplots(1,3,figsize=(13,4),gridspec_kw={"width_ratios":[1.05,1,1]})
    fig.subplots_adjust(left=.143,right=.99,bottom=.23,top=.74,wspace=.38)
    ax = axes[0]
    values = [results["formation"][a]["fine"]["formed"] for a in s.ARMS]
    y = np.arange(4)
    ax.barh(y,values,color=["#274c61","#929da2","#929da2","#477c84"],height=.55)
    ax.set_yticks(y,["Intact","Self-activation 75%","Self-activation 50%","Secretion 50%"],
                  fontsize=9)
    ax.tick_params(axis="y",length=0,pad=5)
    for row,value in enumerate(values):
        ax.text(value+1,row,str(value),va="center",fontsize=11,fontweight="bold")
    ax.invert_yaxis()
    ax.set(xlim=(0,50),xticks=[0,12,24,36,48],xlabel="Preparations forming both groups (of 48)")
    ax.set_title("Formation",loc="left",fontweight="bold",pad=12)
    for ax,marker,branch,ori in ((axes[1],"GATA6","low",1),(axes[2],"NANOG","high",0)):
        with np.load(s.OUT/f"intact_fine_native_{branch}.npz") as data:
            ids = data["ids"]
            trace = np.concatenate([data["pulse"],data["follow"][1:]],axis=0)
        gn = trace[:,:,:-1].reshape(len(trace),len(ids),s.CELLS,4)[...,:2]/s.BOUNDS[:2]
        per_prep = []
        for i,h in enumerate(ids):
            with np.load(s.OUT/f"formation_{h:02d}.npz") as f:
                mask = s.tags(f["states"][-11:,0,0,None]).all(0)[0,:,ori]
            per_prep.append(np.median(gn[:,i,mask,:],axis=1))
        low,med,high = np.quantile(per_prep,[.25,.5,.75],axis=0)
        t=np.arange(len(trace))
        ax.axvspan(0,24,color="#dedbd2",alpha=.65)
        for i,col,name in ((0,"#a24e26","GATA6"),(1,"#1a6980","NANOG")):
            ax.fill_between(t,low[:,i],high[:,i],color=col,alpha=.18)
            ax.plot(t,med[:,i],color=col,label=name,linewidth=2)
        ax.set_xscale("symlog",linthresh=24,linscale=.7)
        ax.set_xlim(0,512)
        ax.set_xticks([0,24,72,240,504],["0","24","72","240","504"])
        ax.set(ylim=(-.025,1.06),yticks=[0,.25,.5,.75,1],xlabel="Hours from pulse start")
        ax.set_title(f"{marker}-origin cells",loc="left",fontweight="bold",pad=12)
    axes[1].set_ylabel("Fraction of marker reference maximum")
    axes[2].legend(loc="upper center",bbox_to_anchor=(.5,-.25),ncol=2,frameon=False,fontsize=9)
    for ax in axes:
        ax.spines[["top","right"]].set_visible(False)
    fig.suptitle("Feedback during formation and after an opposing signal",x=.065,y=.97,
                 ha="left",fontsize=17,fontweight="bold")
    fig.text(.065,.845,"Pulse panels show intact feedback. Gray marks the 24-hour pulse. Lines and bands show medians and interquartile ranges across 40 preparations.",fontsize=10)
    fig.savefig(s.ROOT/"docs/figures/fresh_feedback_pulse.png",dpi=160,bbox_inches="tight")
    plt.close(fig)


if __name__=="__main__":
    main()
