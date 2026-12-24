"""Display absolute volumes and signed interval rates for the frozen stronger-path fit."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from study import HERE, OUT

def main():
    f=json.loads((OUT/"predictions.json").read_text())
    new=json.loads((OUT/"extra_images.json").read_text())
    arm=next(r for r in f["records"] if r["score"]["strict"])
    wave=np.array(arm["primary"]["curve"])
    obs=np.array(f["measurements"]["1.8"]); times=np.array(f["times"])
    fits=np.array(list(f["measurements"].values()))
    fig,axes=plt.subplots(1,3,figsize=(12.3,3.8),layout="constrained",gridspec_kw={"width_ratios":[1.,1.,1.13]})
    colors=["#236b74","#ad552e"]
    for j,ax in enumerate(axes[:2]):
        color=colors[j]
        ax.axvspan(5,30,color="#f0ede4")
        ax.plot(np.arange(66),wave[:,j],color=color,linewidth=2)
        ax.vlines(times,fits[:,:,j].min(axis=0),fits[:,:,j].max(axis=0),color="#71797b",lw=1.2)
        ax.scatter(times,obs[:,j],c="#273034",s=18,zorder=4)
        for im in new["images"]:
            measured=[q["tissue"]["volumes"][j] for q in im["readouts"].values()]
            v=im["readouts"]["1.8"]["tissue"]["volumes"][j]
            good=[q for q in measured if q is not None]
            if good:
                ax.vlines(im["time"],min(good),max(good),color="#634386")
            if v is not None:
                ax.scatter(im["time"],v,color="#634386",marker="D",s=25,zorder=5)
        ax.set(title="Pocket "+("A","B")[j],xlabel="Minutes after 08:35",ylabel="Volume (pL)",ylim=(0,None))
    ax=axes[2]
    new_rates=new["comparison"][arm["arm"]+"_"+str(arm["cap"])]["five_minute_change"]["points"]
    for j,color in enumerate(colors):
        c=np.array(list(f["rates"].values()))[:,2:,j]
        y=list(np.array(f["rates"]["1.8"])[2:,j])
        low=list(c.min(axis=0)); high=list(c.max(axis=0))
        model=list(np.array(arm["score"]["interval_rates"])[2:,j])
        for p in new_rates[j::2]:
            y.append(np.nan if p["measured"] is None else p["measured"]/5)
            low.append(np.nan if p["low"] is None else p["low"]/5)
            high.append(np.nan if p["high"] is None else p["high"]/5)
            model.append(p["predicted"]/5)
        x=np.arange(4)+(j-.5)*.18
        ax.vlines(x,low,high,color=color,alpha=.7)
        ax.scatter(x,y,color=color,s=27)
        ax.scatter(x,model,marker="x",color="black",s=28)
    ax.axhline(0,c="#777",lw=.8)
    ax.axvline(1.5,c="#aba7a6",ls=":",lw=1.)
    ax.set(title="Net volume change",xlabel="Interval (minutes after 08:35)",ylabel="Rate (pL/min)",
           xticks=np.arange(4),xticklabels=["5–30","30–60","30–35","60–65"])
    handles=[Line2D([],[],color="#606263",label="Fitted model"),Line2D([],[],c="#273034",ls="",marker="o",label="Movie"),
             Line2D([],[],c="#634386",ls="",marker="D",label="Additional image")]
    axes[0].legend(handles=handles,loc="lower left",fontsize=8,framealpha=.95,edgecolor="none")
    ax.legend(handles=[Line2D([],[],color=c,ls="",marker="o",label=s) for c,s in zip(colors,("A","B"))]+
              [Line2D([],[],color="black",ls="",marker="x",label="Model")],ncol=3,fontsize=8,loc="best")
    for ax in axes: ax.spines[["top","right"]].set_visible(False)
    fig.savefig(HERE/"e2_drainage.png",dpi=150)
    plt.close(fig)

if __name__=="__main__":
    main()
