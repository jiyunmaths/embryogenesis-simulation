"""Plot uninterrupted image tracks and the measured and modeled e2 volume split."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from shared import HERE, OUT

def main():
    growth,hyd,audit=(json.loads((OUT/(s+".json")).read_text()) for s in ("growth","hydraulics","audit"))
    fig,axes=plt.subplots(2,2,figsize=(10.4,7.1),layout="constrained")
    for ax,(emb,group) in zip(axes[0],growth["embryos"].items()):
        tr=group["results"]["1.8"]["tissue"]; t0,t1=group["window"]
        for j,seg in enumerate(("forward","peak_segment")):
            r=tr[seg]
            xs=[(f["frame"]-t0)*.5 for f in r]
            ax.plot(xs,[f["observed"] for f in r],".-",lw=2.1,color="#13646b",label="Tracked center" if not j else None)
            ax.plot(xs,[f["predicted"] for f in r],"--",lw=1.8,color="#a9512f",label="Fixed outer tip" if not j else None)
        if emb.endswith("1"):
            ax.axvspan(1.5,2.,color="#dce2e1",label="No enclosed mask")
        else:
            f=tr["peak_segment"][0]
            ax.annotate("Smaller pocket's track",xy=(.5,f["observed"]),xytext=(1.0,.79),
                        arrowprops=dict(arrowstyle="->",lw=.7),fontsize=9)
        ax.set(title=emb.split("_")[-1]+"  ·  Pocket position",xlabel="Hours from first ≥1 pL detection",
               ylabel="Distance from visible center / tissue radius",ylim=(.24,.84))
        ax.legend(loc="lower left",fontsize=8,frameon=False)
    ax=axes[1,0]; w=audit["water"]
    curves=w["plot_volumes"]
    times=np.array(hyd["time_min"])
    ax.axvspan(5,30,color="#eeede7",label="Observed crossover window")
    ax.axhline(50,color="#777",lw=.8)
    for k,title,color in (("uniform","Uniform pumping","#386683"),("pump_B_8","8× in B","#939c45"),("pump_B_16","16× in B","#ae4137")):
        v=np.array(curves[k])
        ax.plot(w["plot_time"],100*v[:,1]/v.sum(axis=1),color=color,lw=1.8,label=title)
    v=np.array(hyd["measurements"]["1.8"])
    ax.scatter(times,100*v[:,1]/v.sum(axis=1),c="black",s=20,zorder=4,label="Movie")
    ax.set(title="e2  ·  Which pocket leads?",xlabel="Minutes after 08:35",ylabel="B’s share of the pair (%)",ylim=(0,102))
    ax.legend(loc="lower right",fontsize=8,facecolor="white",framealpha=1.,edgecolor="none")
    ax=axes[1,1]
    xs=np.arange(3)
    names=["Movie","Uniform pump","16× pump in B"]
    endpoint=np.array([v[-1],curves["uniform"][-1],curves["pump_B_16"][-1]])
    for j,(label,color) in enumerate((("Pocket A","#386683"),("Pocket B","#bb6343"))):
        bars=ax.bar(xs+(j-.5)*.34,endpoint[:,j],width=.33,color=color,label=label)
        ax.bar_label(bars,fmt="%.1f",fontsize=8,padding=2)
    ax.set(xticks=xs,xticklabels=names,title="e2  ·  Volume after one hour",ylabel="Volume (pL)",ylim=(0,133))
    ax.legend(loc="upper left",frameon=False,fontsize=9)
    for ax in axes.ravel():
        ax.spines[["top","right"]].set_visible(False)
    fig.savefig(HERE/"pocket_comparison.png",dpi=145)
    plt.close(fig)

if __name__=="__main__":
    main()
