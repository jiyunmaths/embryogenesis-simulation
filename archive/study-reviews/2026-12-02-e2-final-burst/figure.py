"""Plot within-burst volume changes and conditional fluxes across segmentations."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from forecast import HERE, load

def main():
    pred=load(HERE/"forecasts.json")
    obs=load(HERE/"measurements.json")
    stats=load(HERE/"results.json")["thresholds"]
    time=np.array(pred["time_min"])
    fig,axs=plt.subplots(2,2,figsize=(10.5,7.1),layout="constrained")
    cutoffs=("1.5","1.8","2.1")
    styles={"unchanged":("#666666","--"),"transfer":("#0072B2","--"),"supply":("#D55E00",":"),
            "both":("#009E73","-"),"straight_line":("#333333",":")}
    names={"unchanged":"Earlier model","transfer":"Less A-to-B transfer","supply":"Less B supply",
           "both":"Both reduced","straight_line":"Straight line"}
    colors={"1.5":"#AA7B42","1.8":"#222629","2.1":"#8374AE"}
    for i,ax in enumerate(axs[0]):
        for key in cutoffs:
            v=np.array([r["thresholds"][key]["adjacent_tissue"]["volumes"] for r in obs["frames"]],dtype=float)[:,i]
            ax.plot(time,v-v[0],".-",color=colors[key],alpha=1. if key=="1.8" else .65,
                    markersize=4 if key=="1.8" else 3,lw=1.5 if key=="1.8" else .8,
                    label="Images, cutoff "+key)
        for name,r in pred["arms"].items():
            y=np.array(r["volumes"])[:,i]
            color,style=styles[name]
            ax.plot(time,y-y[0],ls=style,color=color,lw=1.4,label=names[name])
        ax.set(title=f"Pocket {'AB'[i]}",ylabel="Volume change since +60 min (pL)",xlabel="Elapsed time (min)")
    axs[0,1].legend(fontsize=7,loc="upper left",ncol=2,frameon=False)
    for ax,param,title in zip(axs[1],("transfer_pL_min","B_supply_pL_min"),("Inferred A-to-B transfer","Inferred external supply to B")):
        for key,offset in zip(cutoffs,(-.09,0,.09)):
            if "windows" not in stats[key]: continue
            vals=stats[key]["windows"]
            data=[vals[f"minute_{i}"]["ols"][param] for i in range(1,6)]
            ax.plot(np.arange(60.5,65)+offset,data,"o-",lw=1,markersize=4,color=colors[key],label="cutoff "+key)
            for name,start,end in (("first_half",60,62.5),("second_half",62.5,65)):
                ax.hlines(vals[name]["ols"][param],start,end,colors=colors[key],linestyles="--",lw=1.1)
        ax.axhline(0,color=".75",lw=.75)
        ax.set(title=title,ylabel="Model-implied rate (pL/min)",xlabel="Elapsed time (min)")
    for ax in axs.ravel():
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="y",color=".9",lw=.6)
    fig.suptitle("Embryo e2  |  The final five minutes",fontsize=15,weight="bold")
    fig.savefig(HERE/"final_burst.png",dpi=170)
    plt.close(fig)

if __name__=="__main__":
    main()
