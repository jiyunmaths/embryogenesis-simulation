"""Compare connected fluid shares and apertures with matched fixed-wall runs."""
import json

import matplotlib.pyplot as plt

from run import HERE, PRE, SEEDS


def rows(directory,seed,name,dt):
    return json.loads((directory/"branches"/f"{seed}-{name}-{dt:g}.json").read_text())["snapshots"]


def main():
    fig,ax = plt.subplots(3,2,sharex=True,sharey="row",figsize=(9.1,7.3),layout="constrained")
    fields = ("share","apertures","pools")
    for col,h in enumerate(SEEDS):
        for arm,directory,color in (("all",HERE,"#217b70"),("fixed",PRE,"#686b79")):
            for dt,ls in ((.5,"-"),(.25,"--")):
                trace = [p for p in rows(directory,h,arm,dt) if p["t"]>=18.]
                label = f"{'All eligible edges' if arm=='all' else 'Fixed-rim comparison'}, Δt={dt:g}"
                for i,field in enumerate(fields):
                    ax[i,col].plot([p["t"] for p in trace],[p[field] for p in trace],
                                   color=color,ls=ls,lw=1.6,label=label)
        ax[0,col].set_title(f"History {h}")
        ax[0,col].axhline(.8,color=".65",lw=.8,ls=":")
        ax[0,col].set_ylim(0,1.05)
        ax[2,col].set_xlabel("Model time")
        for p in ax[:,col]:
            p.spines[["top","right"]].set_visible(False)
    ax[0,0].set_ylabel("Largest connected fluid share")
    ax[1,0].set_ylabel("Resolved apertures")
    ax[2,0].set_ylabel("Separate fluid compartments")
    ax[2,1].legend(frameon=False,fontsize=7.8,loc="upper right")
    fig.savefig(HERE/"all_pocket_necks.png",dpi=160)


if __name__=="__main__":
    main()
