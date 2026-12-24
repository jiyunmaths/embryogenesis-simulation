"""Plot opening, donor-tag retention, and cavity share in the moving model."""
import json

import matplotlib.pyplot as plt

from run import HERE, SEEDS


def main():
    fig,ax = plt.subplots(3,2,sharex=True,sharey="row",figsize=(9.1,7.2),layout="constrained")
    for col,h in enumerate(SEEDS):
        for arm,clock in (("mobile",.5),("mobile",.25),("fixed",.5),("fixed",.25)):
            raw = json.loads((HERE/"branches"/f"{h}-{arm}-{clock:g}.json").read_text())
            tr = raw["trace"]
            state = raw["local"]
            tissue = [s for s in raw["snapshots"] if s["t"]>=18.]
            color = "#18796a" if arm=="mobile" else "#686b79"
            line = "-" if clock==.5 else "--"
            label = f"{'Pressure-driven rim' if arm=='mobile' else 'Fixed rim'}, Δt={clock:g}"
            ax[0,col].plot([r["t"] for r in tr],[r["area"]*1e4 for r in tr],
                           color=color,ls=line,lw=1.5,label=label)
            ax[1,col].plot([r["t"] for r in state],[r["receiver_tag"]*1e3 for r in state],color=color,ls=line,lw=1.5)
            ax[2,col].plot([r["t"] for r in tissue],[r["share"] for r in tissue],color=color,ls=line,lw=1.5)
        ax[0,col].set_title(f"History {h}")
        ax[2,col].set_xlabel("Model time")
        ax[2,col].axhline(.8,color=".68",lw=.8,ls=":")
        ax[2,col].set_ylim(0.,1.04)
        for panel in ax[:,col]:
            panel.spines[["top","right"]].set_visible(False)
    ax[0,0].set_ylabel("Target slit area (10⁻⁴ R²)")
    ax[1,0].set_ylabel("Donor water retained\n(10⁻⁵ dry embryo volumes)")
    ax[2,0].set_ylabel("Largest fluid share")
    ax[0,1].legend(loc="upper right",frameon=False,fontsize=7.5)
    fig.savefig(HERE/"moving_neck.png",dpi=160)


if __name__=="__main__":
    main()
