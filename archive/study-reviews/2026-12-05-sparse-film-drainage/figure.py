"""Compare bulk cavity share and charged film volume across live panels."""
import json
from pathlib import Path

import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
COLORS = {8:"#246f87",16:"#a34f65"}


def main():
    fig, axes = plt.subplots(1,3,figsize=(13.2,4.1),layout="constrained")
    for pane, dt in zip(axes[:2],(.5,.25),strict=True):
        for cap, color in COLORS.items():
            for paid in (True,False):
                mode = "paid" if paid else "zero"
                x = json.loads((HERE/"branches"/f"{dt:g}-{cap}-{mode}.json").read_text())
                trace = [r for r in x["trace"] if r["t"]<31.]+x["tail"]
                pane.plot([r["t"] for r in trace],[100.*r["share"] for r in trace],
                          color=color,ls="-" if paid else "--",lw=1.55,
                          label=f"{cap} routes, {'charged' if paid else 'zero storage'}")
                if paid:
                    bank = x["inventory_trace"]
                    axes[2].plot([r["t"] for r in bank],[r["stored_pl"] for r in bank],
                                 color=color,lw=1.5,ls="-" if dt==.25 else ":",
                                 label=f"{cap} routes, Δt={dt:g}")
        pane.axvspan(37.,42.,color="#edf1f6",zorder=-4)
        pane.axhline(80.,color="#596473",ls=":",lw=.95)
        pane.set(xlabel="Model time",ylim=(0,106),title=f"Developmental step {dt:g}")
    axes[0].set_ylabel("Water in largest bulk pocket (%)")
    axes[2].set(xlabel="Model time",ylabel="Water held in films (pL)",title="Charged film inventory",ylim=(0,None))
    axes[0].legend(loc="lower center",framealpha=.96,fontsize=8,ncol=2)
    axes[2].legend(loc="upper right",framealpha=.96,fontsize=8)
    for ax in axes:
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="y",alpha=.25,lw=.65)
    fig.savefig(HERE/"sparse_film_drainage.png",dpi=180)


if __name__=="__main__":
    main()
