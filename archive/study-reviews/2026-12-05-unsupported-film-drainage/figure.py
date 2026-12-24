"""Compare cavity dominance, median film height and dry-junction exchange."""
from pathlib import Path
import json
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
COLORS = {"sealed":"#5a616e","0.5":"#297a91","1":"#854972","1.5":"#b67538"}


def main():
    fig,axes = plt.subplots(1,3,figsize=(13.6,4.3),layout="constrained")
    for suffix,color in COLORS.items():
        for step,line in ((.5,"--"),(.25,"-")):
            x = json.loads((HERE/"branches"/f"{step:g}-{suffix}.json").read_text())
            trace = [r for r in x["trace"] if r["t"]<31.]+x["tail"]
            hist = x["inventory_trace"]
            label = ("Sealed" if suffix=="sealed" else f"{suffix}× load") if step==.25 else None
            axes[0].plot([r["t"] for r in trace],[100.*r["share"] for r in trace],color=color,ls=line,label=label)
            axes[1].plot([r["t"] for r in hist],[r["median_conducting_nm"] for r in hist],color=color,ls=line)
            axes[2].plot([r["t"] for r in hist],[r["dry_transfer_pl"] for r in hist],color=color,ls=line)
    axes[0].axvspan(37.,42.,color="#eef1f6",zorder=-4)
    axes[0].axhline(80.,color="#61707c",ls=":",lw=.95)
    axes[0].set(ylabel="Water in largest bulk pocket (%)",title="Cavity dominance",ylim=(0,106))
    axes[1].set(ylabel="Median gap among wet films (nm)",title="Film aperture")
    axes[2].set(ylabel="Gross transfer through dry sites (pL)",title="Drainage through relay junctions")
    axes[0].legend(frameon=True,framealpha=.95,loc="lower right",fontsize=8,ncol=2,
                   title="Dashed Δt 0.5 / Solid Δt 0.25")
    for ax in axes:
        ax.set_xlabel("Model time")
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="y",alpha=.23,lw=.65)
    fig.savefig(HERE/"unsupported_film_drainage.png",dpi=180)


if __name__=="__main__":
    main()
