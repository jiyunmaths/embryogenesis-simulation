"""Compare volume-constrained native slits with the earlier rejection rule."""
import json
from pathlib import Path
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
PRE=HERE.parent/"2026-12-05-fixed-contact-donor-supply"


def main():
    fig,axes=plt.subplots(1,3,figsize=(13.2,4.1),layout="constrained")
    for step,line in ((.5,"--"),(.25,"-")):
        for corrected,color in ((False,"#929aa5"),(True,"#317b8c")):
            path=(HERE/"extended"/"maintenance"/"branches"/f"{step:g}-1.json") if corrected else PRE/"maintenance"/"branches"/f"{step:g}-1.json"
            x=json.loads(path.read_text())
            end=48. if corrected else 42.
            trace=[r for r in x["trace"] if r["t"]<31.]+x["tail"]
            label=("Water-constrained opening" if corrected else "Earlier rejected slits") if step==.25 else None
            axes[0].plot([r["t"] for r in trace],[100*r["share"] for r in trace],color=color,ls=line,lw=1.4,label=label)
            h=x["inventory_trace"]
            axes[1].plot([r["t"] for r in h]+[end],[r["dry_transfer_pl"] for r in h]+[x["via_dry_pl"]],
                         color=color,ls=line,lw=1.5)
            axes[2].plot([r["t"] for r in h]+[end],[r["external_pl"] for r in h]+[x["external_pl"]],
                         color=color,ls=line,lw=1.5)
    axes[0].set(title="Enclosed cavity persistence",ylabel="Water in largest bulk pocket (%)",ylim=(0,105))
    axes[1].set(title="Drainage through relay junctions",ylabel="Gross relay flow (pL)")
    axes[2].set(title="Donor replenishment",ylabel="External water supplied (pL)")
    axes[0].axhline(80.,color="#606e7c",lw=1,ls=":")
    axes[0].legend(title="Dashed 0.5 / Solid 0.25",loc="upper left",fontsize=8,framealpha=.96)
    for ax in axes:
        ax.axvspan(37.,42.,color="#edf1f5",zorder=-5)
        ax.axvspan(43.,48.,color="#e8eff1",zorder=-5)
        ax.set_xlabel("Model time")
        ax.spines[["right","top"]].set_visible(False)
        ax.grid(axis="y",alpha=.25,lw=.6)
    fig.savefig(HERE/"volume_constrained_slits.png",dpi=180)


if __name__=="__main__":
    main()
