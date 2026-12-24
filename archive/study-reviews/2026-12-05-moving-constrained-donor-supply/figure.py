"""Compare cavity survival and water supply with fixed and moving contacts."""
import json
from pathlib import Path
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
FIXED=HERE.parent/"2026-12-05-volume-constrained-slits/extended/maintenance/branches"


def main():
    fig,axes=plt.subplots(1,3,figsize=(13.4,4.1),layout="constrained")
    for step,line in ((.5,"--"),(.25,"-")):
        for moving,color in ((False,"#929ba5"),(True,"#357b8f")):
            p=(HERE/"moving"/"branches" if moving else FIXED)/f"{step:g}-1.json"
            x=json.loads(p.read_text())
            trace=[r for r in x["trace"] if r["t"]<31.]+x["tail"]
            label=("Moving contacts" if moving else "Fixed contacts") if step==.25 else None
            axes[0].plot([r["t"] for r in trace],[100.*r["share"] for r in trace],
                         color=color,ls=line,lw=1.4,label=label)
            h=x["inventory_trace"]
            axes[1].plot([r["t"] for r in h]+[48.],[r["dry_transfer_pl"] for r in h]+[x["via_dry_pl"]],
                         color=color,ls=line,lw=1.5)
            axes[2].plot([r["t"] for r in h]+[48.],[r["external_pl"] for r in h]+[x["external_pl"]],
                         color=color,ls=line,lw=1.5)
    axes[0].set(title="Enclosed cavity persistence",ylabel="Water in largest bulk pocket (%)",ylim=(0,105))
    axes[1].set(title="Flow through drained junctions",ylabel="Gross relay flow (pL)")
    axes[2].set(title="Donor replenishment",ylabel="External water supplied (pL)")
    axes[0].axhline(80.,color="#5d6974",lw=1.,ls=":")
    axes[0].legend(title="Dashed 0.5 / Solid 0.25",loc="upper left",fontsize=8,framealpha=.96)
    for ax in axes:
        ax.axvspan(43.,48.,color="#edf1f5",zorder=-5)
        ax.set_xlabel("Model time")
        ax.spines[["right","top"]].set_visible(False)
        ax.grid(axis="y",alpha=.25,lw=.6)
    fig.savefig(HERE/"moving_constrained_donor_supply.png",dpi=180)


if __name__=="__main__":
    main()
