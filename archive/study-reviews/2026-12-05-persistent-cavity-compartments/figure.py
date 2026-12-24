"""Compare persistent spatial cavities with contact-attached pocket remapping."""
import json
from pathlib import Path
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
OLD=HERE.parent/"2026-12-05-moving-constrained-donor-supply"/"moving"/"branches"


def main():
    fig,axes=plt.subplots(1,3,figsize=(13.4,4.1),layout="constrained")
    for step,line in ((.5,"--"),(.25,"-")):
        for persistent,color in ((False,"#919aa5"),(True,"#337c91")):
            p=(HERE/"qualified"/"persistent"/"branches" if persistent else OLD)/f"{step:g}-1.json"
            x=json.loads(p.read_text())
            trace=[r for r in x["trace"] if r["t"]<31.]+x["tail"]
            name=("Persistent compartments" if persistent else "Redistribute at contact loss") if step==.25 else None
            axes[0].plot([r["t"] for r in trace],[100.*r["share"] for r in trace],
                         color=color,ls=line,lw=1.4,label=name)
            h=x["inventory_trace"]
            axes[1].plot([r["t"] for r in h]+[48.],[r["dry_transfer_pl"] for r in h]+[x["via_dry_pl"]],
                         color=color,ls=line,lw=1.5)
            axes[2].plot([r["t"] for r in h]+[48.],[r["external_pl"] for r in h]+[x["external_pl"]],
                         color=color,ls=line,lw=1.5)
    axes[0].set(title="Enclosed cavity persistence",ylabel="Water in largest bulk pocket (%)",ylim=(0,105))
    axes[1].set(title="Flow through relay junctions",ylabel="Gross relay exchange (pL)")
    axes[2].set(title="Donor replenishment",ylabel="External water supplied (pL)")
    axes[0].axhline(80.,color="#606a75",ls=":",lw=1.)
    axes[0].legend(title="Dashed 0.5 / Solid 0.25",loc="upper left",fontsize=8,framealpha=.96)
    for ax in axes:
        ax.axvspan(43.,48.,color="#edf1f5",zorder=-5)
        ax.set_xlabel("Model time")
        ax.spines[["right","top"]].set_visible(False)
        ax.grid(axis="y",alpha=.25,lw=.6)
    fig.savefig(HERE/"persistent_cavity_compartments.png",dpi=180)


if __name__=="__main__":
    main()
