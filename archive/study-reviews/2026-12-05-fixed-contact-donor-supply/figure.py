"""Compare fixed and moving contacts with primary and stronger donor supply."""
import json
from pathlib import Path
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
DONOR=HERE.parent/"2026-12-05-donor-only-replenishment"
COLORS={"none":"#626c76","film":"#317d94","maintenance":"#ac664d"}


def main():
    fig,axes=plt.subplots(1,3,figsize=(13.4,4.1),layout="constrained")
    for step,line in ((.5,"--"),(.25,"-")):
        for mode,color in COLORS.items():
            if mode=="none":
                path=HERE.parent/"2026-12-05-film-geometry-pressure-controls"/"branches"/f"{step:g}-geometry.json"
            else:
                path=HERE/mode/"branches"/f"{step:g}-1.json"
            x=json.loads(path.read_text())
            trace=[r for r in x["trace"] if r["t"]<31.]+x["tail"]
            name={"none":"No supply","film":"Film export replaced","maintenance":"Film and native losses replaced"}[mode]
            axes[0].plot([r["t"] for r in trace],[100.*r["share"] for r in trace],
                         color=color,ls=line,lw=1.4,label=name if step==.25 else None)
            h=x["inventory_trace"]
            axes[1].plot([r["t"] for r in h]+[42.],[r["dry_transfer_pl"] for r in h]+[x["via_dry_pl"]],
                         color=color,ls=line,lw=1.5)
            if mode!="none":
                axes[2].plot([r["t"] for r in h]+[42.],
                             [r["external_pl"] for r in h]+[x["external_pl"]],color=color,ls=line,lw=1.5)
    axes[0].set(title="Fixed contact geometry",ylabel="Water in largest bulk pocket (%)",ylim=(0,106))
    axes[1].set(title="Drainage via subthreshold contacts",ylabel="Gross relay flow (pL)")
    axes[2].set(title="External donor water",ylabel="Cumulative supply (pL)")
    axes[0].axhline(80.,color="#5a6470",ls=":",lw=1.)
    axes[0].legend(loc="upper left",fontsize=8,framealpha=.96,title="Dashed 0.5 / Solid 0.25")
    for ax in axes:
        ax.axvspan(37.,42.,color="#edf1f5",zorder=-5)
        ax.set_xlabel("Model time")
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="y",alpha=.24,lw=.6)
    fig.savefig(HERE/"fixed_contact_donor_supply.png",dpi=180)


if __name__=="__main__":
    main()
