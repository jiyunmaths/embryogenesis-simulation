"""Plot relay throughput at each clock and the largest pocket's volume share."""
import json
from pathlib import Path

import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent/"2026-12-05-unsupported-film-drainage/branches"
COLORS = {
    "live": ("#5a626a","Live reference"),
    "geometry": ("#3f7e4f","Geometry fixed"),
    "pressure": ("#a74860","Film pressures fixed"),
    "both": ("#326888","Both fixed"),
    "observed": ("#b67738","Only initial wet heads fixed"),
}


def main():
    fig,axes = plt.subplots(1,3,figsize=(13.4,4.1),layout="constrained")
    for (step,line),ax in zip(((.5,"--"),(.25,"-")),axes[:2],strict=True):
        for arm,(color,label) in COLORS.items():
            p = PARENT/f"{step:g}-1.json" if arm=="live" else HERE/"branches"/f"{step:g}-{arm}.json"
            x = json.loads(p.read_text())
            h = x["inventory_trace"]
            t = [r["t"] for r in h]+[42.]
            values = [r["dry_transfer_pl"] for r in h]+[x["via_dry_pl"]]
            ax.plot(t,values,color=color,lw=1.7,label=label)
            trace = [r for r in x["trace"] if r["t"]<31.]+x["tail"]
            axes[2].plot([r["t"] for r in trace],[100.*r["share"] for r in trace],
                         color=color,lw=1.3,ls=line)
        ax.set_title(f"Developmental step {step:g}")
    yrange = (0.,max(ax.get_ylim()[1] for ax in axes[:2]))
    for ax in axes[:2]:
        ax.set_ylim(yrange)
        ax.axvspan(37.,42.,color="#eef1f6",zorder=-4)
    axes[0].set_ylabel("Gross transfer via drained sites (pL)")
    axes[0].legend(loc="upper left",fontsize=8,framealpha=.96)
    axes[2].set_title("Cavity dominance")
    axes[2].set_ylabel("Water in largest bulk pocket (%)")
    axes[2].set_ylim(0,105)
    axes[2].axvspan(37.,42.,color="#eef1f6",zorder=-4)
    axes[2].axhline(80.,color="#586471",ls=":",lw=1.)
    axes[2].text(.03,.96,"Dashed 0.5   Solid 0.25",transform=axes[2].transAxes,va="top",fontsize=8)
    for ax in axes:
        ax.set_xlabel("Model time")
        ax.spines[["right","top"]].set_visible(False)
        ax.grid(axis="y",alpha=.27,lw=.65)
    fig.savefig(HERE/"geometry_pressure_controls.png",dpi=180)


if __name__=="__main__":
    main()
