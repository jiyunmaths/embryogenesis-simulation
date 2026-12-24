"""Show cavity dominance, through-flow and cumulative water supplied to donors."""
from pathlib import Path
import json

import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent/"2026-12-05-unsupported-film-drainage/branches"
STYLES = (("0","#5d666e","No replacement"),("0.5","#b37242","50% replacement"),("1","#3b798a","100% replacement"),("maintenance","#677e48","Film and native losses"))


def main():
    fig,axes = plt.subplots(1,3,figsize=(13.4,4.2),layout="constrained")
    for step,linestyle in ((.5,"--"),(.25,"-")):
        for key,color,label in STYLES:
            if key=="maintenance":
                p = HERE/"maintenance"/"branches"/f"{step:g}-1.json"
                if not p.exists():
                    continue
            else:
                p = PARENT/f"{step:g}-1.json" if key=="0" else HERE/"branches"/f"{step:g}-{key}.json"
            x = json.loads(p.read_text())
            trace = [r for r in x["trace"] if r["t"]<31.]+x["tail"]
            histories = x["inventory_trace"]
            t = [r["t"] for r in histories]+[42.]
            tag = label if step==.25 else None
            axes[0].plot([r["t"] for r in trace],[100.*r["share"] for r in trace],
                         color=color,ls=linestyle,lw=1.4,label=tag)
            axes[1].plot(t,[r["dry_transfer_pl"] for r in histories]+[x["via_dry_pl"]],
                         color=color,ls=linestyle,lw=1.55)
            axes[2].plot(t,[r.get("external_pl",0.) for r in histories]+[x.get("external_pl",0.)],
                         color=color,ls=linestyle,lw=1.55)
    axes[0].set(title="Cavity dominance",ylabel="Water in largest bulk pocket (%)",ylim=(0,105))
    axes[1].set(title="Relay drainage",ylabel="Gross flow through drained sites (pL)")
    axes[2].set(title="Donor replenishment",ylabel="External donor water supplied (pL)")
    axes[0].axhline(80.,color="#667784",lw=1.,ls=":")
    axes[0].legend(loc="upper left",fontsize=8,framealpha=.96,title="Dashed 0.5  /  Solid 0.25")
    for ax in axes:
        ax.axvspan(37.,42.,color="#eef1f6",zorder=-4)
        ax.set_xlabel("Model time")
        ax.spines[["right","top"]].set_visible(False)
        ax.grid(axis="y",alpha=.27,lw=.65)
    fig.savefig(HERE/"donor_only_replenishment.png",dpi=180)


if __name__=="__main__":
    main()
