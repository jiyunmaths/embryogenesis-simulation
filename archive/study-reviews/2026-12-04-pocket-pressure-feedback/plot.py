"""Compare the leading-pocket water share with local and all-pairs transport."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
COLORS = {1: "#39464f", 2: "#3c7d72", 4: "#a13d32"}


def main():
    fig, axes = plt.subplots(1, 2, figsize=(9.8, 4.2), sharey=True, sharex=True)
    for ax, mode, title, factors in zip(axes, ("local", "all"), ("Retained local links", "Ideal all-pairs links"),
                                        ((1,2,4),(1,4)), strict=True):
        for f in factors:
            row = json.loads((HERE/"branches"/f"0.25-{f}-{mode}.json").read_text())
            trace = row["exchange_trace"]
            ax.plot([s["t"] for s in trace], [100*s["individual_share"] for s in trace], color=COLORS[f],
                    lw=2., label=f"{f}× curvature")
            if mode=="local":
                last=row["last_connected"]
                ax.vlines(last, 0, 5, color=COLORS[f], linewidth=2)
        ax.axvspan(31,36,color="#e5eaf0",zorder=0)
        ax.axvline(18,color="#9ba1a8",lw=1,ls=":")
        ax.axhline(80,color="#5e626d",lw=1,ls=":")
        ax.set_xlim(14.,36.)
        ax.set_ylim(0,103)
        ax.set_xticks([14,18,22,26,30,34])
        ax.set_xlabel("Model time")
        ax.set_title(title)
        ax.grid(alpha=.2,axis="y")
        ax.spines[["top","right"]].set_visible(False)
    axes[0].set_ylabel("Water in largest individual pocket (%)")
    fig.suptitle("Pressure feedback and drainage in history 1314")
    handles,labels=axes[0].get_legend_handles_labels()
    fig.legend(handles,labels,loc="lower center",frameon=False,ncol=3)
    fig.tight_layout(rect=(0,.09,1,.94))
    fig.savefig(HERE/"pressure_feedback.png",dpi=170,bbox_inches="tight")


if __name__=="__main__":
    main()
