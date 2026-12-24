"""Show the number of linked wet pockets and concentration into one pocket."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

HERE = Path(__file__).resolve().parent
COLORS = ("#293745", "#488c87", "#4059a8", "#b24c31")


def main():
    fig, axs = plt.subplots(2, 2, figsize=(9.6, 5.5), sharex=True, sharey="row")
    for i, seed in enumerate((1314, 1315)):
        axs[0, i].set_title(f"History {seed}")
        for color, strength in zip(COLORS, (0, .008, .08, .8), strict=True):
            row = json.loads((HERE/"branches"/f"{seed}-0.25-{strength:g}.json").read_text())
            trace = row["exchange_trace"]
            time = [r["t"] for r in trace]
            axs[0, i].step(time, [r["group_size"] for r in trace], color=color, where="post", lw=1.4,
                           label=f"{strength:g}")
            axs[1, i].plot(time, [r["individual_share"]*100 for r in trace], color=color, lw=1.4)
        axs[0, i].yaxis.set_major_locator(MaxNLocator(integer=True, nbins=6))
        axs[1, i].axhline(80., color="#81878f", linestyle=":", linewidth=1)
        axs[1, i].set_xlabel("Model time")
        axs[1, i].set_ylim(0, 103.)
        for ax in axs[:, i]:
            ax.axvspan(31., 36., color="#e7eaf0", zorder=0)
            ax.set_xlim(10, 36)
            ax.grid(axis="y", alpha=.2)
            ax.spines[["top", "right"]].set_visible(False)
    axs[0, 0].set_ylabel("Largest connected group\n(wet pockets)")
    axs[1, 0].set_ylabel("Water in largest\nindividual pocket (%)")
    handles, labels = axs[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=4, frameon=False, title="Added conductance")
    fig.suptitle("Allowing flow between all enclosed wet neighbors")
    fig.tight_layout(rect=(0, .105, 1, .95))
    fig.savefig(HERE/"wet_connectivity.png", dpi=170, bbox_inches="tight")


if __name__ == "__main__":
    main()
