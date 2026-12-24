"""Plot developmental opening and fluid fractions across controls."""
import json

import matplotlib.pyplot as plt
import numpy as np

from run import HERE, SEEDS


def main():
    legend = {
        "uniform": ("Uniform demand", "#777777"),
        "core": ("Core demand", "#16796d"),
        "core_slack": ("Core, 3% free expansion", "#da8135"),
        "permissive": ("Permissive mechanical load", "#543f97"),
    }
    fig, ax = plt.subplots(3, 1, sharex=True, figsize=(8.3, 8.1), layout="constrained")
    for seed in SEEDS:
        records = json.loads((HERE / f"history_{seed}.json").read_text())["records"]
        for arm, (name, color) in legend.items():
            sample = records[f"{arm}:0.02"]["snapshots"]
            time = [s["t"] for s in sample]
            label = name if seed == SEEDS[0] else None
            ax[0].plot(time, [s["open_water"] for s in sample], color=color, alpha=.75, label=label)
            ax[1].plot(time, [s["water"] for s in sample], color=color, alpha=.75)
            fractions = [s.get("share", np.nan) if s["open_water"] else np.nan for s in sample]
            ax[2].plot(time, fractions, color=color, alpha=.75)
    for panel in ax:
        panel.axvline(15, color="0.25", linestyle=":", lw=1)
        panel.spines[["right", "top"]].set_visible(False)
    ax[0].set_ylabel("Inflated contact pockets")
    ax[0].legend(loc="center right", frameon=False)
    ax[1].set_ylabel("Added fluid (% embryo volume)")
    ax[2].set_ylabel("Largest connected fluid share")
    ax[2].axhline(.8, color=".4", linestyle="--", lw=1)
    ax[2].set_ylim(0, 1.04)
    ax[2].set_xlabel("Model time")
    ax[0].set_title("Fluid opening and coalescence from three independently divided zygotes")
    ax[0].annotate("Last cleavage", (15, .98), xycoords=("data", "axes fraction"), xytext=(5, -2),
                   textcoords="offset points", va="top", color=".25")
    fig.savefig(HERE / "zygote_cavity_merger.png", dpi=170)


if __name__ == "__main__":
    main()
