"""Plot the hourly fraction of tagged cells in their original marker band."""
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from benchmarks.stage_response import subset_kinetics_withdrawal as W


def main():
    results = W.S.read(W.OUT / "assessment.json")
    fig, panels = plt.subplots(2, 3, sharex=True, sharey=True, figsize=(10, 5.5))
    colors = ["#166582", "#b35229"]
    for col, label in enumerate(W.MASKS):
        with np.load(W.OUT / f"{label}.npz") as data:
            classes = W.S.classify(data["states"][0])
        for row, age in enumerate(W.AGES):
            ax = panels[row, col]
            series = classes[row]
            base = series[0, 0]
            for tag, color in enumerate(colors):
                selected = (base == tag)
                for b, style in enumerate(("--", "-")):
                    fraction = (series[b][:, selected] == tag).mean(axis=1)
                    scored = results["cases"][f"{label}-{age}"]["fine"]["72"]["tags"][("NANOG", "GATA6")[tag]]
                    assert fraction[-1] == scored[W.BRANCHES[b]]["kept"] / scored["cells"]
                    ax.plot(W.HOURS, fraction, style, color=color, lw=1.8 if b else 1.25,
                            alpha=1 if b else .8)
            ax.grid(axis="y", color="#dddddd", lw=.6)
            ax.spines[["top", "right"]].set_visible(False)
            ax.set(xticks=[0, 24, 48, 72], xlim=(0, 72), ylim=(-.03, 1.04),
                   yticks=[0, .25, .50, .75, 1.0], yticklabels=["0%", "25%", "50%", "75%", "100%"])
            if row == 0:
                ax.set_title(label.capitalize() + " changes")
            if col == 0:
                ax.set_ylabel(f"Withdrawal at {age} h")
    handles = [Line2D([0], [0], color=colors[0], label="Initially NANOG-dominant"),
               Line2D([0], [0], color=colors[1], label="Initially GATA6-dominant"),
               Line2D([0], [0], color="#333", label="Restored kinetics"),
               Line2D([0], [0], color="#333", ls="--", label="Maintained kinetics")]
    fig.suptitle("Tagged cells in their original marker band at each hourly reading", fontsize=15, y=.99)
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.52, .945), ncol=4,
               frameon=False, fontsize=9)
    fig.supxlabel("Hours after the two copies of each preparation were separated", y=.025, fontsize=10)
    fig.subplots_adjust(left=.085, right=.985, top=.79, bottom=.13, wspace=.12, hspace=.23)
    fig.savefig(W.ROOT / "docs/figures/subset_kinetics_withdrawal.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    main()
