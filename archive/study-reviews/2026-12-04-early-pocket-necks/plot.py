"""Plot resolved slit overlap and fluid dominance for matched timing arms."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from verify import CASES, HERE, SEEDS, TIMESTEPS, read_branch

STYLE = {
    "first_wet": ("#127a78", "-", "Enable at first wet pair"),
    "delayed": ("#905416", "--", "Enable from t = 18"),
}


def opening_trace(run):
    events = {}
    for episode in run["edge_episodes"]:
        for name, change in (("start", 1), ("end", -1)):
            t = round(episode[name], 9)
            events[t] = events.get(t, 0) + change
    level = 0
    times, levels = [9.], [0]
    for t, change in sorted(events.items()):
        level += change
        times.append(t)
        levels.append(level)
    return times+[36.], levels+[level]


def main():
    fig, axes = plt.subplots(2, 4, figsize=(13, 5.4), sharex=True, sharey="row",
                             gridspec_kw={"height_ratios": [1, 1.45]})
    handles = []
    for col, (seed, dt) in enumerate((seed, dt) for seed in SEEDS for dt in TIMESTEPS):
        top, bottom = axes[:, col]
        top.set_title(f"History {seed}\nCoupling step {dt:g}", fontsize=10)
        for case in CASES:
            row = read_branch(seed, case, dt)
            color, ls, label = STYLE[case]
            top.step(*opening_trace(row), where="post", color=color, ls=ls, lw=1.6)
            snapshots = row["snapshots"]
            line, = bottom.plot([s["t"] for s in snapshots], [100*s["share"] for s in snapshots],
                                color=color, ls=ls, lw=1.6, label=label)
            if col == 0:
                handles.append(line)
        for ax in (top, bottom):
            ax.axvline(18, color="#8e959c", lw=1, ls=":")
            ax.grid(axis="y", color="#dce3e8", lw=.7)
            ax.spines[["top", "right"]].set_visible(False)
            ax.set_xlim(9, 36)
            ax.set_xticks([12, 18, 24, 30, 36])
        bottom.axvspan(31, 36, color="#dde3e9", alpha=.65, zorder=0)
        bottom.axhline(80, color="#586571", lw=1, ls=":")
        bottom.set_ylim(0, 103)
        bottom.set_xlabel("Model time")
    axes[0, 0].set_ylabel("Qualifying slits open\nat the same time")
    axes[1, 0].set_ylabel("Water in leading\ncomponent (%)")
    max_open = max(max(ax.get_ylim()[1], 1.) for ax in axes[0])
    axes[0, 0].set_yticks(range(int(max_open)+1))
    axes[0, 0].set_ylim(-.07, max_open+.12)
    fig.suptitle("Pressure opening from the first wet neighboring pair", fontsize=15)
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False)
    fig.tight_layout(rect=(0, .085, 1, .94), h_pad=1.1)
    fig.savefig(HERE/"slit_timing.png", dpi=170, bbox_inches="tight")


if __name__ == "__main__":
    main()
