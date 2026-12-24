"""Compare the observed signaling, inherited profiles and shapes."""
import matplotlib.pyplot as plt

from verify import read, HERE, SEEDS, COARSE, FINE


def main():
    fig, axes = plt.subplots(4, 2, sharex=True, sharey="row", figsize=(10.6, 8.8), layout="constrained")
    colors = {"full":"#24776e", "no_cue":"#57565f", "identity_cut":"#a1711e",
              "pump_off":"#3571ad", "signal_geometry_cut":"#7d4d8f"}
    labels = {"full":"Full feedback", "no_cue":"Zero cue", "identity_cut":"Identity feedback cut",
              "pump_off":"Pumping off", "signal_geometry_cut":"Dry-scaffold signaling"}
    fields = ("f_log_sd", "stable", "water", "env_axis")
    for col, seed in enumerate(SEEDS):
        for arm, color in colors.items():
            raw = read(seed, arm, COARSE)
            s = raw["snapshots"]
            t = [r["t"] for r in s]
            for row, field in enumerate(fields):
                ax = axes[row, col]
                values = ([r["inner_counts"][0] for r in s] if field=="stable" else [r[field] for r in s])
                ax.plot(t, values, color=color, label=labels[arm] if row==0 and col==0 else None, lw=1.4,
                        ls="--" if arm in ("no_cue", "signal_geometry_cut") else "-")
        fine = read(seed, "full", FINE)["snapshots"]
        for row, field in enumerate(fields):
            values = [r["inner_counts"][0] if field=="stable" else r[field] for r in fine]
            axes[row,col].plot([s["t"] for s in fine], values, color=".2", ls=":", lw=1.3,
                               label="Full feedback, finer clock" if row==0 and col==0 else None)
        axes[0,col].set_title(f"History {seed}")
        axes[3,col].set_xlabel("Model time")
        for ax in axes[:, col]:
            ax.axvline(16.5, color=".6", ls=":", lw=.9)
            ax.spines[["top","right"]].set_visible(False)
    axes[0,0].set_ylabel("Spatial SD of log ligand")
    axes[1,0].set_ylabel("N-high inner cells")
    axes[2,0].set_ylabel("Added fluid (% dry volume)")
    axes[3,0].set_ylabel("Whole-tissue axis ratio")
    axes[0,0].legend(frameon=False, fontsize=7.8, loc="best")
    fig.savefig(HERE/"closed_loop.png",dpi=160)


if __name__=="__main__":
    main()
