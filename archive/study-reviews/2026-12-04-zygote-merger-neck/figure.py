"""Compare measured neck area, the donor's water and slit transfer."""
import json

import matplotlib.pyplot as plt
import numpy as np

from run import HERE


def main():
    paths = (
        ("Instant pressure pooling", "branches/original-0.0025-512.json", "#5c5c66"),
        ("Finite flow, fixed walls", "refined/fixed-0.0003125-512.json", "#16786c"),
        ("Finite flow, moving walls", "refined/mobile-0.0003125-512.json", "#99521e"),
        ("Moving walls, slit flow blocked", "mechanism/mobile_flow_block-0.0025-512.json", "#514ea1"),
    )
    fig, axes = plt.subplots(3, 1, sharex=True, figsize=(8.6, 7.3), layout="constrained")
    for label, path, color in paths:
        data = json.loads((HERE / path).read_text())["checkpoints"]
        time = np.array([s["t"] for s in data])
        blocked = "blocked" in label
        if not blocked:
            axes[0].plot(time, [s["area"] * 1e4 for s in data], color=color, label=label)
        axes[1].plot(time, [s["pocket_volumes"][0] * 1e3 for s in data], color=color,
                     ls="--" if blocked else "-", label=label if blocked else None)
        if data[0]["slit_net"] is not None and not blocked:
            axes[2].plot(time, [s["slit_net"] * 1e3 for s in data], color=color)
    for ax in axes:
        ax.spines[["right", "top"]].set_visible(False)
        ax.axvline(16.4, color="0.65", lw=1, ls=":")
    axes[0].set_title("Replaying the transient opening in history 1311")
    axes[0].set_ylabel("Neck area (10⁻⁴ R²)")
    axes[0].legend(loc="upper right", frameon=False, fontsize=9)
    axes[1].set_ylabel("Donor water (10⁻⁵ embryo volumes)")
    axes[1].legend(loc="upper right", frameon=False, fontsize=9)
    axes[2].set_ylabel("Net slit transfer\n(10⁻⁵ embryo volumes)")
    axes[2].set_xlabel("Model time")
    axes[2].set_xlim(16, 18.4)
    fig.savefig(HERE / "neck_replay.png", dpi=160)


if __name__ == "__main__":
    main()
