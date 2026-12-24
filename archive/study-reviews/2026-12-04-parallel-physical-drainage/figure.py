"""Plot frozen rate capacity, live dominance and the remap water ledger."""
from pathlib import Path
import json

import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
COLORS = {0: "#536173", 20: "#317b7a", 50: "#ca7540", 100: "#993e68", "wet": "#6356a0"}
STEPS = ((.5, "--"), (.25, "-"))
WATER_PL = 2.68082573106329


def trace(folder, step, gap):
    data = json.loads((HERE/folder/f"{step:g}-{gap:g}.json").read_text())
    return ([row for row in data["individual_trace"] if row["t"]<31.]
            + data.get("individual_from31", data["individual_tail"]))


def main():
    fixed = json.loads((HERE/"fixed.json").read_text())
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.25), layout="constrained")
    for time, marker in ((18, "o"), (24, "s")):
        rows = [x for x in fixed if x["t"]==time]
        gaps = [x["gap_nm"] for x in rows]
        ratio = [x["to_leader_by31_pl"]/x["redistribution_to80_pl"] for x in rows]
        axes[0].plot(gaps, ratio, marker=marker, label=f"Geometry at t = {time}")
    axes[0].axhline(1., color="#47505d", linewidth=1, linestyle=":")
    axes[0].set(yscale="log", xlabel="Supported gap (nm)",
                ylabel="Projected inflow / water needed for 80%", title="Frozen geometry and pressure")
    axes[0].set_xticks([20, 50, 100])
    axes[0].legend(frameon=False)

    has_extension = all((HERE/d/f"{step:g}-100.json").exists()
                        for d in ("extended-branches","extended-wet-only") for step,_ in STEPS)
    for gap, color in COLORS.items():
        prefix = "extended-" if has_extension and gap in (100,"wet") else "retained-"
        folder = prefix+("branches" if gap!="wet" else "wet-only")
        label = "Control" if gap==0 else "100 nm, wet ends only" if gap=="wet" else f"{gap} nm"
        for step, linestyle in STEPS:
            rows = trace(folder, step, gap if gap!="wet" else 100)
            axes[1].plot([r["t"] for r in rows], [100.*r["share"] for r in rows],
                         color=color, linestyle=linestyle, linewidth=1.3, label=label if step==.25 else None)
    axes[1].axvspan(31, 36, color="#eef1f4", zorder=-5)
    if has_extension:
        axes[1].axvspan(37, 42, color="#e9edf5", zorder=-5)
    axes[1].axhline(80, color="#47505d", linewidth=1, linestyle=":")
    axes[1].set(xlabel="Model time", ylabel="Water in largest single pocket (%)", ylim=(0, 105),
                title="Live 3D with conservative remap")
    axes[1].legend(frameon=True, framealpha=.95, fontsize=7, ncol=2, loc="lower right")

    for folder, name, color in (("branches", "Archived remap", "#9a633a"),
                                ("retained-branches", "Conservative remap", COLORS[100])):
        for step, linestyle in STEPS:
            rows = trace(folder, step, 100)
            axes[2].plot([r["t"] for r in rows], [WATER_PL*r["water"] for r in rows],
                         color=color, linestyle=linestyle, linewidth=1.3, label=name if step==.25 else None)
    axes[2].set(xlabel="Model time", ylabel="Bulk water (pL)", ylim=(0, 2.55), title="Water ledger at 100 nm")
    axes[2].legend(frameon=False, title="Dashed Δt 0.5  /  Solid Δt 0.25", loc="lower right", fontsize=8)
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", linewidth=.6, alpha=.27)
    fig.savefig(HERE/"parallel_drainage.png", dpi=180)


if __name__=="__main__":
    main()
