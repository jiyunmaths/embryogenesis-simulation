"""Recompute predictions from the saved volumes and plot the paired embryo-level contrasts."""

import json
from math import pi
from pathlib import Path
from statistics import mean

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
record = json.loads((HERE / "results.json").read_text())
cohort = record["trajectories"]
order = ["201123_e1", "201123_e2", "201123_e4", "Bevilacqua_8b", "200909_e1"]
names = ["November e1", "November e2", "November e4", "Bevilacqua", "September e1*"]
assert set(cohort) == set(order)
assert record["source"]["files"] == 493 * (51 + 9)
assert {r["wavelength_nm"] for r in record["source"]["images"] if "C2.tif" in r["name"]} == {0}
for case in cohort.values():
    rows = case["frames"]
    start = rows[0]
    ratio = [(r["volume"] / (4*pi*r["radius"]**3/3))**(1/3) for r in rows]
    preds = [abs(start["ecc"] - (v - ratio[0])) for v in ratio]
    assert np.allclose(preds, [r["expansion"] for r in rows])
    for key, predicted in (("expansion", preds), ("fixed_center", [start["ecc"]] * len(rows))):
        error = mean(abs(p-r["ecc"]) for p,r in zip(predicted[1:], rows[1:]))
        assert abs(error-case["mae"][key]) < 1e-12
    edges = case["edges"]
    for name in ("max", "min", "q01", "q99"):
        assert abs(edges["peak"][name]-edges["onset"][name]-edges["change"][name]) < 1e-12
    assert (edges["change"]["q01"] <= -.10 and abs(edges["change"]["q99"]) <= .10) == edges["percentile_rule"]

fig, (left, right) = plt.subplots(1, 2, figsize=(8.6, 3.55), sharey=True, layout="constrained")
y = np.arange(len(order))
for ax, pair in ((left, ("observed_change", "expansion_change")), (right, ("q01", "q99"))):
    if ax is left:
        labels = ("Measured center", "Growth benchmark")
        items = [cohort[k] for k in order]
    else:
        labels = ("Inner edge", "Outer edge")
        items = [cohort[k]["edges"]["change"] for k in order]
        ax.axvspan(-.1, .1, alpha=.12, color="gray", lw=0)
    for i, item in enumerate(items):
        ax.plot([item[pair[0]],item[pair[1]]], [i,i], color="#b6c3c5", lw=2, zorder=1)
    for key, label, color, marker in zip(pair, labels, ("#0c6373", "#a75021"), ("o", "D")):
        ax.scatter([v[key] for v in items], y, color=color, marker=marker, label=label, zorder=3)
    ax.axvline(0, lw=1, color="#505050")
    ax.axhline(3.5, lw=.7, ls=":", color="#444444")
    ax.set_xlim(-.9,.14)
    ax.set_xlabel("Onset-to-peak change (embryo radii)")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(loc="upper left", bbox_to_anchor=(0,-.18), frameon=False, fontsize=8, ncol=2)
left.set_yticks(y, names)
left.set_ylim(4.5,-.5)
left.set_title("Cavity centroid", loc="left")
right.set_title("Two sides of the cavity", loc="left")
fig.savefig(HERE/"cavity_expansion.png", dpi=170)
print("Verified all five trajectory comparisons and edge classifications.")
