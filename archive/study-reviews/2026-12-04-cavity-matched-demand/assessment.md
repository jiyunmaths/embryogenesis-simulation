# The cavity retains a small local delivery benefit at matched uptake capacity

On the same hour-4 September e1 geometry, simulated mean oxygen and glucose concentrations in the tissue next to the cavity improved when the displaced uptake was restored elsewhere. The gains were smaller with uptake moved nearby than with uptake spread through the tissue. At moderate demand this was a sub-percentage-point change. Low glucose transfer across the cavity interface could worsen supply in the lower tail of the concentration distribution even while the mean improved.

![Matched demand and glucose interface-transfer sensitivity](matched_demand.png)

Bars and lines give the difference from the consuming solid fill in the same near-cavity target. Values are percentage points of bath concentration.

## Primary comparison

| Resource scenario | Uptake removed | Uptake moved nearby | Uptake spread through tissue |
|---|---:|---:|---:|
| Oxygen, transparent interface | +0.368 | +0.211 | +0.314 |
| Glucose, low interface transfer | +0.282 | +0.120 | +0.226 |
| Glucose, transparent interface | +0.408 | +0.253 | +0.355 |

The target is common tissue at least 8 µm below the outer envelope and up to 6 µm from the cavity. It has the same uptake coefficient in every arm. For the moderate scenarios above the solid fill averaged 97.15% of bath concentration there. At the representative fluid diffusivity, nearby relocation gave about **0.22% higher mean oxygen uptake** and **0.12–0.26% higher glucose uptake** in the target. Broad relocation gave **0.32% higher oxygen uptake** and **0.23–0.37% higher glucose uptake** there.

The two matched-demand assignments preserved the integral of the uptake coefficient to within a relative tolerance of $10^{-12}$. This is whole-embryo uptake capacity at unit concentration. Realized uptake depends on the solved concentrations. Across the primary two relocation assignments, realized whole-tissue uptake stayed within about **0.63%** of the solid-fill control. The primary nearby annulus was 6–12 µm from the cavity. Restoring uptake there increased the recipient tissue's uptake coefficient by 23.8%. Spreading it across common tissue outside the target raised the recipient coefficient by 3.2%.

## What produced the gain?

When relocated uptake was kept in place and diffusion through the cavity was made tissue-like, the gain was already **+0.188 points** for nearby relocation and **+0.292 points** for distributed relocation. Replacing tissue-like diffusion with the representative oxygen diffusivity added about **+0.022 points** in either case. For glucose with low interface transfer, the change in transport instead reduced the gain by **0.066–0.068 points**. A transparent glucose interface added about **0.063–0.065 points**. In this geometry most of the change came from moving consuming tissue away from the target's immediate surroundings, even when whole-tissue demand capacity was held fixed.

At low interface transfer and moderate demand, the 10th-percentile glucose concentration changed by **−0.125 points** with nearby relocation and **−0.003 points** with broad relocation. This quantile describes the low-supply end of the same spatial target across arms. It does not identify individual cells. The mean concentration more than 10 µm from the cavity changed by **−0.040** and **−0.055 points** in those two cases, respectively. Gains near the cavity do not imply a whole-interior benefit.

## Sensitivity and verification

* Mean near-cavity concentration rose in all **124 matched-capacity cases**, including the alternative placement masks, demand levels, grids and thresholds. None of the moderate-demand gains reached the 1-point descriptive screen. The most restrictive deeper nearby placement left mean gains of **+0.155 points** for oxygen and **+0.060 points** for low-transfer glucose. Under weak demand gains were only hundredths of a point. Under strong demand, the two main assignments gave **+1.44 to +2.18 points** for representative oxygen and **+0.87 to +2.45 points** for representative glucose.
* Across 2.0–1.0 µm grids at the primary thresholds, the representative moderate oxygen contrast was **+0.211 to +0.213 points** for nearby relocation and **+0.313 to +0.315 points** for broad relocation. Changes from alternative segmentation thresholds were larger than changes under numerical refinement. A common finite resistance to supply across the embryo exterior retained the positive mean effect in the representative cases.
* We reproduced all **50** shared scores from the earlier uptake-removal study. The 6 additional settings use the lowest glucose transfer on the spatial or external-supply sensitivities. An independent dense three-compartment solution agreed with the conservative finite-volume matrix, and the zero-uptake control stayed uniform. The largest scaled steady budget error was below $6.3\times10^{-8}$. Selected tighter solves agreed within $6\times10^{-9}$ of bath concentration.

The result is a conditional transport effect on a fixed e1 shape. The tissue images supplied the cavity and envelope. The assignments describe possible locations of displaced uptake, with cellular movements, actual metabolism and lumen permeability unmeasured. Only previously exposed September e1 stacks were read. The next embryo remained unopened.

[Registered protocol](protocol.md) · [All readouts](scores.csv) · [Uptake placements and source fingerprints](results.json) · [Verification](verification.json) · [Original delivery study](../2026-12-04-cavity-resource-delivery/assessment.md)

To reproduce in the project scientific Python environment with one OpenBLAS thread, run `python run.py`, `python verify.py` and `python figure.py` in this directory.
