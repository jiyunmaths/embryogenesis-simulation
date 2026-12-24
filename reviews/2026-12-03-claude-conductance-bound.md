# What do the embryo movies say about a pocket's outlet conductance?

Claude session, 3 December 2026, about 17:15 EST, at the user's request. Item 1 of the test priorities I gave after [today's review](2026-12-03-claude-updates-review.md).

**What this is.** A desk calculation on measurements other studies had already saved. I opened no images and ran no model. It is an estimate with stated assumptions, not a registered test, and it has no forecasts.

- **Script:** `reviews/2026-12-03-claude-conductance-bound.py`. **Numbers:** `reviews/2026-12-03-claude-conductance-bound.json`.
- **Inputs:** the e2 pocket volumes in `archive/study-reviews/2026-12-02-pocket-growth-hydraulics/hydraulics.json` and the e4 volumes in `archive/study-reviews/2026-12-03-independent-pocket-forecast/scores.json`.

## Result in brief

- **The embryo's conductance is small.** Pocket A in embryo e2 lets out between 0.12 and 1.0 pL per minute. For driving pressures of 10 to 1,000 Pa that is an outlet conductance of 0.12 to 100 µm³/(min·Pa).
- **In geometric terms this is an ordinary cell–cell gap.** A path as wide as it is long would need a gap of 29–270 nm. For pressures of 100 Pa and above the range is 29–127 nm, which overlaps the 20–100 nm intermembrane spacing quoted from ultrastructure.
- **It lies between the two model values, far from both.** Under the unit convention of the e2 studies, the bracket is 4 × 10⁻⁵ to 3 × 10⁻² of the network's assumed port conductance. The resolved slit value is 2 × 10⁻⁶ of it. The published single cavity needs at least 0.18 of it.
- **The bracket is two to three orders of magnitude wide,** and almost all of that width is the unknown pressure.

## The measurement

In e2, between 5 and 30 minutes after 08:35, pocket A lost water at 125, 157 and 182 µm³/min at the three segmentation thresholds. A had a radius of about 13.4 µm at the start of that interval.

A's net loss is its outflow minus whatever is pumped into it. So:

- **Outflow is at least the net loss:** 125 µm³/min, taking the lowest threshold.
- **Outflow is at most the net loss plus the largest plausible pumping into A.** I cap pumping per unit wall area at the largest net gain per area seen in pocket B at any interval and threshold, 0.35 µm/min. That gives at most 1,024 µm³/min.

The outflow bracket is therefore **125 to 1,024 µm³/min**.

## From flux to conductance

Conductance is outflow divided by the pressure driving it. The pressure is not measured, so I tabulate it.

| Driving pressure (Pa) | Conductance, µm³/(min·Pa) | Equivalent gap, width = length (nm) | Fraction of assumed port conductance |
|---:|---:|---:|---:|
| 10 | 12 – 102 | 136 – 274 | 4.1 × 10⁻³ – 3.4 × 10⁻² |
| 30 | 4.2 – 34 | 94 – 190 | 1.4 × 10⁻³ – 1.1 × 10⁻² |
| 100 | 1.2 – 10 | 63 – 127 | 4.1 × 10⁻⁴ – 3.4 × 10⁻³ |
| 300 | 0.42 – 3.4 | 44 – 88 | 1.4 × 10⁻⁴ – 1.1 × 10⁻³ |
| 1,000 | 0.12 – 1.0 | 29 – 59 | 4.1 × 10⁻⁵ – 3.4 × 10⁻⁴ |

- **The equivalent gap** uses the parallel-plate law with water viscosity. A path longer than it is wide needs a larger gap, by the cube root of length over width. The gap is a way of expressing the conductance, not a claim about geometry.
- **On the pressure range.** Published direct measurements put blastocoel pressure at roughly 700 Pa in mid-stage blastocysts, rising above 1,500 Pa later (Chan et al., preprint values; I did not confirm the final published numbers). Those are later stages than e2. The driving pressure is a difference between the pocket and wherever its water goes, so it is smaller than the pocket's own pressure. I therefore treat 1,000 Pa as a generous ceiling and 10 Pa as a low floor. Neither limit is a measurement.

## Comparison with the model values

The fractions in the last column use the convention the e2 studies adopted: 10 µm per length unit, 50 Pa per pressure unit and 6.67 minutes per time unit. One model conductance unit is then 3.0 µm³/(min·Pa).

| Quantity | µm³/(min·Pa) | Fraction of assumed port | Equivalent gap (nm) |
|---|---:|---:|---:|
| Resolved wide slit | 0.0065 | 2.15 × 10⁻⁶ | 11 |
| **Embryo bracket (10–1,000 Pa)** | **0.12 – 102** | **4 × 10⁻⁵ – 3 × 10⁻²** | **29 – 274** |
| Path fitted to e2 by the other session | 5.3 | 1.7 × 10⁻³ | 102 |
| Lowest conductance giving one cavity within ten horizons | 530 | 0.175 | 473 |
| Assumed port conductance | 3,016 | 1 | 845 |

- **Against the assumed value.** The top of the bracket is 30 times below it, and 5 times below the lowest value at which the network forms one cavity. Reaching the assumed value would need a driving pressure of 0.04–0.34 Pa.
- **A statement that does not depend on the pressure unit.** At the assumed conductance, A's measured outflow corresponds to 0.06–0.5% of A's own model pressure. A would have to stay that close to its sink's pressure for an hour while its radius falls by a third. At a pressure difference of 100 Pa the assumed conductance would empty A in 2 seconds.
- **Against the resolved slit.** The bottom of the bracket is 19 times above it. The slit calculation used a duct whose height was chosen, so this is weak evidence about real gaps. It says only that the resolved fixture is narrower than whatever drains A.
- **The fitted e2 path falls inside the bracket.** That is a consistency check on the arithmetic, not independent support, because the fit used the same volumes.

## A second, weaker check from e4

In e4 two pockets of radius 10.0 and 7.1 µm were both visible for four minutes, and the smaller one grew at 112 µm³/min.

- If the two had equal tension, the smaller would be at 40% higher pressure and would drain into the larger.
- With the same cap on pumping, the flux between them is at most 110 µm³/min.
- That bounds a direct path between them at 0.28–28 µm³/(min·Pa) for pocket pressures of 1,000 down to 10 Pa.

This agrees with the e2 bracket. It rests on equal tension, which is not known, and on a four-minute window in which the changes are close to the measurement scatter.

## What follows

- **The cavity line should stop treating the assumed conductance as a candidate for the real value.** With these units it is excluded by a factor of 30 to 24,000, unless pockets differ in pressure by less than half a pascal.
- **The embryo does not need a large conductance to do what e2 did.** A gap within the usual intermembrane range carries the observed flux at 100 Pa or more. The open question moves from "what opens the contact a hundred-thousand-fold" to "why does one pocket win when exchange is this slow".
- **Slow exchange points at inflow, not transfer.** In e2 pocket B gained three times what A lost. Selection by unequal pumping, as in my pump-stall arm, fits a low conductance better than coarsening by exchange does.
- **One pressure measurement would collapse the bracket.** Nearly all of its width is the driving pressure. Any published or new estimate of the pressure difference between a small pocket and its surroundings at the 32- to 64-cell stage would narrow it to a factor of about eight.

## Limits

- **One event in one embryo** for the main bracket. Volumes change by up to a factor of two with the segmentation threshold; the bracket uses the extremes.
- **Pocket A is large** (10 pL, several cells across), so its outlet is the sum of many paths. The conductance per contact is smaller than the bracket.
- **The pumping cap is an assumption.** If A is pumped harder per area than B ever gained, the upper end rises in proportion.
- **The comparison with the 64-cell network is conditional on the unit convention.** The network's pocket volumes are not in geometric units, as I noted in earlier assessments, so the fractions apply cleanly to the two-pocket e2 model and only approximately to the full network. Stage 6 uses different conductance and pump values and is not mapped here.
- **Pressures are assumed ranges,** anchored loosely on later-stage measurements that I checked only at the level of a search result.
- **No sink is identified.** The calculation bounds how easily water leaves A, not where it goes.

Sources: [Chan et al. 2019, Nature](https://www.nature.com/articles/s41586-019-1309-x) · [Chan et al. preprint](https://www.biorxiv.org/content/10.1101/389619v1.full-text) · [Dumortier et al. 2019, accepted manuscript](https://hal.sorbonne-universite.fr/hal-02315507/document)
