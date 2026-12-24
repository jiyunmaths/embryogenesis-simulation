# Wider pocket footprints and tighter confinement still left the pockets separate

The nine combinations of lens angle (35°, 40°, 45°) and free swelling (0.50%, 0.65%, 0.80% of dry embryo volume) produced **zero open slits and zero slit-mediated flow** in both histories. The result held on two frozen contact geometries and a one-way developmental geometry replay per history. All 54 branches repeated at half the hydraulic timestep gave the same decision. Candidate selection ended at the screen because every setting fell short of the enclosed aperture and transfer criterion.

## What changed

At 0.50% free swelling all six branches per angle stayed contained at both hydraulic clocks. Some branches with 0.65% or 0.80% free swelling lost containment in history 1315. Tightening confinement reduced the number and total volume of pockets. It increased the largest pocket's **share** because the remaining pockets shrank more than the leader did.

| Prescribed geometry replay, 45° angle | Added water at t=36 (% dry volume) | Wet pockets | Largest share of added water | Largest pocket (% dry volume) |
| --- | ---: | ---: | ---: | ---: |
| 1314, 0.80% free swelling | 0.850 | 14 | 29.0% | 0.247 |
| 1314, 0.50% free swelling | 0.548 | 10 | 41.0% | 0.225 |
| 1315, 0.80% free swelling | 0.864 | 5 | 58.2% | 0.503 |
| 1315, 0.50% free swelling | 0.571 | 4 | 76.4% | 0.436 |

The table uses the finer hydraulic clock. The 76.4% outcome was one isolated pocket. Its volume fell from 0.503% to 0.436% of dry embryo volume when confinement increased. The higher share therefore measures how much other pockets lost. The maximum slit width, slit area, and measured added finite-slit flux were all zero.

## The closest pockets

The nearest approach was in history 1314 at t=18 with 35° caps. The signed contact margin still fell short by 0.00129 embryo radii. Using the tangent continuation of the cap surfaces from the earlier local neck calculation, a **uniform full-gap increase of 0.00203 embryo radii** would meet both the aperture width and area thresholds at that snapshot. It would leave an estimated 0.267 embryo radii of clearance for the pair. The closest pair in history 1315 at t=18 required 0.0143 radii of that same imposed gap increase. These frozen-geometry estimates give the opening that a local wall model would need to realize. The duration and fluid supply under mechanical motion remain open. [Closest-pair geometry](closest_approaches.json)

## Scope and reproducibility

Replays from the original zygotes reproduced the archived marker trajectories, volumes, shape readouts, and division schedules. Each parameter trial then used the same initial water and osmolyte for its checkpoint, or zero added water at the start of its prescribed geometry replay. The screen varied the geometry of the equal-volume lenses and the free-swelling threshold. It retained the curvature-pressure law, pump, slit mobility, and recorded marker fields. Cell populations, active geometry feedback, and inheritance would be reassessed in full developmental validation for a passing setting.

The whole-loop baseline previously produced an exterior crossing in history 1315. The one-way replay at the baseline angle and free swelling retained enclosure, illustrating why containment on prescribed geometry is a screen for candidates. Water and osmolyte balance residuals were below 1.1×10⁻¹⁴ across both clocks. An independently calculated nonzero slit on the archived 1311 test pair reproduced the screen's recorded additional transfer, verifying that the all-zero flux result was geometric.

[Protocol](protocol.md) · [Two-clock results and candidate selection](summary.json) · [Refinement](refinement.md)
