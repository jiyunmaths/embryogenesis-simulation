# Mouse blastocyst calibration campaign

An active apical-area potential and state-dependent cohesion let the model retain inner tissue during full-rate cavity growth. The strongest results are at 128 cells. Both developmental histories produce an inner mass containing both marker profiles, and their inner masses differ in size and stability as filling continues. The early census remains below the mouse imaging reference and shows sensitivity to the timestep. The modeled coexpression counts still need a reporter calibration.

## Early geometry

The numbers are strictly interior cells at the first 64-cell frame. The full-rate control is the archived radial run. Coarse candidates with native reaction kinetics all start from the matched dry prefix. Their first 64-cell frames have approximately 199 pL in a single cavity. An exception in 1313 uses a clearance constraint at nucleation and reaches 198.47 pL.

| Mechanical rule | 1313 at 64 cells | 1314 at 64 cells |
|---|---:|---:|
| Archived full-filling reference | 4 | 7 |
| Tangential cleavage | 6 | 7 |
| Active apical area, strength 3 | 10 | 12 |
| Active apical area, strength 8 | 14 | 13 |
| Active apical area, strength 16 | 16 | 10 |
| Strength 8 plus tangential cleavage | 17 | 15 |
| Strength 16 plus tangential cleavage | 11 | 16 |
| Wider target area with strength 8 plus tangential cleavage | 17 | 15 |
| Junction memory with strength 8 plus tangential cleavage | 17 | 15 |
| Localized growth advection with strength 8 plus tangential cleavage | 12 | 15 |
| Soft cortical attachment with strength 8 plus tangential cleavage | 14 | 10 |
| Slower TE programme as driver of strength 8 | 6 | 14 |
| Initial clearance check with strength 8 plus tangential cleavage | 6 | — |
| Shift capacity from early to late in the same division round | 10 | 13 |
| Strength 8 plus tangential cleavage, timestep 0.0625 | 12 | 12 |

In 1313, the best coarse counts have fully connected inner groups. The finer run has 12 inside, of which 11 are connected. Its first 64-cell frame is at 196.79 pL, compared with 198.53 pL for the coarse run. Both finer candidates improve on their finer controls of 4 and 7, at matched dry prefixes, scheduled divisions and cavity volumes. The size of the gain changes with the timestep. The hydraulic opening check flags one pre-move wet lens at time 9.375 in the 1313 coarse and fine candidates. The accepted explicit cavity remains enclosed. Restricting nucleation to contacts with clearance for the within-step water budget clears that flag, and the 64-cell count falls from 17 to 6. This separates success in sampled containment from retention of inner tissue.

Against the approximate live-imaging target of 22 inside cells, the two-history mean absolute count error is 16.5 for the full-filling baseline, 6.0 with the coarse combined candidate, and 10.0 with the finer candidate. These are development-set deviations from a cohort mean. The improvement survives refinement, and a sizable early census gap remains. Increasing the strength or changing the preferred area does not move the count monotonically across both histories.

The unretuned coarse strength-8 plus tangential-cleavage arm in 1311 and 1312 keeps 10 and 5 inside cells at 64 cells. The two matched archived controls keep 8 and 6. Each replay agrees in dry ancestry and inside flags, the division schedule and the stage-64 cavity volume. Both candidate runs have a sampled containment warning. The 1313–1314 improvement did not extend in size or sign consistently across these additional histories.

Unequal daughter volume targets on the native outer cleavage axes yield 17 and 14 inside cells in 1313 and 1314. This changes no eligible outer division in 1313 and one in 1314. The matched outer-radial follow-up applies the same radial guidance rule in both arms. It gives the inward daughter 40% of maternal volume and the outward daughter 60% when the radial eligibility criterion is met.

| History | Cavity at the first 64-cell frame (pL) | Inside, near-equal / 40:60 | Largest group, near-equal / 40:60 | Divisions with 40:60 split |
|---|---:|---:|---:|---:|
| 1313 | 198.53 | 5 / 11 | 4 / 8 | 27 |
| 1314 | 198.85 | 7 / 15 | 3 / 15 | 25 |

All four arms reach time 17. They share the dry prefix and division schedule within each history. Radial guidance affects 26 and 27 divisions in the 1313 pair and 25 in both 1314 runs. The 40:60 split improves coverage at time 16.625 and its advantage attenuates by time 17. The inside counts at time 17 are 4 / 7 in 1313 and 6 / 12 in 1314. Both 1314 arms pass sampled containment. Both 1313 arms retain a pre-move hydraulic flag at time 9.375. Neither history improves on its apical-spreading and tangential-cleavage count without outer radial guidance.

Backloading capacity leaves measured volumes almost matched at first 64 cells: 198.75 and 198.97 pL versus 198.53 and 198.85 pL in the combined controls. The inside counts fall from 17 and 15 to 10 and 13. The integral of the capacity cap is 199.258 pL for both waveforms up to time 16.625. Redistributing water within the division round does not improve coverage at that matched-volume frame.

## Following the combined mechanics to 128 cells

The strength-8 plus tangential-cleavage run in 1314 reproduces its short-run geometry and marker calls through time 17. It passes both the solver and sampled enclosure checks through time 27. The matched baseline gives zero strictly inside cells at the three late readings below.

| Full-rate frame | Cavity (pL) | Strictly inside | Largest connected inner group | Model ICM class |
|---|---:|---:|---:|---:|
| First 128 cells | 420.63 | 13 | 12 | 34 |
| Same frame as the baseline near 450 pL | 448.35 | 11 | 6 | 34 |
| Time 27 | 486.47 | 15 | 12 | 34 |

The interior remains on the side opposed to the cavity center. The molecular ICM count of 34 is near the measured counts of 36 and 42 in the 127- and 132-cell Saiz controls. The anatomical count is smaller. At time 27, strictly inside cells include six NANOG-high and nine GATA6-high. The model ICM class includes 20 NANOG-high and 14 GATA6-high cells, including some cells at the exterior surface. Reporting both counts prevents a match based only on the molecular class. The late volumes are on the scale of Ryan's observed examples. The experimental molecular counts and volumes are from different embryos.

Adding continuous ICM cohesion improves late geometry in the same history. At the first 128-cell frame it has 23 inside, all connected. At 448.35 pL it has 22 inside, all connected, versus 11 inside and a largest group of six with strength 8 plus tangential cleavage alone. Across the 128-cell interval it has 20–26 inside cells, and the largest component has 19–26. At time 27 it has 23 connected inside cells beside an enclosed 484.35 pL cavity. The 23 cells include 13 NANOG-high and ten GATA6-high. The ICM class has 32 cells, including 18 NANOG-high and 14 GATA6-high. The additional cohesion passes the native conservation and sampled containment checks. At 64 cells it has 14 inside, so the late improvement leaves the earlier census gap in place.

## Reaction-rate comparison

Both marker reaction times were multiplied by four from the zygote in the same combined mechanics. At 64 cells the intermediate coexpression proxy increased in both histories. The proxy requires both modeled expression levels to exceed 75% of their respective homogeneous-reference levels.

| History | Native proxy among model-ICM cells | Slower proxy among model-ICM cells | Strictly inside, native / slower |
|---|---:|---:|---:|
| 1313 | 1/23 | 20/24 | 17 / 10 |
| 1314 | 0/17 | 18/24 | 15 / 13 |

The direction matches the need for a longer coexpression window. At the strictest proxy threshold of one times the homogeneous reference, the slower arms have zero coexpressing cells at this stage. The threshold dependence and the distinction between modeled and measured markers preclude treating the 75% proxy as an experimentally calibrated double-positive fraction. Slower reactions also weaken early anatomical retention in both histories.

The first long slowed 1314 run stopped at time 19.5 after the solver failed to refit the prescribed cell and cavity volumes following a division. A power-preserving initial guess recovered the original requested 88-cell geometry with a relative volume error of 4.0 × 10⁻¹⁵. The new replay reproduces the saved prefix and completes through time 27. Both long constant-slow runs have fully unresolved model-ICM marker calls at time 27, across 22 model-ICM cells in 1313 and 45 in 1314. One uniform slowing therefore prolongs early coexpression and also delays late marker specification beyond the simulated window.

## Combined state-dependent clock and cohesion

The state-dependent reaction clock slows marker changes near balanced NANOG and GATA6 levels. It restores faster reactions as the two markers diverge. Both runs below also use apical spreading, tangential cleavage and continuous ICM cohesion.

In 1314, 11 cells are covered at 64 cells and about 199 pL. All 11 remain unresolved under the native class rule. At the first 128-cell frame, 29 inside cells form one connected mass on the side opposite a single 418.45 pL cavity. At 450.65 pL, 24 are inside and 23 belong to the largest connected group. At time 27, 28 inside cells form a single component beside the 475.37 pL cavity. Their marker calls are 13 NANOG-high, ten GATA6-high and five unresolved. The separate model ICM class contains 37 cells, with 17 NANOG-high, ten GATA6-high and ten unresolved. Six of those 37 exceed the 75% coexpression proxy, down from 11 of 24 at 64 cells.

History 1313 uses the same parameters and has 13 inside at 64 cells. At the first 128-cell frame, 22 are inside and the largest connected group has 20 cells. The inner population separates as the cavity grows. At time 27, 16 are inside and the largest connected group has eight. The inside cells include three NANOG-high, seven GATA6-high and six unresolved. The separate model ICM class has 25 cells, with six NANOG-high, nine GATA6-high and ten unresolved. Nine of the 25 meet the 75% coexpression proxy, down from 17 of 22 at 64 cells.

| History | First 128 cells, cavity pL and inside/largest | Near 450 pL, cavity pL and inside/largest | Time 27, cavity pL and inside/largest | Endpoint model ICM class |
|---|---:|---:|---:|---:|
| 1313 | 420.01 and 22/20 | 451.20 and 18/10 | 485.85 and 16/8 | 25 |
| 1314 | 418.45 and 29/29 | 450.65 and 24/23 | 475.37 and 28/28 | 37 |

Both runs retain one cavity beside an offset inner mass and pass the water, ligand and accepted-geometry enclosure checks. History 1313 also passes the stricter sampled hydraulic enclosure check. History 1314 flags one pre-move wet lens at time 9.375. Both runs preserve the archived division schedule. The changed kinetics act from the zygote, and the dry-prefix geometry differs from the archived controls. These are comparisons of developmental trajectories. The same parameters produce the late spatial arrangement and both marker profiles in each history. Only 1314 sustains a single dominant inner component throughout the 128-cell window. Its molecular count falls between 36 and 42 in the nearest experimental controls, while 1313 remains below both. Adaptive timing and cohesion were selected during the screen. Their combination still needs a finer-step replay and an experimental prediction excluded from calibration.

The two saved adaptive runs record different hashes for the runner and protocol as the exploratory suite evolved. They share the declared arm and settings. An exact common-revision replication requires rerunning both with the same pinned files. Inside and marker counts were recounted directly from the saved cell records. The largest-component size is the stored geometry measurement.

## Experimental agreement by observable

| Observable | Experimental anchor | Result of this screen |
|---|---|---|
| Anatomical inside census around 64 cells | About 22 inside at 62 cells, averaged across four imaged embryos | Best coarse development-set counts of 17 and 15 under the same combined rule, falling to 12 and 12 on the finer timestep |
| Cavity volume | Individual examples of 149 and 244 pL at E3.5 and 335 and 525 pL at E4.0 | One cavity near 199 pL at the first 64-cell frame and 475–486 pL by time 27 in the adaptive runs |
| Late marker-defined ICM census | 36 at 127 total cells and 42 at 132 total cells in the open calibration set | 37 and 25 in the two adaptive endpoint tissues, with differing anatomical coverage |
| Marker coexpression and resolution | Double-positive cells decline across developmental stage in the open calibration set | Constant slowing increases early modeled coexpression and prevents late resolution in this window. Adaptive slowing yields both single-high profiles. The result depends on the proxy threshold and needs a reporter observation model |

The experimental rows use separate cohorts. Agreement in cavity volume, geometry or molecular counts therefore has a separate interpretation for each observable. None of the screened settings meets all the experimental and numerical criteria in both histories. The final audit checked 46 saved run records against their traces. Forty-five reached the assigned endpoint and passed the solver checks. The remaining record is the stopped 1314 constant-slow arm described above. The detailed cohort definitions and source links are in the [experimental anchors](mouse_blastocyst_targets.md).

See the [campaign protocol](mouse_blastocyst_mechanics_campaign.md), [experimental census and volume anchors](mouse_blastocyst_targets.md), and [runner](../benchmarks/mouse_blastocyst_mechanics.py). Raw per-cell traces and numerical gates are under the `mouse-blastocyst-mechanics-v1` benchmark directory on the project data drive.
