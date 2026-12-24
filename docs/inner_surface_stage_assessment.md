# Where original inner cells first lose coverage

The combined growth refit first exposes a cell in history 1313, and the enclosure correction first exposes a cell in history 1314. Most original inner families begin their first sustained loss during a cleavage refit. This includes cells whose own division occurs at another time.

## First 64 cells under full filling

Both histories start from the dry 32-cell frame at time 9.125 and reach the first 64-cell frame at time 16.625. A sustained loss requires consecutive incomplete-coverage readings spanning at least one model time unit. The table includes sustained episodes that start by the 64-cell frame and are confirmed by later readings.

| History | Cavity water at 64 cells (pL) | Original descendants inside | Fully covered original families | Original families with sustained loss starting by first 64 | At cleavage refit · newborn / undivided | At growth refit / enclosure correction / relaxation |
|---|---:|---:|---:|---:|---:|---:|
| 1313 | 198.53 | 3/24 | 0/12 | 12/12 | 8 / 1 | 2 / 0 / 1 |
| 1314 | 198.85 | 5/16 | 2/8 | 6/8 | 3 / 1 | 1 / 1 / 0 |

In 1313, the first sustained event is on cell `10100` in the step ending at time 9.5. At 2.386 pL, the first fit after expansion and lens traction creates a 0.013 µm² exterior face. This cell has no face on the fitted cavity at that stage. In the next step, the cleavage refit exposes newborns `001010` and `001011` and undivided cell `01111`, before that step adds water. Their new exterior faces measure 91.1, 38.2 and 107.7 µm².

In 1314, the first sustained event is on undivided cell `11111` in the step ending at time 10.125. At 18.649 pL, it is still covered after the growth refit. Moving the cavity back inside creates a 0.401 µm² exterior face while the cell still shares 672.5 µm² of surface with the cavity. Relaxation reduces the exterior face to 0.077 µm², and the cell remains exposed at the end of the step. A later cleavage refit also exposes undivided cell `00011` at fixed water volume. Its first exterior face measures 15.9 µm².

The first crossings are small. In an exploratory check using an exterior area of at least 1 or 10 µm², the first detectable exposure in 1313 moves to the cleavage step ending at time 9.625. The first detectable event in 1314 is still on `11111`, at time 10.25 for 1 µm² and time 10.5 for 10 µm².

At first 64 cells, the lower tenth percentile of the outer-layer volume-to-exterior-area proxy is 6.00 µm in 1313 and 6.28 µm in 1314. The summed cavity-contact area of exposed original descendants is 6,913 and 3,849 µm². A cell can simultaneously line the cavity and have an exterior face.

## First 128 cells under full filling

No cells are fully inside by time 21.125 in 1313 (100 cells, 323.28 pL) or by time 20.75 in 1314 (96 cells, 313.21 pL). At these frames, 39 and 28 of the original inner descendants, respectively, still line the cavity and have exterior faces. Neither history regains coverage by the first 128-cell frame at time 24.625. Original descendants account for 10,506 µm² of cavity lining in 1313 and 7,455 µm² in 1314 at this frame. Every one of these cavity faces belongs to an exposed cell.

Across the 20 original families, 15 first sustained losses began during cleavage refits. Thirteen involved a newborn daughter and two involved an unchanged cell address. Three began at growth refits, one during cavity repositioning outside the division refit and one during relaxation.

Tracing the exposures still present at time 27 back through parent cells gives 62 of the 80 original descendants whose latest exposure began at or before the first 64-cell frame. Of the 80, 48 carry exposure that began at cleavage refits, 18 at growth refits, 10 at relaxation and four at cavity repositioning. Multiple daughters can share an onset inherited from a mother. These counts locate the loss on the lineage path before most of the final cavity volume is reached.

## Matched half filling

At the first 64-cell frame, half filling preserves 12/24 original inner descendants and five fully covered families in 1313, compared with 3/24 and zero at full rate. In 1314 it preserves 9/16 original inner descendants and three fully covered families, compared with 5/16 and two at full rate. The water volumes at that age are 99.26 and 99.43 pL under half filling. The lower tenth percentiles of the outer-layer thickness proxy are 6.63 and 6.36 µm, respectively.

Pairing identical cell addresses at this frame gives 13 descendants with exposed faces at full rate that remain covered at half rate, nine in 1313 and four in 1314. No additional faces appear in the reverse comparison. Of these 13 branches, the exposure at full rate traces back to a cleavage refit in seven, to growth refits in three, to relaxation in two and to a cavity correction in one. This connects part of the filling-rate effect to the geometry in which subsequent cleavage occurs.

In 1313, the same cell first becomes persistently exposed at time 9.5 under both rates, at 2.386 pL under full filling and 1.194 pL under half filling. Its first face appears during the growth refit at full rate and during relaxation at half rate. The next cleavage refit exposes the same two daughters and undivided neighbor under both rates. In 1314, the first sustained loss under half filling begins at time 10.625 during a cleavage refit at 14.524 pL. The corresponding full-rate loss begins one half time unit earlier during cavity repositioning at 18.649 pL. These comparisons leave several routes to exposure and show that a single cavity-volume threshold cannot describe their onset.

At the first 128-cell frame, half filling preserves 18/48 and 15/32 original descendants at 210.15 and 210.32 pL, respectively. Two original families remain fully covered in each history. Of the 33 matched descendants that are exposed only under full filling, 21 trace their exposure back to cleavage refits. For 18, that exposure begins by the first 64-cell frame. The 128-cell lower tenth percentiles of the thickness proxy at full and half rate are 6.45 and 5.70 µm in 1313, and 5.47 and 5.62 µm in 1314. Thus this thickness summary alone does not account for the coverage difference.

## Endpoint and numerical checks

| History | Pump rate | Water at time 27 (pL) | Original descendants inside | All cells inside | Fully covered original families |
|---|---|---:|---:|---:|---:|
| 1313 | Full | 486.150 | 0/48 | 0/128 | 0/12 |
| 1313 | Half | 243.076 | 21/48 | 23/128 | 2/12 |
| 1314 | Full | 486.473 | 0/32 | 0/128 | 0/8 |
| 1314 | Half | 243.237 | 15/32 | 23/128 | 2/8 |

All four runs reach time 27. Within each history, the dry anchors have identical addresses and inside flags, and their exterior face areas differ by at most 1.7 × 10⁻⁶ µm². All 216 saved end frames per run reproduce the archived addresses, NANOG/GATA6 calls, inside flags and saved crossing flags. Water agrees to within 7.4 × 10⁻¹¹ pL. The native water and ligand ledgers pass in all runs. An independent recount with the original endpoint lineage scorer reproduces every sustained-loss onset and confirmation time.

The fitted cavity stays enclosed at accepted saved frames in all four replays. In 1313, both rates flag a maximum of one wet-lens crossing in the pre-move hydraulic update. Both 1313 runs fail the stricter containment check. Every saved frame has zero crossings. The recorded flag is a clearance check on the hydraulic update and supplies no measurement of leaked water. Both 1314 runs pass strict containment. The stage-level results characterize the archived trajectories, with this qualification for 1313.

## Scope

The growth refit combines affine expansion, lens traction and reconstruction of the volume-constrained cell shapes. The post-cleavage fit can include cavity repositioning. The trace identifies the update in which an exterior face first appears. The finer archived trajectories confirm early coverage loss but provide no within-step fits for a timestep comparison.

See the [protocol](inner_surface_stage_protocol.md), [replay code](../benchmarks/inner_surface_stage_replay.py) and [phase scorer](../benchmarks/inner_surface_stage_score.py). The four raw stage traces and paired `summary.json` are under `output/benchmarks/inner-surface-stage-v1` on the project data drive.
