# Where cells gain and lose coverage after 32→64 guidance

Guidance recruits descendants of originally exterior cells into the interior while fewer descendants of the original inner group stay covered. Losses specific to guidance were already established during the two division waves. They began both on a family's own cleavage step and while an existing cell reached the surface between division batches.

## Paired reconstruction

The analysis uses the five completed `half128` and `r5_half128` pairs in `early-clock-division-v1`, all at timestep 0.125. The only intervention is radial guidance in the 32→64 round. An original lineage is the descendants of a single cell in the common, liquid-free 32-cell frame at t = 9.125. A cell counts as inside if its saved exterior wall measure is at most `1e-7` in model units. The 270 pL comparisons use the first frame at or above that volume. All ten runs have 128 cells there, at t = 29 and 270.799–270.960 pL. Each pair matches in age and cavity volume within `1e-6` pL. All ten runs pass the solver, water and enclosure checks.

Adjacent frames identify a cell that retains its address and a mother replaced by her two daughters. A coverage-loss episode begins on the first saved frame when at least one descendant has exterior surface, following a frame with complete coverage. A sustained episode spans at least one model time unit of consecutive incomplete frames through the match. A division-step transition uses the first saved frame after the split. It includes the re-partitioning, mechanical and fluid updates in that step. For cells from originally exterior founders, the first entry is tracked along the exact ancestral path of each endpoint cell.

## When the original inner families lose coverage

| First loss sustained for at least one unit by 270 pL | Standard | Guided |
|---|---:|---:|
| On the lineage's own division step | 34/50 | 24/50 |
| Existing cell on a different lineage's division step | 1/50 | 1/50 |
| Existing cell on a step with no divisions | 10/50 | 23/50 |
| No sustained episode confirmed by the match | 5/50 | 2/50 |

Ten original lineages shifted from an own-division onset with standard division to an existing-cell onset under guidance. Three more gained an existing-cell onset and no lineage shifted from existing-cell to own-division onset. The direction persists if the duration threshold is changed to 0.5 or 2 model time units. At the first 64-cell frame near 99 pL, complete coverage is already down from 21 to 6 original lineages across the five histories.

Nine original lineages are fully covered at 270 pL with standard division and incompletely covered with guidance. No lineage gains complete coverage under guidance. The last loss in six of those nine starts on their own division step, four during 32→64 and two during 64→128. The remaining three start on steps without any split. Those three involve an undivided mother, a daughter one step after its birth, and a daughter 3.875 units after its birth. All nine losses that persist to the match have begun before the 128-cell wave is complete. Thus, the first sustained loss across the full cohort and the last loss in those nine lineages give distinct but compatible views of the sequence.

## Where the inner cells come from

The table gives cell counts at the volume match in standard and guided runs. The origins are assigned from the same 32-cell state.

| History | Inside descendants of originally inner cells, standard → guided | Inside descendants of originally exterior cells, standard → guided |
|---|---:|---:|
| 1311 | 15 → 13 | 5 → 6 |
| 1312 | 26 → 15 | 0 → 4 |
| 1313 | 21 → 15 | 2 → 7 |
| 1314 | 15 → 13 | 8 → 12 |
| 1315 | 15 → 14 | 1 → 6 |
| Total | 92 → 70 | 16 → 35 |

At the first 64-cell frame, guidance reduces the contribution of the original inner group from 57 to 47 cells and raises the contribution of the original exterior group from 9 to 32. At their own 32→64 division, 2 of 106 originally exterior mothers that are still exterior produce one inside daughter with standard division. With guidance, 62 of 110 do. Among original inner mothers still inside just before their split, 23 of 39 with standard division and 23 of 35 with guidance have at least one exterior daughter at the first post-split frame. These are within-arm counts conditional on the mother's position at that event.

Of the 35 guided inside cells with an originally exterior ancestor at 270 pL, 32 first acquired an inside ancestor during its own 32→64 split. They trace to 22 distinct first-round daughters across the five histories. The other three first entered at an existing address. With standard division, only 3 of the 16 trace their first entry to their own 32→64 split. Entry and exit can repeat. For 19 of the 35 guided cells, the final uninterrupted spell of interior ancestry at the match begins on an existing cell, even though earlier entry was usually at a split.

The guided split changes which families occupy the interior early. Its increased recruitment from exterior mothers coexists with loss of original inner coverage, and the difference is already visible at cavity volumes much lower than 270 pL. Timing of the saved transitions establishes when the loss occurs. The separate contributions of packing changes and cavity forces within those intervals remain unresolved.

## Reproduction

Run `python -m benchmarks.early_clock_guidance_lineage_timing` from the workspace to reconstruct the paired event records. The study files remain unchanged. The separate `guidance-lineage-timing.json` contains per-lineage episodes, the first 32→64 daughter positions, and the ancestry of each recruited inside cell. Independent read-only recounts reproduced the onset tallies and the recruitment routes.
