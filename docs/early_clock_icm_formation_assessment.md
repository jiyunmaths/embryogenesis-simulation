# When NANOG-high and GATA6-high profiles appear in the early-opening ICM

The saved runs show both routes. Some families acquire NANOG-high or GATA6-high calls while continuously classified as inner cell mass (ICM). Other cells arrive in the ICM with a marker call already established. The two histories with complete marker trajectories differ in which route predominates. At the endpoint, each of the 160 original 32-cell families is uniform for its NANOG/GATA6 marker call.

## Records and definitions

The comparison uses the five enclosed standard half-filling runs in `early-clock-division-v1`, histories 1311–1315 at step 0.125. At the first 32-cell frame (t = 9.125), the cavity is empty. This frame fixes the original inside and outside cohorts from geometry. The model's ICM class is a separate polarity-based readout, available per cell at every step. NANOG-high, GATA6-high and unresolved use the archived calls from the existing 0.2/0.8 NANOG thresholds and the corresponding GATA6 gate. The archives omit per-cell NANOG and GATA6 concentrations, so double-positive status is unmeasured. An unresolved call means neither archived high-profile criterion passed.

Across the five histories, exact marker-by-ICM counts can be made at the 32-cell frame and selected later marks. The nominal late-cleavage marks at t = 12.125 and 18.625 have 44 and 80 cells in the standard half-filling runs. The matching coarse `early-clock-lineage-v1` replays add per-address marker calls at all 276 shared steps in 1313 and 1314. Their saved addresses and geometric inside flags agree at every step, as do whole-tissue marker counts and all overlapping per-cell marker samples. The 17 inputs pinned by both studies have matching digests. The finer replays save geometric position and labels, and omit the ICM class. The first-ICM timing results below concern the coarse runs only.

| History | ICM calls at 32 cells (N/G/unresolved) | First 64-cell frame | First 128-cell frame | ICM calls at t = 34.5 (N/G, 128 cells) |
|---|---|---|---|---|
| 1311 | 0/0/3 | 21 ICM, per-cell marker calls absent | 29 ICM, per-cell marker calls absent | 8/16 |
| 1312 | 0/2/2 | 19 ICM, per-cell marker calls absent | 32 ICM, per-cell marker calls absent | 7/21 |
| 1313 | 0/0/1 | 9/8/0 | 17/10/0 | 16/8 |
| 1314 | 0/1/2 | 10/9/0 | 10/15/0 | 8/15 |
| 1315 | 0/0/4 | 16 ICM, per-cell marker calls absent | 22 ICM, per-cell marker calls absent | 13/6 |

The first 64- and 128-cell frames occur at t = 16.625 and 24.625. Whole-tissue counts show zero unresolved cells in every history at both frames. Per-cell marker calls are needed to split the ICM counts into NANOG-high and GATA6-high in the other three histories.

## Formation within the ICM and recruitment into it

Of the 15 cells classified as ICM at the 32-cell frame, 12 have unresolved marker calls. For **10 of those 12 families**, all four eventual descendant branches remain ICM-class from t = 9.125 through their respective first saved resolved call on the common five-history schedule. Seven families acquire NANOG-high calls and three acquire GATA6-high calls. Seven families also stay geometrically inside throughout that interval, six resolving NANOG-high and one GATA6-high. This observation brackets at least one unresolved-to-high transition within the ICM class. The discrete samples leave earlier transient calls unobserved.

| History | Endpoint ICM cells | Endpoint-stable profile began before first ICM-class entry on the ancestral branch | Began after entry |
|---|---:|---:|---:|
| 1313 | 24 | 2 | 22 |
| 1314 | 23 | 19 | 4 |

The endpoint-stable call starts at the first sampled frame of the final uninterrupted run of that call, following each cell's ancestors across divisions. There are zero same-frame ties in these two histories. In 1313 all 22 later calls first appear while the branch remains continuously ICM-class after entry. In 1314 the four later calls are NANOG-high, and all eight endpoint ICM descendants from originally exterior founders already carry their stable call before ICM entry. The two histories produce opposite orderings despite the same protocol. The 24 and 23 endpoints descend from nine and eleven distinct 32-cell founders, respectively.

Across all five histories, 17 of the 118 endpoint ICM-class cells descend from originally outside cells. Fourteen of those 17 are already classified in the first recorded ICM frame on their ancestral branch, with a high call recorded strictly before ICM entry in ten. Three enter unresolved. Where individual calls are absent, an all-resolved or all-unresolved frame determines the entry status of every cell. The sign stays unavailable when only the aggregate is saved. Thus, the final mixed ICM contains both within-ICM resolution and recruitment of previously marked cells.

## Daughter profiles

Across the common recorded marks, **105 of 105 resolved ICM-class mothers** with both direct daughters observed at the next mark have two daughters carrying the mother's marker call. Both daughters are still ICM-class in 71 of those 105 cases. In the two histories with per-step labels, both daughters match the maternal marker call in the first saved frame after division and hold it through their recorded lifetimes for all **46 of 46** resolved ICM-class mothers. This is persistence under native signaling with the model's inherited commitment memory. The assay has no withdrawal or state challenge.

All four endpoint descendants of each original 32-cell founder share a marker call in each history. This supports coexistence and persistence of the two modeled profiles across ICM families. It leaves diversification within a 32-cell family, and conversion from a measured double-positive state, unresolved in these runs.

## Verification

All five source runs pass their solver, water and enclosure checks. Independent recounts from the saved addresses confirm the stage-32 cohort, recruitment timing, daughter retention and the two-history chronology. No simulations were rerun. `python -m benchmarks.early_clock_icm_formation` reproduces the event records in `early-clock-division-v1/icm-formation-recount.json` on the study data drive.
