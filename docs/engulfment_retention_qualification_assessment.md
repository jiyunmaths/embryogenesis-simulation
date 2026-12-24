# Full-filling ICM retention qualification

All seven supplementary stage replays fall below the registered retention target. The cavities fill and remain enclosed, but at most five cells are strictly inside at first 128. The broader 25-run engulfment screen is separate and remains in progress.

## Replays through the 128-cell stage

All reported comparisons use the full-rate early pump and a timestep of 0.125. The cavity turns on at 32 cells and is tracked to t = 27. The qualification criterion is at least 16 strictly inside cells at the first 128-cell frame and at least 12 throughout the final model time unit. Matched 450 pL sections are at t = 25.75 in the runs completed so far. Archived standard full-filling controls have zero strictly inside cells at this volume in both tested histories.

| Arm | History | Inside at dry 32 cells | Inside at first 128 cells | Inside near 450 pL | Descendants inside near 450 pL from founders inside in both arms | Inside at t = 27 |
|---|---:|---:|---:|---:|---:|---:|
| Moderate tension alone | 1313 | 7 | 0 | 0 | 0 | 0 |
| Polarity cap alone | 1313 | 12 | 0 | 0 | 0 | 0 |
| Strong tension and cap from the start | 1313 | 7 | 5 | 3 | 1 | 2 |
| Strong tension and cap from the start | 1314 | 8 | 0 | 0 | 0 | 0 |
| Moderate tension and cap from the start | 1313 | 7 | 0 | 0 | 0 | 0 |
| Strong tension and cap from pump onset | 1313 | 12 | 3 | 3 | 3 | 3 |
| Strong tension and cap from pump onset | 1314 | 8 | 1 | 1 | 1 | 1 |

The seven rows pass the water, ligand and enclosure checks. All first record liquid at 32 cells and reach about 486 pL at t = 27, within 0.08% of their matched controls. At the step crossing 450 pL, pre-step cavity pressure is around 1.36 kPa in both the interventions and their controls. The timing controls reproduce their archived dry prefixes in lineage addresses, inner flags, ICM classes, marker calls and water. The saved polarity and continuous TE/ICM variables at the dry 32-cell frame match within 1.73 × 10⁻⁹. In 1313, the same three descendants of two original inner founders stay inside from first 128 through the volume match and endpoint. In 1314 the same original descendant stays inside at those landmarks. Neither timing control retains a fully covered original family at the match. In the early-start strong arm in 1313, the only inside original descendant at the match is lost by the endpoint, when the two inside cells come from originally exterior founders.

The early-start strong replay in 1313 ends with 59 ICM-class cells and two strictly inside cells. The corresponding replay in 1314 ends with 54 ICM-class cells and zero strictly inside cells. The cap-only replay in 1313 ends with 40 ICM-class cells and zero strictly inside cells. This distinguishes conservation of a marker designation from physical coverage by the outer layer.

## Scope and records

All five registered candidate rules now have a coarse result in history 1313, combining the stage supplement with the stronger-tension-only run from the full panel. Each fails the coarse retention gate. No candidate is eligible for refinement from these data. At 19:20 EST the full registered screen has four of 25 runs complete. Those four stronger-tension-only runs are enclosed and have 0–5 inside cells at first 128, 0–4 near 450 pL and 0–3 at t = 34.5 near 694 pL. This endpoint tests durability after the cavity becomes substantially larger than at first 128 cells.

The immutable raw records for this supplement are in `engulfment-retention-qualification-v1` and `engulfment-retention-delayed-v1` under the benchmark output root. The first directory contains `stage-recount.json` with the paired data, pressure sampling times, input hashes and gate results. The paired scorer is `python -m benchmarks.engulfment_retention_score`, with `--study-dir` set to the replay's timestep directory and `--arm` and `--seed` selecting the completed records. Eleven existing engulfment and early-division tests passed. See the [stage qualification protocol](engulfment_retention_qualification_protocol.md) and [onset-control protocol](engulfment_retention_delayed_protocol.md).
