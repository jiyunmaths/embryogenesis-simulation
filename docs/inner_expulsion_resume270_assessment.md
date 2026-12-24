# Lineage exposure after restarting cavity filling

In histories 1311 and 1313 at timesteps 0.125 and 0.0625, the four 64-cell runs repeated the qualified late volume hold from t = 28.125 to t = 34.5. Native pumping then resumed through t = 40.875. The uninterrupted controls filled from the matched starting volume for the same 6.375 model time units, from t = 28.125 to t = 34.5.

The cohort includes original inner cells still interior when the hold began. The outcome is first exterior exposure persisting for at least one model time unit. Exits beginning during the hold are recorded separately from new exits after restart. For paired exits of the same address, the protocol defines similar onset volumes as an absolute difference of at most 10 pL. Onsets near the endpoint whose duration cannot be verified are reported separately.

## Initial comparisons

| History | Timestep | Tracked lineages | Sustained exits, uninterrupted | Sustained exits beginning after restart | Same lineages in both exit lists | Paired exits within 10 pL |
|---|---:|---:|---:|---:|---:|---:|
| 1311 | 0.125 | 9 | 5 | 5 | 5 | 4 |
| 1311 | 0.0625 | 10 | 6 | 5 | 5 | 2 |
| 1313 | 0.125 | 11 | 5 | 6 | 5 | 5 |
| 1313 | 0.0625, sensitivity | 7 | 4 | 4 | 4 | 3 |

Among the three qualified comparisons, 11 of 15 paired exits began within 10 pL of the original onset volume. In coarse 1311, `101100` moved from 351.04 pL to 406.48 pL after the pause. Three other exits in fine 1311 shifted up by 12.13–24.26 pL. The fine 1311 lineage `001011` had its first sustained exposure during the hold. In coarse 1313, `000011` had confirmed sustained exposure in the resumed run and was exposed too late in the uninterrupted run to verify a duration of one unit.

At the matched endpoint near 448 pL, every tracked lineage had the same inside or outside status under both schedules in the initial comparisons. The 1313 fine sensitivity run has the same endpoint agreement. These endpoint results concern position at the saved horizon and allow onset volumes and exit order to vary.

## Hold reproduction and numerical checks

All four initial runs reached t = 40.875 with 64 cells and passed the solver, budget, enclosure, and resumed-rate checks. The realized net filling rate over the first unit after restart matched the archived native rate, about 27.72 pL per model time unit. Final volumes agreed within 3 × 10⁻⁷ pL. The held reference files contain saved observations. The resume runs regenerated the dynamic state by repeating the trajectory from the start.

The first fine 1313 run failed the registered all-address check through the hold. Address `010010`, outside the tracked cohort, became interior 1.75 units earlier than in the qualified hold. All seven tracked lineages matched through the hold, and all 64 exposure flags agreed at the exact restart sample. At that sample, cavity volume differed by about 1.25 × 10⁻¹⁰ pL, pressure by 0.0051 Pa, and nearest cavity-to-cortex distance by 0.0010 µm.

The independent repeat at the same 1313 fine-step settings also completed cleanly. The same untracked address differed in seven saved observations at the end of the hold, including the restart sample. All seven tracked lineages agreed throughout the hold. The repeat confirmed the same four sustained exits after restarting and the same final inside and outside addresses as uninterrupted filling. Three of the four paired onsets were again within 10 pL. The signed onset-volume differences were +5.20, −1.73, −12.13, and −1.73 pL for `001011`, `001100`, `100111`, and `110000`. The two fine 1313 runs support the same lineage-level conclusion as sensitivity evidence and remain outside the registered exact-prefix gate. Independent recounting from the saved addresses and exterior flags reproduced the paired events and differences in both runs.

[Protocol](inner_expulsion_resume270_protocol.md) · [Runner](../benchmarks/inner_expulsion_resume270.py) · [Scorer](../benchmarks/inner_expulsion_resume270_score.py)

Saved trajectories, registered inputs and per-lineage comparisons are under `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/inner-expulsion-resume270-v1/`.
