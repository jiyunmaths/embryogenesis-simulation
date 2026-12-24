# ERK accumulation improves early ICM marker balance in the faster hybrid

**14 December 2026.** Both histories meet the registered improvement criterion. Accumulation increases the GATA6-high share at 64–89 cells while moving the difference between GATA6-high and NANOG-high closer to the mouse reference. The result holds in the model-defined ICM and among cells with no exterior face. [Protocol](mouse_blastocyst_hybrid_erk_protocol.md)

## Paired marker results

Each row averages cell fractions over the same 28 frames, from 64 to 88 cells at times 16.625–20.0. Both rules receive the same ligand curve, division schedule and ICM mask from the recorded run.

| History | Rule | NANOG-high | GATA6-high | Unresolved | GATA6 minus NANOG |
|---|---|---:|---:|---:|---:|
| 1313 | Faster clock | 42.82% | 17.34% | 39.84% | −25.47 pp |
| 1313 | With ERK accumulation | 29.43% | 25.13% | 45.44% | −4.30 pp |
| 1314 | Faster clock | 34.08% | 28.60% | 37.32% | −5.47 pp |
| 1314 | With ERK accumulation | 27.48% | 38.36% | 34.16% | +10.88 pp |
| Equal-history average | Faster clock | 38.45% | 22.97% | 38.58% | −15.47 pp |
| Equal-history average | With ERK accumulation | 28.45% | 31.75% | 39.80% | +3.29 pp |

GATA6-high increases by **7.79** and **9.76 percentage points** in the two model ICM cohorts. The group remains slightly NANOG-heavy in 1313 and becomes GATA6-heavy in 1314. The equal-history mean moves closer to the mouse stage reference of about +18 percentage points. The individual marker proportions and marker thresholds still differ from the experimental readout. The model ICM provides 22–30 cells per frame in 1313 and 20–30 in 1314. [Mouse census and marker reference](mouse_blastocyst_targets.md)

The strictly inside cohort confirms the direction. GATA6-high rises from **20.03% to 28.46%** in 1313 and from **24.30% to 34.38%** in 1314. The NANOG-high share falls from 35.61% to 26.69% and from 35.16% to 28.99%, respectively. In the model ICM, the fraction with both normalized markers at or above 0.75 falls from 25.49% to 21.67% in 1313 and from 27.82% to 12.76% in 1314. At a threshold of 1.0 it falls to zero in both histories. Unresolved labels and coexpression are scored separately. The coexpression proxy lacks reporter calibration.

In a secondary recount, 63 ICM cell-frame observations in 1313 and 77 in 1314 are unresolved under the instantaneous rule and GATA6-high under the accumulated rule. Accumulated exposure exceeds the instantaneous reading in all 140 observations, consistent with the circuit retaining an earlier stronger signal. Two GATA6-high observations become unresolved in 1313. All NANOG-high losses become unresolved in the paired same-frame comparison. These observations can count the same cell across several frames.

## Capture and audit

Both native captures ran from the zygote at step 0.125 to time 20.0 and qualified. We saved 160 intervals per history, including continuous cell-addressed ligand represented by the BDF solver's piecewise polynomial within each interval. Left endpoints record the state after any division or remap. Each replay starts from the corresponding native 32-cell marker and memory state. The native fast-clock replay reproduces all **9,888 marker labels** from time 9.125 through 20.0, with maximum absolute concentration error **5.06 × 10⁻⁶**. Radau and DOP853 agree on every label in both branches and both histories. Their maximum disagreement is **1.48 × 10⁻⁷** in normalized marker units. A separate RK45 integration with barycentric reconstruction reproduces the stage fractions. The instrumented and uninstrumented CPU smoke runs also agree exactly through eight cells.

The historical runs provide a check on the starting model. In 1314, the new capture reproduces the older ICM proportions. In 1313, its GATA6-high share is 0.89 percentage points lower. Strictly inside masks vary between the new and historical runs. The replay uses the new run's masks in both branches, so those differences cannot account for the within-recording effect.

On the older trajectory the same accumulation rule reduced GATA6-high calls. On these two hybrid trajectories it improves the early ICM marker balance. The sign therefore depends on the recorded developmental context. This comparison isolates how the intracellular rule reads ligand. It leaves open how the same rule would affect the ligand field, cavity and ICM when the new marker states feed back on a live simulation.

[Summary](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/mouse-blastocyst-hybrid-erk-v1/summary.json) · [1313 ligand record](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/mouse-blastocyst-hybrid-erk-v1/1313-record.json.gz) · [1314 ligand record](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/mouse-blastocyst-hybrid-erk-v1/1314-record.json.gz) · [Recorder](../benchmarks/mouse_blastocyst_hybrid_erk_record.py) · [Scorer](../benchmarks/mouse_blastocyst_hybrid_erk_score.py)
