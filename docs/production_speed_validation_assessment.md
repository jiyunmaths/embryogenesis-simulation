# Production-GPU optimization: validation assessment

**The isolated optimized backend passes the registered six-unit validation in both histories and at both timesteps.** Eight runs finished 2026-10-16T08:59:07-04:00, in 54 min 58 s. A separate saved-data audit passes. This is scoped numerical acceptance; the production implementation remains unchanged.

## Performance

On the GTX 1080 Ti, three paired short timing trials give median checked-step times of **44.97 ms original versus 34.00 ms optimized**: **1.323× faster, or 24.4% less time per step**. Individual ratios are 1.317×, 1.323× and 1.323×. Full six-unit run step timings independently give 1.319–1.331×. This confirms the approximate 1.32× gain previously measured on the spare GTX 1080.

Whole-path gains are smaller, **1.111–1.174×**, corresponding to approximately 10.0–14.8% less elapsed time, because CPU-reference checks, reporting and checkpoint I/O remain. These are four matched path measurements, not repeated whole-workload timing trials.

| Case | Original full-path seconds | Optimized full-path seconds | Full-path speedup |
| --- | ---: | ---: | ---: |
| h1101_abrupt_low_fine | 355.2 | 311.9 | 1.139× |
| h1101_abrupt_low_refined | 503.2 | 432.6 | 1.163× |
| h1102_abrupt_low_fine | 349.0 | 314.0 | 1.111× |
| h1102_abrupt_low_refined | 509.3 | 433.7 | 1.174× |

Full-path timings include actual-start CPU checks, observations, checkpoint writes and exact replay. Output evidence hashing is excluded. Short paired timings include existing checked steps but exclude checkpoint/reference/reporting work. Do not extrapolate the measured 24.4% step saving to the total runtime of a 72-unit scientific study without measuring its overhead mix.

## Numerical agreement

All four original/optimized comparisons and all four within-backend timestep comparisons pass. The comparison window spans the complete sensitive abrupt-low excursion, not merely its settled endpoint.

* Maximum sampled chemical log discrepancy between backends: **1.30e-9**, versus a 1e-5 limit.
* Maximum relative transport discrepancy: **2.51e-8**, versus 1e-5.
* Maximum polarity discrepancy: **7.16e-12**; relative volume discrepancy: **4.39e-10**.
* Maximum endpoint visible phase difference: **5.96e-8**; effective phase difference including carry: **3.71e-9**, both below 2e-5.
* Endpoint chemical-correction differences are at most **2.12e-16**.
* Maximum chemical timestep discrepancy remains **0.001900**, below 0.005, for both implementations. Original and optimized discrepancies agree to roughly 5e-10.

These are very small but nonzero full-window differences: the candidate is not bitwise equivalent to the original solver. Exact replay means that each backend reproduces its own checkpoint continuation, not that the two backends produce identical bits. All eight actual-start CPU-reference and exact restart checks pass; physical, positivity, boundary, connectivity and conservative transport checks also pass.

## Review and scope

The [saved-data audit](../archive/benchmarks/2026-10-16-production-validation/review.json) verifies registered source/input/output hashes, independently recomputes trajectory and timestep discrepancies and checks geometry/transport validity at saved observations. It separately recomputes endpoint phase and carry differences from the full checkpoints. CPU prefix and exact GPU replay are verified execution records, not rerun during this audit. The [machine-readable assessment](production_speed_validation_assessment.json) pins the review and registered protocol.

Acceptance covers histories 1101/1102, mature 16-cell constant-adhesion tissue, abrupt-low withdrawal, t258–264, and dt=0.001875/0.0009375 on the registered GTX 1080 Ti. It does not qualify division, changing cell counts, activity-dependent adhesion, all schedules or a 72-unit horizon. The benchmark still uses PyTorch arrays plus isolated custom CUDA; no scientific source module or prior result was changed.

## Decision

The candidate is suitable for the next step: integrate it as an explicit, versioned opt-in backend with capability guards, checkpoint provenance and the original backend retained. Recheck the integrated code against this isolated candidate before using it. Then qualify the intended longer protocol or additional mechanical branch before making scientific claims from it. Do not silently make the archived benchmark the default solver or treat the short validation as a new biological result.

No new run or production integration was performed during this review. Scientific README/manuscript/ledger claims are unchanged.
