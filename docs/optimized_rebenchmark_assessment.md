# Optimized mature GPU: renewed benchmark assessment

All six short matched cases pass. The median case speedup is **1.334×**, or **25.0% less simulation-step time**. Case medians range from 1.315× to 1.346×. This is a step-only gain, not an end-to-end production speedup.

| Preparation | Clock | Median step speedup |
| --- | --- | ---: |
| h1101_low_high_wait | fine | 1.339× |
| h1101_low_high_wait | refined | 1.315× |
| h1102_high_low_wait | fine | 1.339× |
| h1102_high_low_wait | refined | 1.346× |
| h1103_high_high_minus | fine | 1.329× |
| h1103_high_high_minus | refined | 1.321× |

Each case starts from a reviewed original checkpoint in the completed moving delayed-response experiment. Both backends perform ten warmup steps and three timed blocks of 100 steps, with alternating order and CUDA synchronization. The six cases cover three histories and both clocks, including transferred wait starts and post-wait negative challenges. Seventeen existing optimized-backend regression tests pass.

At sampled comparisons through 310 steps, chemical, volume and transport discrepancies are zero in all six cases. Maximum polarity discrepancy is 4.34e-19, visible phase discrepancy 2.27e-13, and effective phase discrepancy 1.38e-14. Every optimized checkpoint restores exactly and remains exact for eight replay steps. Sampled physical and positivity checks pass. This is not a bitwise-equality assertion for every intermediate step or a new full-window qualification. The benchmark checks are programmatic original-versus-optimized comparisons; no independent CPU-prefix or full moving-science audit was rerun here.

Checkpoint writes took approximately 115–117 seconds in the measured cases; restores took about 3.4–3.6 seconds. Compilation, restore, checks and checkpoint writes are excluded from step timing. No original-versus-optimized checkpoint-speed ratio was measured. Production savings will depend on the fraction of time spent in steps versus I/O and reference checks.

## Adoption decision

On 18 October 2026 the user selected the optimized backend for future work, superseding the earlier instruction to keep optimization qualification stopped. Prefer the explicit optimized mature backend for new supported protocols, with the original as reference. Do not reinterpret historical original-backend results or silently change their runners/checkpoints. The supported implementation still requires 16 mature cells, no active division and constant adhesion; this does not authorize applying it to unsupported developmental configurations.

The next required numerical step is a scoped full-window optimized comparison covering a moving transfer, moving wait and delayed challenge, against already reviewed original trajectories, at both clocks. Verify response waveforms and classifications, physical gates, CPU prefixes, checkpoint replay and source/binary provenance. The old interrupted withdrawal qualification remains historical; it is not evidence of completion. No long qualification or new scientific job was launched by this benchmark, and no default runner was changed.

Data and checkpoint artifacts are under `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/2026-10-18-mature-rebenchmark`. See [design](optimized_rebenchmark.md), [machine-readable assessment](optimized_rebenchmark_assessment.json) and [benchmark script](../archive/benchmarks/2026-10-18-mature-rebenchmark/benchmark.py).
