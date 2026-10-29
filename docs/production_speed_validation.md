# Production-GPU validation of isolated optimized mechanics

Registered 16 October 2026, before execution. This is an engineering qualification, not a new biological experiment or automatic backend adoption.

## Fixed design

Use the free GTX 1080 Ti (UUID GPU-2991ab3d-dcbd-41f3-eac1-133be278f56e). Compare the unchanged `WithdrawalGpu` with the isolated candidate in `archive/benchmarks/2026-10-15-spatial/benchmark.py`. The candidate combines constant-adhesion fusion, reciprocal reuse in force/tension calculations, and geometry warp reduction; preserve precision, phase carry, compensated chemistry and all existing numerical checks. No production module is modified.

Run histories 1101 and 1102, abrupt withdrawal, low preparation, over the sensitive full six-unit interval t258–264. For each history use dt=0.001875 and 0.0009375, and both backends: eight paths. Start each backend from the same reviewed prepared checkpoint for its clock, taken from the accepted long experiment. No changes to physical parameters or tolerance relaxation. Alternate backend execution order between clock pairs.

## Gates before speed interpretation

- Verify source, input, checkpoint and CUDA library hashes. Pin this plan and the isolated runner before execution. Never overwrite the original study or benchmark.
- Each actual start: eight-step comparison with the independent NumPy reference using existing prefix limits; exact candidate-to-candidate or baseline-to-baseline checkpoint replay including chemical corrections and intervention metadata. The local prefix function uses the appropriate replay class without changing global production code.
- At elapsed three: checkpoint and verify exact restoration plus eight subsequent steps. Keep final checkpoints and all 41 observations at 0.15-unit intervals.
- Preserve every-step physical/positivity/target-volume/no-division checks. At observations require connected cells, boundary occupancy <1%, conservative transport residual <=1e-10, and unchanged lineage/RNG metadata.
- Compare each backend pair over the whole sampled trajectory: maximum log concentration, polarity, relative volume and relative transport discrepancies <=1e-5; no unmatched observations. Endpoint visible/effective phase <=2e-5, with chemistry/polarity/volume/transport <=1e-5. Record chemical correction difference separately. These are numerical agreement tolerances, not a claim of bitwise equivalence.
- Compare both clocks separately within each backend using the accepted limits: chemical log error <=0.005, polarity <=0.01, relative volume <=0.005, relative transport <=0.01, and no unmatched observations.
- Stop on failure and retain all prior evidence. No automatic rerun, tolerance widening or adoption. Independent saved-data review is required after completion.

## Performance measurement

Record synchronized checked-step timing and full path wall time, including CPU prefix, observations, compressed checkpoints and restart checks. Full path timing has one matched pair per history/clock and is a diagnostic total-workload measure, not a statistically precise whole-study speedup. Hashing after timing is excluded. Then, only after all full-window gates pass, run three alternating-order short timing trials from the baseline refined history-1101 elapsed-three checkpoint: five warmup and 200 timed steps per arm. Record wall and GPU event timings and endpoint agreement. These trials exclude checkpoint/reporting/reference work. Report the two timing scopes separately and do not transfer gains to division or activity-dependent adhesion.

## Execution

Runner and output: `archive/benchmarks/2026-10-16-production-validation/`. Local disk has approximately 66 GB free; expected checkpoints occupy about 6 GB. The production GPU is idle after completion of the long study. Use a single serial coordinator, PyTorch arrays and custom CUDA. The candidate is restricted to mature 16-cell constant-adhesion contexts; this does not qualify fresh cleavage, variable cell counts, activity-dependent adhesion, all withdrawal schedules, or the full 72-unit horizon.
