# Optimized backend: selected 72-unit protocol qualification

Registered 16 October 2026 before execution. Twelve optimized trajectories compare against immutable, reviewed original-backend trajectories. This is numerical qualification, not additional independent biological evidence.

## Selection and scope

Use history 1101 abrupt and ten-unit gradual withdrawal, plus history 1103 abrupt withdrawal. These deliberately cover convergence, withdrawal-route-dependent retention and history-dependent retention. Both low/high preparations and dt=0.001875/0.0009375 give twelve paths, nested within two existing histories. Each runs physical t258–330, with the original common late window elapsed 48–72. The selection is outcome-informed engineering coverage; it cannot estimate prevalence. Intact coupling, history 1102, new parameters, division and other contexts remain outside this qualification.

Restore the exact accepted fine prepared checkpoint used by each original pair through explicit `OptimizedWithdrawalGpu.from_baseline`, then apply the original numerical clock fields. Preserve chemical corrections, phase carry, withdrawal schedule and physical parameters. Use the versioned integrated backend with exact provenance validation. Compare saved original trajectories rather than spending compute repeating an already reviewed baseline. No speedup estimate is derived from historical-versus-current elapsed time.

## Gates and evidence

Pin the integrated implementation, this plan, accepted original review and all selected baseline histories, chemistry arrays and final checkpoints. Verify original evidence hashes against that review, including initial prepared files. Preserve the prior original solver bytes; do not rewrite historical protocol hashes after the new checkpoint guard.

Reuse the original long-run function in an isolated local namespace with only the start function, checkpoint replay class and CPU-prefix replay class changed to the opt-in backend. No global monkeypatch. All original checks remain: actual-start eight-step CPU reference, exact replay at start and elapsed 12 and 36, positivity and physical gates each step, 481 saved observations, boundary/connectivity and conservative transport checks, exact ramp-corner bracketing and DOP853/Radau frozen controls segmented at the ramp end.

Compare optimized against original over all 481 observations: chemical log, polarity, relative volume and relative transport differences <=1e-5; no unmatched times or cells. Endpoint visible/effective phase differences <=2e-5, recomputed from saved full checkpoints. Both optimized timestep paths must satisfy the existing limits (chemical log <=0.005, polarity <=0.01, relative volume <=0.005, relative transport <=0.01). No threshold widening.

For each selected history/schedule, independently compute low/high target separation and classify over the final 24 units using the original thresholds: minimum >0.1 for sustained separation, maximum <=0.001 for convergence, otherwise unresolved. Optimized outcomes must match the original for both moving and frozen arms at both clocks. These remain finite-window outcomes, not identity or asymptotic bistability.

Stop on any gate failure and retain evidence. Do not automatically rerun, change tolerances or install the backend as the default. Completion requires a separate saved-data review before acceptance.

## Execution

One serial coordinator on the GTX 1080 Ti. Outputs remain separate under `output/studies/optimized-long-qualification/`. Twelve paths and four full checkpoints each should require approximately 12–15 GB. Initial runtime expectation is 8–10 hours, updated from observed progress. CPU prefixes, compressed checkpoint provenance and independent controls add overhead. This estimate is not itself a speed benchmark. No claim is made for every mature configuration or the complete original 36-path protocol.
