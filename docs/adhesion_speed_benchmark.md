# Isolated GPU adhesion speed benchmarks

Two candidates were measured on the spare GTX 1080 (8 GB), while the registered scientific experiment continued on the GTX 1080 Ti. Production solver files and scientific checkpoints were not modified. These are engineering benchmarks, not scientific qualification or a demonstrated production-study speedup.

## Measured results

| Candidate | Adhesion-only speedup | Full-step median milliseconds, baseline → candidate | Full-step speedup | Full-step time saved |
| --- | ---: | ---: | ---: | ---: |
| PyTorch sum/subtract | 1.089× | 66.96 → 66.07 | 1.014× | 1.33% |
| Fused CUDA sum/subtract | 3.272× | 67.62 → 63.13 | 1.071× | 6.65% |

Both variants exploit constant adhesion in the current polarity-only branch: attraction_i = A (sum_j shell_j - shell_i). The PyTorch candidate uses a reduction followed by subtraction. The fused CUDA candidate loads the 16 shell values per voxel once, computes the sum, and writes all 16 outputs. Neither changes the timestep, chemical method, precision/carry scheme, polarity graph, physical gates, or conservative transport. The candidate rejects nonconstant activity-dependent adhesion.

## Benchmark design and numerical scope

The source is the reviewed history-1101 abrupt-low refined checkpoint at elapsed three, close to the sensitive chemical excursion. The grid is 120 cubed with 16 cells. Each candidate is compared with the original qualified step implementation on the same GPU, at dt=0.0009375. The candidate step is an isolated copy of the original method with exactly the attraction expression replaced; the original source and modified text are saved for inspection. No global monkeypatch or production-source edit is used.

Adhesion microtiming uses seven alternating-order batches of 30 calls after warmup. Full-step timing uses three alternating-order paired trials, each with five equal warmup steps and 200 timed steps. Both arms retain the original per-step audits, positivity and target checks. GPU events and synchronized wall timings are recorded. Restoration, checkpoint I/O, whole-study observation work, and CPU reference prefixes are excluded from full-step timing. The display GPU has background load, so the small PyTorch gain should be treated as marginal rather than a reliable improvement.

For both candidates, all recorded endpoint discrepancies in visible phase, chemical state, polarity, volumes and transport are zero in these short trajectories. The maximum difference in represented phase (visible plus carry) is about 1.11e-16. This is short-window agreement at one checkpoint, not bitwise equivalence of the carry or evidence of full-horizon equivalence. The finer clock reaches elapsed 3.1921875 after warmup plus timed steps. All physical checks pass.

## Where to optimize next

Fixed-state component microtimings on the same GTX 1080 are:

* contact transport: 3.13 ms per call.
* geometry refresh: 14.70 ms per call.
* audit: 5.30 ms per call.
* chemistry: 0.97 ms per call.

These isolated timings are not an additive full-step profiler breakdown. Nevertheless, they show that chemistry is a small part of the measured cost, and geometry refresh is substantially more expensive. The fused adhesion result is useful but cannot by itself deliver a large overall speedup. Next, profile the mechanics/geometry kernels and memory traffic, then test spatial-work reduction or kernel fusion while preserving per-step failure checks. Audit fusion may save additional work but has not been benchmarked or qualified here.

Before adopting the fused candidate scientifically: test additional states and the full six-unit transition window, exact restart, paired timesteps, and performance/agreement on the production GTX 1080 Ti once the ongoing study finishes. Broader feedback branches require a separately verified formula. Do not infer a full-study ETA reduction directly from the spare-GPU step ratio.

Raw benchmark code, original/modified step text, timings, correctness records, and CUDA source are in [PyTorch benchmark](../archive/benchmarks/2026-10-15-adhesion/report.json) and [fused CUDA benchmark](../archive/benchmarks/2026-10-15-adhesion-fused/report.json). Source hashes were rechecked when this summary was generated.
