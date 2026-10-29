# Mechanics and geometry speed benchmark

Recorded 2026-10-15T14:05:19-04:00. The combined isolated CUDA candidate achieved **1.322× full-step speedup**, reducing median step time from **66.73 to 50.47 ms** (24.37% less time), on the spare GTX 1080. Three paired trial speedups were 1.314×, 1.326× and 1.310×. The scientific study continued on the GTX 1080 Ti, using its unchanged solver. This is not yet a measured production-study speedup or scientific qualification.

## What changed

The prototype retains PyTorch GPU arrays and custom CUDA. It combines the previously tested fused constant-adhesion calculation with two mechanics changes: compute a reciprocal once and reuse it for the tension-field radial normalization, and reuse inverse squared grid spacing in the force stencil. The geometry kernel uses warp shuffles for the final reduction stages while retaining the addition order. Double precision, phase carry, compensated chemistry, timestep, conservative transport and every-step failure checks are retained. Reciprocal multiplication can nevertheless change floating-point rounding.

The implementation lives only in `archive/benchmarks/2026-10-15-spatial/`. It uses a copied step method with isolated force substitution and a subclass geometry refresh; original production modules were not edited. The fused adhesion specialization requires 16 cells and constant adhesion, and rejects activity-dependent adhesion. It is not a general developmental backend.

## Where the time went

PyTorch CUDA profiling of separate 20-step windows gives these kernel times. These instrumented windows help locate the gains; the unprofiled paired full-step timing above is the primary performance result.

| Kernel | Original ms/step | Candidate ms/step |
| --- | ---: | ---: |
| Force stencil | 22.55 | 14.62 |
| Tension field | 12.13 | 8.68 |
| Geometry reduction | 10.32 | 9.63 |

The largest gain comes from mechanics arithmetic, with a smaller geometry-reduction gain. Fused adhesion also contributes. These simultaneous changes are not a factorial benchmark, so their individual full-step contributions have not been isolated. Nsight captured a trace but its analysis importer was unavailable; the breakdown here comes from PyTorch profiling.

## Test design and agreement

The timing source is the reviewed history-1101 abrupt-low refined checkpoint at physical time 261, near the sensitive chemical excursion. The grid is 120³ with 16 cells and dt=0.0009375. Three paired trials alternate execution order, with five warmup and 200 timed steps per arm. Timings synchronize the GPU and exclude restoration, checkpoint writes, whole-study reporting and CPU reference prefixes. The display GPU has variable background load.

In all three trials, visible phase, chemistry including its correction, polarity, volumes and transport agree exactly at the endpoint. Effective phase (visible plus carry) differs by at most 2.22e-16. Direct geometry and intermediate reduction arrays match exactly. Existing physical gates pass.

Two additional 200-step comparisons use the qualified history-1102 intact-high and history-1103 ramp-low prepared states at dt=0.001875. Both pass, with zero measured differences in the same visible fields and effective-phase differences no greater than 3.33e-16. Each candidate also passes exact checkpoint restoration and eight subsequent steps, including withdrawal schedule metadata. These checks cover short windows in three existing histories; they do not establish full-horizon equivalence, timestep convergence or division support.

## Before scientific use

Run the complete six-unit sensitive transition window with matched baseline/candidate trajectories and both qualified timesteps. Include the actual-start CPU reference and restart checks. Repeat performance measurements on the production GTX 1080 Ti after the ongoing study finishes, then register the candidate as a distinct method before adopting it. Until then, leave the active study unchanged and do not use this spare-GPU ratio to revise its ETA.

The [machine-readable summary](spatial_speed_benchmark.json) includes source hashes, timing trials and extra checks. Raw [benchmark report](../archive/benchmarks/2026-10-15-spatial/report.json), [additional checks](../archive/benchmarks/2026-10-15-spatial/additional_checks.json), source, exact copied step texts and profiler traces are retained in the benchmark directory. All pinned benchmark/source hashes were rechecked when this report was written. README scientific claims, manuscript and results ledger are unchanged by this benchmark.
