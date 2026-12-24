# Consistent friction metric: static identity passes, moving screen unqualified

The [registered candidate](rim_consistent_metric_protocol.md) replaces lumped nodal surface and contact-line friction by the consistent piecewise-linear finite-element mass matrix for the same isotropic area-plus-line drag. The surface energy, force, volume constraints, initial states, mobility and line-friction length `ell=0.20` were unchanged. The parameter remains uncalibrated. This is a fixed-topology manufactured doublet, not an embryo or a coupled chemistry simulation.

The independently audited static prerequisite passed at all six control/shape starts. On exact midpoint subdivision of the 16-sector surface, the pullback of both the surface and line matrices agreed with their coarse counterparts within `2.2e-16` normalized error; force and volume-gradient pullbacks also agreed. Positive definiteness, constant-velocity friction, volume tangency, KKT balance and energy-dissipation checks passed. This fixes the particular lumped-metric inconsistency under exact subdivision, but does not remove extra fine-mesh modes or prove dynamic convergence.

All twelve moving trajectories reached the horizon and passed the producer's recorded physical, volume, energy-budget, triangle-quality and sampled-intersection checks. Four failed the preregistered exact-clock gate: **control and shape at 64 sectors with cap 1/4096**, and **control at 32 sectors with both caps 1/512 and 1/1024**. Backtracking produced accepted timesteps shared between nominally distinct clock schedules. The 16-sector time checks passed; the 32- and 64-sector control clock checks did not. Consequently the overall registered 16/32/64 screen is **not qualified**, regardless of the numerical values below.

The table shows raw `S = y_shape - y_control`, where `y` is the fractional change in contact area over the registered horizon. These are descriptive endpoint values, **not accepted mesh-convergence results**.

| Sectors | Coarser prescribed cap | Finer prescribed cap |
| ---: | ---: | ---: |
| 16 | −9.1704694e−5 (1/512) | −9.1643574e−5 (1/1024) |
| 32 | −1.1939015e−4 (1/512) | −1.1923773e−4 (1/1024) |
| 64 | −1.4176405e−4 (1/4096) | −1.4172304e−4 (1/8192) |

The raw response differences relative to the smaller magnitude were 30.19% and 30.11% for 16→32, and 18.74% and 18.86% for 32→64, numerically below the 50% response threshold. This does **not** pass the screen: clock gates failed, and the 32→64 comparisons use different cap pairs even apart from backtracking. All share the same horizon, but it is not a same-timestep spatial comparison. As in the previous studies, the check for collisions applies to saved frames and does not certify motion between them.

An [independent reconciliation](../archive/study-reviews/2026-11-15-rim-consistent-metric/panel-independent-reconciliation-v2.json) and per-trajectory reports reconstructed all **12 trajectories, 274 accepted steps and 286 frames**, including unchanged starting states, numerical forces, volumes, metric, velocity, timestep clocks and reported endpoint responses. The enhanced reconciliation also checked final checkpoint states, forces and clocks against each trajectory. All reconstruction checks passed and the four clock failures were confirmed. The [static audit](../archive/study-reviews/2026-11-15-rim-consistent-metric/static-independent-audit.json) was completed before the moving run. Seventeen focused regression tests and `git diff --check` passed. The 300-second per-case limit was checked at step boundaries; one in-progress step was not preempted.

The output is saved at `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-consistent-metric-moving-v1/`, with SHA-256 `90b9e9cd0d08093ef2456ba2c4409b006e56c3efe84bdca6c3e6ddf37b8bab44` for `result.json`. Prior outputs and the earlier failed spatial screen remain intact. A separately registered, finer and genuinely distinct clock test would be needed before interpreting this candidate's moving response; no result here qualifies contact rearrangement, chemical transport or biological shape predictions.
