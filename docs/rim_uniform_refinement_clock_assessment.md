# Mesh sensitivity after timestep refinement

The [post-result clock test](rim_uniform_refinement_clock_protocol.md) shows that the failed [nested-mesh energy comparison](rim_uniform_refinement_assessment.md) persists at both finer tested timesteps. Both mesh-specific timestep comparisons meet their predeclared endpoint checks; both intermesh energy comparisons still fail the original 1e-4 bound. This isolates the finding more strongly from timestep choice over the tested range, but does not establish a continuum limit or identify the cause of the spatial sensitivity.

The test restarts the same doublet and its exact midpoint refinement, without changing forces, volume constraints, or fixed-bond assumptions. Four paths reach physical time 1/128. All accepted frames pass the registered quality, volume, energy, local dissipation-budget, shell/ownership and sampled intersection checks. Each requested timestep was accepted without backtracking, giving exactly 16 or 32 steps and matched clocks on each pair of meshes.

| Comparison | Contact-area difference / initial area | Energy difference / initial energy | Declared outcome |
| --- | ---: | ---: | --- |
| Coarse mesh, dt 1/2048 vs 1/4096 | 0.00000697 | 0.0000000234 | Both within-mesh gates pass |
| Fine mesh, dt 1/2048 vs 1/4096 | 0.0000330 | 0.000000738 | Both within-mesh gates pass |
| Coarse vs fine at dt 1/2048 | 0.0324084 | 0.000600155 | Contact passes; **energy fails** |
| Coarse vs fine at dt 1/4096 | 0.0323823 | 0.000599440 | Contact passes; **energy fails** |

Within-mesh thresholds were 0.005 for contact area and 0.00001 for energy. The unchanged original between-mesh thresholds were 0.05 and 0.0001, respectively. The finer-clock intermesh energy difference is about six times its bound. These engineering thresholds are not experimental measurement error limits. The setup samples one surface and only two meshes and two finer timesteps; no global convergence rate, biological prediction, contact rearrangement, transport, or division is established. An instantaneous dissipation-rate discrepancy was already observed before time integration, but the relative contributions of mesh forces and area-weighted friction remain an open mechanistic question.

The runner reports passing framewise guards and unchanged input/source hashes. The [independent saved-data audit](../archive/study-reviews/2026-11-15-rim-refinement/clock-independent-audit.json) reconstructs the accepted clocks, statewise properties and endpoint comparisons. The triangle-intersection checks apply at saved times only, not between frames. Focused tests for construction and existing continuation passed 4/4.

- [Runner](../benchmarks/rim_uniform_refinement_clock.py) and [protocol](rim_uniform_refinement_clock_protocol.md).
- Saved trajectories and producer report: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-uniform-refinement-clock-v1/`; report SHA-256 `2a5441873570d770ca605730a7aea21fb30ad17d423706546a1c308e05c28dc3`.
