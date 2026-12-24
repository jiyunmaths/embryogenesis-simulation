# Static tests of contact-rim force balance

The registered static comparison distinguishes a feasible tension ratio from actual local force balance. On two spherical caps constructed to satisfy the continuum three-sheet balance, the facet-based rim residual and the model's initial volume-constrained dissipation both decline as the surfaces are refined. Applying an admissible contact tension to the previously used faceted doublet does **not** balance its rim or cure its sensitivity to exact mesh subdivision. These are manufactured-fixture diagnostics, not qualified moving 3D mechanics or embryonic measurements.

## What was tested

The [protocol](rim_young_force_protocol.md) was fixed before the new cap results. Each cap fixture has unit sphere radius, free-surface tensions of 1, and a single flat shared interface. For sphere centers at `z = ±c`, the analytic residual per unit rim length is `|gamma_contact − 2c|`. Three fixed cases test exact continuum balance (`c=0.6, gamma_contact=1.2`), an impossible tension triangle (`c=0.6, gamma_contact=2.4`), and a permissible ratio with an incorrect angle (`c=0.3, gamma_contact=1.2`). The generated cap surfaces at the three resolutions are individually projected samples of the analytic spheres; they are **different polyhedral approximations**, not exact subdivisions of one surface. The interface disk uses a central fan and was not tested for shape-regular mesh convergence.

The facet estimator sums outward conormal vectors from the actual three adjacent triangles on each rim edge; it is a piecewise-planar estimate, with measurable finite-mesh bias. The continuum column is an independently specified exact geometric target for the manufactured cap, not a wet-lab result. At every rim edge, a separate check reconstructs the force of its inserted midpoint from the refined surface-energy gradient.

| Manufactured cap | Continuum residual | Facet RMS at 16, 32, 64 rim edges | Constrained initial dissipation at the same resolutions |
|---|---:|---|---|
| Balanced | 0 | 0.2465 → 0.1172 → 0.0570 | 0.003381 → 0.000596 → 0.000132 |
| Inadmissible tension | 1.2 | 1.4465 → 1.3172 → 1.2570 | 0.6078 → 0.8689 → 1.0690 |
| Admissible tension, wrong angle | 0.6 | 0.8342 → 0.7150 → 0.6568 | 0.1834 → 0.2435 → 0.2851 |

Mobility is fixed at 0.05 and volumes are constrained instantaneously. Dissipation is an integrated quantity; changes do not by themselves identify where the force acts or prove an asymptotic rate. In particular, shrinking RMS imbalance in the manufactured balanced cap and the computed rate is evidence for a better-behaved fixture over these resolutions, not a dynamic convergence result.

## Saved faceted doublet

Both tension settings use the same remeshed saved geometry and the same two exact midpoint refinements. `gamma_contact=1.2` satisfies the tension-triangle inequality but its raw rim residual remains 0.5588 on every exact subdivision: that geometry is not force balanced. Its constrained initial dissipation increases `0.2004 → 2.3847 → 6.8202`; the original `gamma_contact=2.4` fixture increases `0.2605 → 2.4618 → 6.9258`, with rim residual 0.6412. These are fixed polyhedra with additional vertex degrees of freedom and an unchanged mobility rule. Changing the tension in isolation is therefore insufficient to qualify the original fixture. Other facet creases and the area-lumped metric also contribute to the response; this comparison does not assign the entire discrepancy to the rim.

## Gates and reproducibility

All preregistered screens passed: closed oriented meshes and three incident physical patches at each rim edge, positive areas, masses and volumes, bounded tangent-volume rate, exact midpoint energy and volume, edge midpoint load identity, prescribed cap-estimator screens and unchanged source/input pins. Across all 15 fixtures, the maximum volume-rate residual was `3.25e-14` and maximum midpoint-load relative discrepancy was `3.86e-14`. These screens do not check moving-surface embeddedness or solve the finite-time mesh-convergence gate.

The runner and all 15 fixture arrays, physical parameters, volume targets and per-edge vectors are saved in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-young-force-v1/`. The report `result.json` SHA-256 is `2d1652cd2a7b993760b931de4f25d2f55e9add55bdc7c228a14c53cdff5778a4`; its source and input pins were stable. Ten focused unit tests passed, including three added after the run that independently compare the recorded rates with the existing `VertexDoublet` velocity implementation. The [independent saved-array audit](../archive/study-reviews/2026-11-15-smooth-young/rim-young-independent-audit.json) reconstructed all 15 fixtures and passed its declared checks; independently splitting incident faces gave a worst midpoint-load relative error of `3.94e-14`. The input doublet and its earlier failures were known before registration; the new cap results were not.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 PYTHONPATH=. \
/home/sji/miniforge3/envs/deeplearning/bin/python benchmarks/rim_young_force_diagnostic.py \
  --output /tmp/rim-young-force-reproduction
```
