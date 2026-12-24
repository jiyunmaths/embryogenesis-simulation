# Nested mesh sensitivity at a fixed-bond doublet

The [registered test](rim_uniform_refinement_protocol.md) **failed its endpoint energy-agreement gate**, although both individual trajectories passed their numerical guards. One global midpoint map split every triangle into four, including both owners of the shared contact. The coarse (459 vertices) and fine (1,851 vertices) meshes exactly represent the same initial piecewise-planar surface algebraically. Both pass shell and sampled-intersection checks; minimum refined quality is 0.245413, and relative initial energy and volume differences round to zero. This is one engineered doublet, not a population of embryos.

Both paths reached time 1/128 with volume, quality, energy-dissipation and accepted-frame topology/intersection checks passing. The coarse path used 8 accepted steps; the fine path used 9 after its first requested step backtracked. The two paths thus have the same endpoint but not identical accepted timesteps.

| Endpoint measure | Coarse | Fine | Registered comparison |
| --- | ---: | ---: | --- |
| Contact area | 0.01997754 | 0.01930794 | Difference is 3.245% of initial contact area; passes 5% bound |
| Surface energy | 25.39724096 | 25.38196562 | Difference is 0.06014% of initial energy; **fails** 0.01% bound |
| Energy decrease from start | 0.00199750 | 0.01727283 | Difference is 0.01527534 |
| Minimum accepted triangle quality | 0.239811 | 0.230091 | Both exceed 0.05 |

The energy discrepancy is about 6.01 times its declared bound. The energy tolerance is an engineering criterion, not a calibrated experimental accuracy target. The fact that the contact-area criterion passes does not rescue the failed joint screen. The [independent saved-data audit](../archive/study-reviews/2026-11-15-rim-refinement/mesh-independent-audit.json) verifies the algebraic child faces, input/source hashes, accepted clocks, volume, energy, dissipation, quality and framewise topology, while independently confirming the energy-agreement failure.

## Exploratory diagnostic

At the **identical initial represented surface**, the discrete instantaneous dissipation rate is 0.26050 on the coarse mesh and 2.46179 on the fine mesh, a 9.45-fold difference. Maximum vertex speed is 0.1682 versus 0.3793. The RMS difference between the fine velocities at inherited vertices and the coarse velocities at those same coordinates is 0.10293; fine-mesh RMS speeds at inherited and new vertices are 0.12813 and 0.07608. These are post-result diagnostics, not prespecified acceptance gates or calibrated biological speeds.

The additive areal-metric decomposition attributes 1.47545 of the fine rate to inherited vertices and 0.98634 to newly introduced vertices. Of the total 2.46179, 0.13645 is assigned to interface-rim vertices; the coarse rim contributes 0.07232 of 0.26050. The extra discrete dissipation is therefore not limited to newly introduced or rim vertices. Neighbor-of-rim groups defined by one mesh edge are physically narrower in the refined mesh and should not be compared as matched spatial regions. The detailed [nodal decomposition](../archive/study-launches/2026-11-15-rim-uniform-refinement-v1/post_result_dissipation.json) and [energy traces](../archive/study-launches/2026-11-15-rim-uniform-refinement-v1/post_result_diagnostic.json) are reproducible; interior trace comparisons interpolate fine-mesh energies and are descriptive only. The immediate rate difference shows a sensitivity already present before time stepping, but does not establish its cause. Discrete forces, friction/area weights, geometry at piecewise-planar edges and possible numerical effects require separate investigation. A timestep schedule mismatch also prevents attributing the endpoint discrepancy solely to spatial resolution.

These results block using this fixture as qualified spatially converged mechanics. Two nested meshes and one short interval cannot show a convergence order; framewise collision checks cannot certify the continuous trajectory. Contact loss, reattachment, transport, division and biological calibration remain outside scope. A useful follow-up is to refine time separately on each fixed mesh and examine the discrete force and friction response on analytically smooth surfaces and at piecewise-planar creases before changing the dynamics or combining it with chemistry.

- [Runner](../benchmarks/rim_uniform_refinement.py), [construction tests](../tests/test_rim_uniform_refinement.py), [diagnostic](../benchmarks/rim_uniform_refinement_diagnostic.py), [decomposition](../benchmarks/rim_uniform_refinement_dissipation.py), and [independent reader](../benchmarks/rim_refinement_independent_audit.py).
- Saved trajectories and producer report: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-uniform-refinement-v1/`; producer SHA-256 `8108e45fa65a58cf10d5c3740a36dceff14ec3efea5f090d79638b483b6c5cfd`.
