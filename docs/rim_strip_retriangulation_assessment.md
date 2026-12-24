# Rim-strip retriangulation and short mechanics continuation

The [registered static operation](rim_strip_retriangulation_protocol.md)
replaced the free-surface bands around the rim with coordinated triangle
strips, changing connectivity across original face boundaries. Both stopped
high-tension endpoint meshes passed the declared static checks. Unlike the
[face-preserving subdivision](rim_graded_subdivision_assessment.md) and
[coordinate relocation](rim_relocation_assessment.md), this candidate
improves quality while meeting the chosen bounds on surface change and energy.

| Measure | Declared bound | dt = 0.01 endpoint | dt = 0.02 endpoint |
| --- | ---: | ---: | ---: |
| Minimum quality, before → after | ≥ 0.055 after | 0.0500 → 0.245413 | 0.0500 → 0.245413 |
| Absolute relative energy jump | ≤ 0.0001 | 0.00002879 | 0.00002879 |
| Sampled bidirectional surface distance / L | ≤ 0.005 | 0.0003933 | 0.0003933 |
| Original-vertex displacement / L | ≤ 0.06 | 0.0000601 | 0.0000601 |
| Original-face normal displacement / L | ≤ 0.01 | 0.0000555 | 0.0000555 |

Here L is the cube root of mean cell volume. The two correction steps
restore volume to relative error below 2.13e-16. Both original and new meshes
pass sampled exact-intersection, closed-shell and interface-ownership checks;
the existing mechanics constructor accepts the new topology and all
area-weighted friction coefficients are positive. A separate reader confirms
the saved energy jumps, quality, volumes, ownership and input hashes. The
rigid-motion comparison differs by less than 6e-16 L. The operation inserts
192 vertices per doublet; it does not introduce an open contact or advance
physical time.

The separately registered [short continuation](rim_strip_continuation_protocol.md)
then advanced both remeshed states for 0.125 time units, with every accepted
state saved and audited. Both complete their declared gates. The corresponding
original-mesh controls stop at time zero because their predictor quality fails
the existing guard after all permitted backtracks. The positive energy jump
at the remesh is accounted for separately; it is not dissipation.

| Measure | Remeshed dt = 0.01 parent | Remeshed dt = 0.02 parent |
| --- | ---: | ---: |
| Accepted steps | 18 | 18 |
| Remesh energy jump | +0.00073119 | +0.00073121 |
| Physical energy change during continuation | −0.02464188 | −0.02464101 |
| Minimum / final triangle quality | 0.170352 | 0.170355 |
| Maximum relative volume error | 1.19e-14 | 1.23e-14 |
| Contact area at start → end | 0.02063338 → 0.01212297 | 0.02063362 → 0.01212345 |

The largest final contact-area difference is 4.86e-7. The two saved starting
states already differ and the later accepted timesteps overlap, so this is
not an isolated timestep-convergence comparison. The maximum recorded ratio
of dissipation-budget defect to its allowed tolerance is approximately 0.996;
the gate passes narrowly on one step. Independent saved-data reconstruction
checks all 36 accepted states and both stopped controls, including actual
rational clocks, energy, volume, quality, dissipation and sampled intersections.
The mechanical friction and force laws are the existing solver's equations;
no accuracy claim follows simply from their constructor accepting a mesh.

These results qualify a short **fixed-bond numerical screen only**. The
surface-distance check samples vertices and face centroids, and intersection
checks cover accepted endpoints, not the continuous surface or the sweep
between steps. There is no long-time or spatial convergence study, physical
detachment, gap, reattachment, contact-event law, chemistry, division or
biological calibration. The two paths are closely related timestep variants
of one engineered doublet, not two independent preparations.

- Static [implementation](../benchmarks/rim_strip_retriangulation.py),
  [independent reader](../benchmarks/rim_strip_static_audit.py),
  [tests](../tests/test_rim_strip_retriangulation.py), and
  [static report](../archive/study-launches/2026-11-15-rim-strip-retriangulation-v1/result.json).
- Continuation [implementation](../benchmarks/rim_strip_continuation.py),
  [independent reader](../benchmarks/rim_strip_continuation_audit.py),
  [test](../tests/test_rim_strip_continuation.py) and
  [independent audit](../archive/study-launches/2026-11-15-rim-strip-continuation-v1/independent_audit.json).
- Saved trajectories and result:
  `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-strip-continuation-v1/`.
  Report SHA-256 `41f1606712ee6b9be248603a281b3d039dc40f04ebe9415692463b2c53f4a6a9`;
  independent audit SHA-256 `c4ee0668b8e39c542b82cde73fb751c7798ea86e3fa1d83f882f6a8bd4035dd6`.
