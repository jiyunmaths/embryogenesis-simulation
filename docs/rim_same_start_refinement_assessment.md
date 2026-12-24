# Same-start fixed-bond timestep refinement

Three paths from one identical remeshed doublet reached the longer registered
horizon of 0.25 time units. The [protocol](rim_same_start_refinement_protocol.md)
was fixed before execution. An [independent saved-array audit](../archive/study-reviews/2026-11-15-rim-refinement/time-independent-audit.json)
passed all 448 accepted steps, source pins, common clocks, disjoint accepted
steps and pointwise comparisons. This is **temporal qualification on one fixed
mesh**, not general qualification of mechanics. Requested maximum steps 1/256, 1/512 and 1/1024
were actually accepted exactly 64, 128 and 256 times, respectively, with no
overlap between the observed accepted-step sizes. The starting vertices and
face arrays are the same for all three runs; comparison is at exact common
clocks 0, 0.0625, 0.125, 0.1875 and 0.25.

| Measure | Coarse vs. medium | Medium vs. fine | Registered fine comparison limit |
| --- | ---: | ---: | ---: |
| Max vertex displacement / L | 2.7390e-5 | 1.3659e-5 | 0.005 |
| Max absolute contact-area difference / initial area | 6.2368e-4 | 3.1124e-4 | 0.01 |

L is the cube root of mean initial volume. Both discrepancies approximately
halve under refinement at each nonzero common clock, meeting the registered
pointwise ratio gate of 0.8. The three paths also met the per-step energy,
one-percent dissipation-budget, volume, triangle-quality and sampled mesh
checks. Over all paths the lowest triangle quality was 0.1183, maximum
relative volume error was 1.89e-14, and the maximum ratio of budget defect
to its allowed tolerance was 0.510. Physical energy fell by about 0.0388;
the prior positive static remeshing energy jump is separate.

The finest path's interface area decreased from 0.0206334 to 0.0068505.
This occurs under an imposed fixed-bond law: the run does not simulate
detachment or provide evidence that real cells behave this way. Accepted
states were checked for mesh intersections; face sweeps between accepted
states were not. These results concern one fixed mesh and one engineered
doublet; they do not establish spatial convergence, a contact-event law,
transport, division, biological calibration or chemical identity.
The parallel [nested-mesh comparison](rim_uniform_refinement_assessment.md)
failed its endpoint energy-agreement gate, so this temporal screen does not
qualify the mechanics method for integration with chemistry.

The [runner](../benchmarks/rim_same_start_refinement.py) and
[focused tests](../tests/test_rim_same_start_refinement.py) preserve the
registered clocks, pointwise checks and actual step sizes. Saved trajectories
and full per-step records are in
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-same-start-refinement-v1/`.
Result SHA-256 is `e54fff43d3f5f134294d37191d56e5f195b9b1b844a137bbd2ffd57c53a8af87`.
