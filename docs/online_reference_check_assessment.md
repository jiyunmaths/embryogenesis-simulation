# Native-geometry reference assessment

The separately registered reference check **fails** its gates.
The original failed audit is retained unchanged. No GPU trajectories were rerun.

| Clock | Preparation | Tolerance | Radau/BDF, all native boundaries | Max online half-step error | Max ligand budget residual | Result |
| --- | --- | --- | ---: | ---: | ---: | --- |
| fine | near_uniform | original | 1.61596e-05 | 1.69505e-05 | 4.07603e-12 | Fail |
| fine | near_uniform | tighter | 1.76579e-06 | 4.77905e-06 | 4.20575e-13 | Pass |
| fine | patterned | original | 9.49499e-07 | 6.87986e-06 | 2.29468e-12 | Pass |
| fine | patterned | tighter | 9.38288e-08 | 6.87735e-06 | 1.71826e-13 | Pass |
| refined | near_uniform | original | 3.25922e-05 | 3.27861e-05 | 1.04064e-11 | Fail |
| refined | near_uniform | tighter | 3.31533e-06 | 3.53358e-06 | 1.06998e-12 | Pass |
| refined | patterned | original | 1.63586e-06 | 1.63837e-06 | 5.79316e-12 | Pass |
| refined | patterned | tighter | 1.93169e-07 | 1.63753e-06 | 2.95177e-13 | Pass |

Maximum tolerance-refinement discrepancy: 2.92768e-05, against 1e-5.
Each solver-agreement gate also uses 1e-5; online agreement uses 0.001 and ligand accounting 1e-8.

This checks one reused history over physical time 258–270, with geometry feeding the regulatory circuit.
It does not test regulatory feedback to mechanics, new zygotes, physical transport accuracy or autonomous identity.

[Registered check](online_reference_check.md) · [Complete results](online_reference_check_assessment.json).
