# Independent amount-reference assessment

The new reference method **passes** all registered combined criteria.
The two prior failed audits remain unchanged. No GPU mechanics was rerun.

| Clock | Preparation | Tolerance | Amount Radau/BDF | Amount/concentration reference | Online half-step/reference | Ligand budget | Result |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- |
| fine | near_uniform | original | 1.80574e-07 | 2.30313e-07 | 4.79242e-06 | 4.45857e-15 | Pass |
| fine | near_uniform | tighter | 3.30836e-08 | 3.3435e-08 | 4.77427e-06 | 8.49317e-15 | Pass |
| fine | patterned | original | 1.29327e-07 | 1.21713e-07 | 6.87745e-06 | 5.18171e-15 | Pass |
| fine | patterned | tighter | 1.20965e-08 | 1.28376e-08 | 6.87802e-06 | 5.863e-15 | Pass |
| refined | near_uniform | original | 3.60711e-07 | 2.96423e-07 | 7.02036e-07 | 4.30523e-15 | Pass |
| refined | near_uniform | tighter | 5.03427e-08 | 6.1229e-08 | 4.39171e-07 | 7.46511e-15 | Pass |
| refined | patterned | original | 1.1561e-07 | 1.14818e-07 | 1.6432e-06 | 5.08684e-15 | Pass |
| refined | patterned | tighter | 2.40181e-08 | 2.45606e-08 | 1.63818e-06 | 6.70108e-15 | Pass |

Maximum new tolerance-refinement discrepancy: 2.65032e-07 (limit 1e-5).
Solver and amount/concentration agreement use 1e-5; online agreement uses 0.001; ligand accounting uses 1e-8.

Scope: one reused history, physical time 258–270, geometry feeding a regulatory circuit without feedback to mechanics.
No new identity, physical transport or developmental-history claim follows.

[Registered method](online_amount_reference.md) · [Complete results](online_amount_reference_assessment.json).
