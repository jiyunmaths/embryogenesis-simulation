# Online regulatory chemistry assessment

The bounded integration test **does not pass** all registered numerical gates.
It reuses history 1101 over physical time 258–270, with 16-to-32 cleavage.
There are no new developmental histories and no regulatory feedback to mechanics.
Both original mechanical trajectories reproduce exactly, including their
observations, division audits and complete endpoint fields/corrections/RNGs.

PyTorch float64 amounts and compensated SSP-RK2 updates run alongside the
unchanged optimized CUDA mechanics. Each realized division partitions amounts,
secretion and uptake; the live chemistry uses no future daughter information.
The [registered design](online_regulation.md) fixes the parameters and gates.

| Clock and preparation | Half-step vs native-geometry reference, max log | Full/half step, max log | Independent Radau/BDF max log | N-high/G-high/intermediate | Result |
| --- | ---: | ---: | ---: | ---: | --- |
| fine near_uniform | 3.69274e-05 | 1.37484e-05 | 3.79e-05 | 16/16/0 | **Fail** |
| fine patterned | 6.87647e-06 | 1.21149e-05 | 5.27e-07 | 18/14/0 | Pass |
| refined near_uniform | 8.71473e-05 | 1.02627e-06 | 8.5e-05 | 16/16/0 | **Fail** |
| refined patterned | 1.64074e-06 | 5.23688e-06 | 7.69e-07 | 18/14/0 | Pass |

The same-geometry chemical limit is 0.001. Comparison with the older 0.075
recorded-geometry replay and between mechanical clocks uses 0.01, since those
also include geometric sampling/time differences. The independent reference
solves concentration equations with dilution on the saved native-step geometry;
source/loss budgets and both sides of division are checked separately.
All failures and profile-threshold sensitivity are retained in the JSON.

This test concerns integration accuracy and conditional regulatory profiles.
It does not establish autonomous identity, feedback-driven shape organization,
physical extracellular transport accuracy or development from a zygote under
the regulatory equations. The initial profiles are transplanted into a mature
geometry; E=0.1 V and inherited secretion/uptake remain explicit assumptions.
Do not compare profile retention with the older GM inheritance result as a
matched kinetics experiment: the preparation and follow-up duration differ.

Online mechanics/chemistry elapsed 32.1 minutes; the independent
audit took 0.9 minutes. No feedback experiment was queued.

[Machine-readable assessment](online_regulation_assessment.json) ·
[Independent review](../archive/study-reviews/2026-10-28-online-regulation/review.json).
