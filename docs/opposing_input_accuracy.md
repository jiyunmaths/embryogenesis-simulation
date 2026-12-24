# Correct near-zero accuracy before testing withdrawal

This is a numerical correction of [the failed opposing-input assay](opposing_input_control_assessment.md),
not a new chemical intervention. Its [protocol](opposing_input_accuracy_protocol.json)
is fixed before the four new integrations.

The original BDF variants with rtol=1e-10 and atol=1e-12 exceed the existing 1e-5
positive-log path limit when selected ERK decays to about 2.94e-8. The other
variants pass and every variant has the same switching classification. Keep
that failed study immutable. Rerun exactly its bounded/saturated opposing arms,
plus/minus orientations, original-BDF variant: **four new integrations**.

Change only BDF absolute tolerance from 1e-12 to **1e-15**. Relative tolerance
stays 1e-10. Maximum step stays 0.25. Do not change the 1e-8 log-eligibility
floor or the 1e-5 log-error limit. Physical initial states, inherited capacities,
contacts, coefficients, input occupancies, targets, full actual ligand dynamics,
190–280 window, 361 observations and 260–280 classification window remain exact.
No prefix, roots, fits, dose search, additional cells or withdrawal are included.
If this single numerical correction fails, preserve the failure and stop.

The corrected root contains four newly integrated NPZ/JSON pairs and explicit
symbolic links to the 28 immutable prior trajectories. Registration records the
four solver overrides by case key; the original protocol's variant table
continues to describe the reused paths. Consequently the label `BDF_original`
is a source-case key, **not** the effective absolute tolerance of corrected cases.
Always consult `solver_overrides`. Hash and resolve each reused link. No original
case or receipt is replaced. Evaluate all 616 original numerical gates on this
composed dataset, and reconstruct all switching readouts independently from
saved arrays. Report new integrations=4, reused trajectories=28, evaluated=32;
these are not 32 new simulations or new biological replicates.

The independent audit retains the parent's array-reading algorithms and checks
all reported values and gates, plus the four-case numerical change, provenance
and exact unchanged observation semantics. It performs no integrations. Original
BDF cases remain archived for comparison; a successful correction does not
retroactively make their original gate pass.

Passing this gate would qualify only the held-input switching positive control
in this engineered preparation. Reference-relative reversal can overshoot the
opposite native profile, and the imposed input bound is not a calibrated or
proven attainable treatment. There is no evidence here about recovery after
withdrawal, biological lineage, autonomous identity or physical development.
The next scientific experiment, after acceptance, must separately predeclare
matched maintained-input and withdrawn-input branches.

```bash
python -m embryo.opposing_input_accuracy --execute --output /new/immutable/root
```
