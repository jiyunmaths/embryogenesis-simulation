# A single tiny input during fresh regulatory development

## Question and fixed scope

The [qualified feedback-off pilot](fresh_regulatory_reference_confirmation_assessment.md)
forms N-high and G-high expression profiles after its 32-cell division cap.
Test whether a **single relative 1e-6 N redistribution at the first division**
changes formation timing, continuous contrast, composition or cell assignments.
Use the same history 1201, both saved developmental clocks and t=0–24. There
is no dose sweep, repeated daughter noise, additional history or horizon extension.

This is chemistry replay on **time-varying native geometry**, not frozen tissue.
The primary branch has cg=ca=chi=0; polarity uses unit chemical drive and division
uses geometry and lineage-keyed timers. N/G/F cannot alter mechanics or the
division schedule in this branch. Its recorded GPU geometry is therefore a
valid prescribed input for this intervention. Reuse every native volume/contact
knot and every division; do not thin snapshots or rerun the GPU. This shortcut
does not apply when chemical feedback to mechanics is enabled.

## Intervention

First perform the ordinary conservative birth map. Let A0 and A1 be the N
amounts of the first daughters, in the registered binary-lineage order 0 and 1.
Set epsilon=1e-6 and delta=epsilon*(A0+A1)/2; add delta to A0 and subtract the
same amount from A1. This is an amount redistribution, not equal concentration
offsets when daughter volumes differ. Leave G, extracellular ligand, cumulative
ligand budgets, geometry and secretion/uptake capacities unchanged. Apply exactly
once, immediately after the first completed division. The zero-input control has
epsilon=0 and is the qualified baseline. Direction is fixed by lineage address,
not by subsequent response.

Record the ordinary birth check separately from the intended impulse, whose
log concentration jump can exceed the ordinary birth-continuity gate. Require
the declared impulse exactly to floating-point precision, positive post-input
amounts, N conservation error <1e-14, and unchanged other components. Reconstruct
the impulse independently in the saved-array audit. Later divisions use only
the original birth law.

## Numerical design and execution

Cross both geometry clocks, zero/tiny input, Radau/BDF, and rtol=1e-12/1e-13
with concentration-scaled atol=1e-14/1e-15. Use the already checked maximum
step 0.0046875 throughout. These are **16 reference records**, of which six
zero-input records are reused by hash and **ten integrations are new**:
eight perturbed paths and two fine-geometry zero-input 1e-13 controls. This
matched numerical design avoids comparing a tiny signal only against a less
accurate baseline. Use four single-thread CPU workers under a user service.

For each clock and input arm, all six native-knot pairwise comparisons across
the four references must be <1e-5 (24 comparisons total). Retain positive finite
states, continuous ligand-budget <1e-8, division-amount <1e-10, ordinary birth
log <1e-7 and event-volume <1e-7 gates. The two new zero controls must also agree
with recorded online chemistry within 0.001. The perturbed paths are deliberately
different and are not tested against unperturbed online chemistry as an accuracy
criterion. Both arms' aggregate clock comparisons retain log-distribution <0.01,
SD(log N) <0.005 and relative whole-amount <0.005 limits; geometry itself is reused.
Keep the existing individual-cell trajectory limitation explicit.

Test the impulse with unequal volumes, reversed array order, zero-input copying,
positivity rejection and a separately expressed concentration/dilution ODE.
Before launch, also verify the first-event impulse and short post-event dynamics
on both real geometries, and check that feedback-off material coefficients are
independent of N. Pin the design, source code, tests, preflight, baseline audit,
reused references and input geometry. Audit all results from saved arrays after
execution even when a numerical gate fails. Preserve all earlier failures.

## Readouts and interpretation rules

Use all 161 common observations and the existing three profile thresholds.
Report sustained coexistence onset/confirmation, final N-high/G-high/intermediate
counts, SD(log N), concentration-distribution distance, and maximum/final
homologous log-concentration differences. List assignment disagreements by
lineage address, separately from aggregate outcomes and inheritance eligibility.

Compute tiny-minus-zero effects within each clock, solver and tolerance. Report
their complete ranges; the primary trajectory is tighter Radau, with the other
three references retained as numerical checks. For continuous SD/distribution
effects, use a 0.01 reporting floor and require the effect to exceed five times
the combined within-clock reference variation and between-clock effect
disagreement. Below-floor results are unresolved at this criterion, not proof
of equivalence. For onset shifts, require solver/tolerance agreement, the same
direction at both clocks, a shift of at least two observation intervals (0.30),
and >5 times between-clock effect disagreement. Missing onset is reported as
such rather than replaced with an invented time. Report all threshold outcomes;
do not select a favorable threshold.

Report categorical and cell-specific changes descriptively unless both clocks
and all reference settings agree on the matched assignment change; even such
agreement is conditional on this one history and fixed seed direction, not
general cell-identity reproducibility. There are no statistical population rates.
The experiment cannot demonstrate autonomy, ligand-free memory, biological
identity, or inheritance without resolved mothers. A tiny-input effect would
show sensitivity, not establish that numerical noise caused the original pattern;
absence of a resolved effect at this input would not prove complete robustness.

Save under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/fresh-regulatory-tiny-input`.
Stop after the independent audit. No mechanical-feedback branch, independent
history, extra perturbation or automatic accuracy escalation is queued.
