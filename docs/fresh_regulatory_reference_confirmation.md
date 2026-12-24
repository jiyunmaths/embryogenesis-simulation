# Bounded finer confirmation of the fresh regulatory reference

The [completed recovery](fresh_regulatory_reference_recovery_assessment.md)
retains nine failed comparisons at the lower reference tolerance on the refined
geometry. Its four references at rtol=1e-12 agree below 1e-5, but this finest-only
subset was not retrospectively accepted. This separate, prospectively fixed test
confirms that level with **four new CPU integrations**:

- History 1201, feedback-off refined geometry, unchanged t=0–24 and 31 birth maps.
- Radau and BDF, each at maximum steps 0.01875 and 0.0046875.
- rtol=1e-13; concentration-scaled atol=1e-15.
- Four workers, one numerical-library thread each; no GPU execution.

Reuse the existing tested independent amount equations and integration worker
without modifying its source. A process-local output-directory adapter writes
only to the new study. No physics, geometry interpolation, initial state,
secretion/uptake law, division map or acceptance threshold changes. Every native
geometry knot remains present. Prior failures and interrupted artifacts remain
unchanged. New data go to
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/fresh-regulatory-reference-confirmation`.

Compare all eight refined-geometry references (four reused at 1e-12, four new at
1e-13) on every native knot: **all 28 pairwise maximum absolute log concentration
differences must be <1e-5**. Keep the individual online/reference <0.001,
continuous-budget <1e-8, event-budget <1e-10, birth-log <1e-7 and event-volume
<1e-7 gates, positive finite states and conservative capacity maps. The fine
geometry's entire passing 1e-11/1e-12 ladder is reused with its raw-file hashes
and saved-array review; it is not selectively narrowed.

Pin the original protocol and prior review, every reused reference, all inputs,
the unchanged worker, adapter, independent saved-array audit, tests and numerical
environment before launch. After integration, automatically run the separate
audit of native-array correspondence, all comparisons, budgets, event maps,
online correspondence and all three profile thresholds, including resolved
maternal profiles at division. Record readout differences rather than concealing
them behind endpoint agreement. Finish with a machine-readable assessment and
stop; no scientific cohort job is automatically queued.

A pass permits a new, explicitly scoped acceptance of **aggregate measurements**
on this one-history, feedback-off timestep pair, combining the independently
reviewed physical/mechanical checks with the qualified chemical references.
It does not retroactively pass either old failed study, certify individual-cell
trajectories, introduce biological identities, establish sorting or provide
inheritance observations where mothers remain intermediate. These qualifications
also require the final audit, not merely successful solver exit codes.

If this bounded confirmation fails, stop automatic tolerance escalation. The
next numerical question is integration across individual geometry intervals,
not a relaxed gate, another automatic tolerance level or a GPU rerun. The
planned tiny-input control and matched mechanical branches remain later tests.
