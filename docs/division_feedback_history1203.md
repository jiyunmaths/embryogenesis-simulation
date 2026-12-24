# Replication of division-wave feedback withdrawal in history1203

Registered6November2026 before new OFF trajectories. Repeat the
[first-history protocol](division_feedback.md) in the second available
whole-wave developmental background1203. The
[accepted history1202 result](division_feedback_assessment.md) motivates this
replication: its family Moran interaction is+0.07922/+0.07934, above0.01.
Do not tune parameters, schedule, duration or thresholds to reproduce it.

## Question and fixed comparison

Does continued N-dependent tension/adhesion increase division-associated
contact correlation in another independently generated developmental background?
Use the same2x2 comparison: feedback ON/OFF crossed with no further division
or one complete32-to-64 wave. All four arms share history1203's complete
t=16.2 checkpoints from `formation-during-division/sources`, at the two accepted
timesteps0.000234375/0.0001171875. Every cell is intermediate and no furrow is
active at entry. No geometry, chemical or RNG reset is permitted.

Reuse the accepted feedback-ON wave paths from
`whole-generation-formation-h1203-memory-recovery/division` and no-division
paths from `whole-generation-formation-h1203/no_division`, together with all16
reference integrations, by hash. Add four OFF GPU paths and16 independent CPU
references. OFF means only c_gamma0.25→0 and c_A0.35→0 at entry; chi remains
zero. All arms retain the prior development under material feedback. The matched
OFF/no-division arm accounts for a common withdrawal-relaxation component.
This is not a feedback-free zygote experiment or a polarity-necessity test.

The inherited no-division control is cellwise-qualified, whereas its ON wave's
individual-trajectory gate remains failed. Record these separately; do not
transfer either flag to a new OFF path. All accepted aggregate results remain
usable under their existing scopes.

## Unchanged physics, schedule and primary measurement

Retain grid120cubed, extent2.24, the memory-bounded optimized GPU backend,
intracellular regulation, conservative ligand amounts, clearance/uptake split,
capacities, volume laws, polarity dynamics and progressive shape-directed
cleavage. No equation or backend update is introduced. Preserve phase carry,
corrections, complete checkpoint state, native geometry, lineage and RNGs.
No growth or regulatory partition noise is added.

Continue to t=24. Schedule each of the32 five-bit mothers once using the same
address permutation: first due16.5, spacing0.1, seed1203064. Require all32 new
births by20.7, every cell count32–64 visited and no endpoint furrows. No late
extension or replacement of an unfavorable history is permitted. Observe
every0.15, with checkpointing and probes as in the first comparison.

Primary endpoint is Moran's I of log volume-weighted family-mean N at t=24.
Collapse daughters into their32 entry families, sum between-family conductances,
remove within-family edges and exclude the same original sister-family contacts
in all four arms. Calculate

$$
J=(I_{\mathrm{ON,wave}}-I_{\mathrm{ON,no\ division}})
 -(I_{\mathrm{OFF,wave}}-I_{\mathrm{OFF,no\ division}}).
$$

Keep the registered decision: both clocks must have the same sign and both
absolute interactions must exceed max(0.01, five times the larger numerical
uncertainty). Timestep uncertainty is the sum of absolute four-arm I
discrepancies. Solver uncertainty is the largest clock-specific sum of the
four arm-specific maximum online-versus-reference I errors. All four reference
endpoints per arm contribute. Undefined I yields an inconclusive primary
comparison, not a numerical failure or positive result.

A resolved positive J replicates the direction of the1202 contribution in this
background. A resolved negative J indicates a history-dependent reversal.
An unresolved J gives no resolved replication at the declared floor. All are
valid scientific outcomes when numerical gates pass; none triggers retiming,
a parameter sweep or a replacement history. Report individual history values;
two intervention backgrounds do not establish a population rate or interval.

Secondary descriptive outcomes remain profile onset/confirmation at all three
thresholds, endpoint assignments, SD(log N), raw/family contact correlations,
conductance, axis ratio and delayed daughter retention. A higher weighted
correlation can reflect contact weights or concentrations without physical
sorting. It does not establish a new axis or autonomous identity.

## Numerical and execution gates

Before production, check every actual OFF entry: full fingerprints unchanged
except c_gamma/c_A, constant baseline coefficients after withdrawal, exact
checkpoint/restored steps and eight-step agreement with the original force
implementation. Record the coefficient jump. Require the same initial/final
production probes; waves additionally probe active early/middle/late furrows
and counts40/48/56/64. Reuse the existing64-cell capacity qualification.

Preserve all first-history physical, amount/budget, event, positive-state,
online/substep, solver and aggregate/individual-timestep gates. Independent
full-history references use Radau/BDF at rtol1e-12/1e-13, atol=rtol/100,
max_step0.0046875, auditing every native epoch and both sides of each birth.
Stop on a numerical failure and preserve the evidence; numerical acceptance
is separate from the sign or resolution of J.

The audit equations and numerical comparisons are byte-identical to the first
stage. A scoped report writer converts NumPy scalars into JSON-native values,
rejecting unexpected paths and existing reports. This carries forward the
serialization-only repair, before launch, without changing any gate. Failed
checks remain false after serialization. Test this path before preparation.

Run one GPU trajectory at a time on the designated1080Ti and use two
single-thread CPU reference workers, under48GiB/zero-swap limits. Save new data
to `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/whole-generation-feedback-h1203`.
Expected runtime is approximately10–13hours including startup/probe/reference
audits, based on the completed1202 comparison. No additional history or study
is queued automatically.

Code/config: [replication stage](../archive/study-runs/2026-11-06-division-feedback-1203/).
