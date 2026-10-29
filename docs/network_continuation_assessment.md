# Full-network kinetics: finite branch limits and alternative patterns

**Finite stability limits persist when all 16 cells evolve, but loss of an
inherited or exchanged branch does not always erase chemical organization.**
The registered continuation study and its separate numerical audit pass.
All three alternative weak-coupling patterns also pass the documented
source-clock/perturbation confirmation.

This is frozen chemistry on **three existing histories (1101–1103)**, not new
development or a population estimate. Four mechanical endpoint contexts and
two chemical starting families are nested within each history. There are 192
continuation traces: 24 graphs including both source clocks, two families,
two parameter slices and two arclength resolutions. Every chemical variable
is free; neighbors are not reservoirs. No GPU or moving mechanics is used.

## What the full network supports

At full coupling and basal production rho=0.01, all 24 refined inherited/exchanged
starts settle to stable patterns across all twelve refined endpoint contexts.
Near-uniform starts return to the **new** uniform equilibrium on ten of those
graphs; they form patterns on history 1103 feedback-off and tension/adhesion
graphs. Thus uniform/patterned coexistence survives positive basal production,
including both polarity-associated contexts in all three histories. Numerical
repeats and two starting families do not enlarge the history count.

Increasing basal production eventually terminates each tracked patterned
branch in a resolved fold. Across the twelve refined graphs and two families,
folds span rho=0.017440–0.085107. At fixed rho=0.001, reducing global coupling
also produces a fold on every tracked family, spanning s=0.012904–0.200715.
All folds have a simple zero eigenvalue, nonzero transversality/curvature, and
stable/unstable branch portions. No Hopf crossing was detected on these segments;
this does not exclude other branches, bifurcations or time-dependent attractors.

For the polarity-context endpoints specifically:

| History | Basal fold, inherited | Basal fold, exchanged | Coupling fold, inherited | Coupling fold, exchanged |
| --- | --- | --- | --- | --- |
| 1101 | 0.060055 | 0.036085 | 0.018334 | 0.035890 |
| 1102 | 0.061016 | 0.017440 | 0.018139 | 0.200715 |
| 1103 | 0.075174 | 0.025983 | 0.014209 | 0.157626 |


These are family-specific thresholds. Their differences show why a single
high/low label or one selected target cannot describe the network's stability.

![Full-network branches](../archive/study-reviews/2026-10-26-network-continuation/full-network-branches.png)

## Branch loss can lead to reorganization

The dynamics screen drops coupling to s=0.01 at rho=0.001, beyond every tracked
fold, and integrates for 960 units. All twelve inherited-pattern starts return
to uniform. Nine of twelve exchanged-pattern starts do likewise. The other
three settle to different stable patterns:

| History | Inherited mechanical context | Final log-activator SD |
| --- | --- | --- |
| 1102 | Feedback off | 1.481640 |
| 1103 | Feedback off | 1.483664 |
| 1103 | Tension + adhesion | 1.481348 |

All twelve near-uniform controls remain uniform. These alternative patterns
therefore coexist locally with uniform chemistry in three contexts within
**two histories**. They are not preservation of the continued original branch,
which ends above s=0.01. The result is coupled-network reorganization, not proof
of autonomous memory, unchanged cell roles or identity inheritance.

All three exceptions reproduce on the other source clock (maximum endpoint
log discrepancy 3.04e-06 <0.001). Both signs of the registered 1%
amount-preserving perturbation return on both endpoint graphs: maximum
volume-weighted log RMS return distance 2.22e-16 <1e-4. Their full
chemical Jacobians are stable. These are sampled local basin checks, not basin
volumes or exhaustive attraction proofs.

![Selected dynamic outcomes](../archive/study-reviews/2026-10-26-network-continuation/full-network-outcomes.png)

## What theory adds

An [analytical weak-coupling bound](network_weak_coupling.md) establishes that,
for a fixed finite graph and fixed positive rho, there is a sufficiently small
positive coupling interval with **only the positive uniform steady state**.
The proof bounds all steady concentrations away from zero, then uses the
unique nondegenerate uncoupled equilibrium and the implicit function theorem.
For beta=2 that uniform state is also locally stable at sufficiently weak
coupling. The argument gives no numerical threshold and does not exclude
oscillatory attractors. It is not uniform over increasing cell number or
changing geometry. The rho=0 singular boundary is precisely where its positive
compactness argument fails.

Thus the alternative patterns at s=0.01 do not rescue an arbitrary-weak-supply
claim: they demonstrate that **the first observed branch fold is not a global
pattern-loss threshold**. Full-network continuation is needed to distinguish
these statements, while the bound resolves the limiting steady-state question
without another ever-finer withdrawal grid.

## Numerical evidence and scope

Sixteen software tests cover a known positive-state fold, physical and scaled
Jacobians, new uniform equilibria, dispersion spectra and the existing frozen
assay framework. Every continuation has positive finite retained states, returns
to a physical parameter boundary after its fold, and passes reconstruction.
Rejected Newton trial steps produced overflow warnings in the norm calculation;
no nonfinite trial is retained or used as a scientific endpoint.

- Maximum ODE residual: 4.85e-11 <1e-8.
- Maximum independently corrected anchor log discrepancy:
  2.7e-10 <1e-5.
- Maximum event-parameter discrepancy on halving the arclength step:
  5.78e-13 <1e-4; between source clocks: 3.47e-07 <1e-3.
- Full uniform Jacobian agrees with graph-mode dispersion to
  8.66e-15 in maximum growth.
- All 72 selected refined-graph integrations agree between Radau/BDF;
  maximum sampled log difference 1.55e-07 <1e-5. All settle within
  the registered window. Other than the three explicitly confirmed exceptions,
  these integration outcomes are reported on the refined source graphs.
- The targeted confirmation adds three coarse-source withdrawals and twelve
  perturbation paths. It was registered after identifying all three exceptions
  and before running those checks; the original design/results are preserved.

Continuation took 42.7 seconds with four CPU
workers. The separate reconstruction and dynamics audit took
170.4 seconds; exception confirmation took
23.5 seconds. Source snapshots and compact scientific
arrays are on data4. Original fixed-neighbor evidence remains valid for its own
equations and preparation; the live GPU equations are unchanged.

The study does not map all attractors, all basins, saturation, moving stability,
growth/division inheritance, biological cell types or larger populations. It
supports conditional chemical organization with family-dependent robustness
and possible network reorganization.

## Decision

Do not extend this memory/withdrawal grid now. Next analyze **which existing
developmental attributes predict later chemical roles**, using measurements
before onset and history-level validation. Then address transport interpretation,
mechanically generated sorting/axes, post-pattern division and a larger cohort
as specified in the [research plan](plan.md).

Evidence: [design](network_continuation.md), [configuration](network_continuation_config.json),
[main audit](../archive/study-reviews/2026-10-26-network-continuation/review.json),
[exception-confirmation design](network_continuation_confirmation.md),
[confirmation audit](../archive/study-reviews/2026-10-26-network-continuation/confirmation-review.json).
Raw data: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/network-continuation`.
