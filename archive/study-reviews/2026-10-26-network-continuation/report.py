import hashlib
import json
from pathlib import Path

ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/network-continuation')
OUT=Path(__file__).parent
review=json.loads((ROOT/'review/review.json').read_text())
confirmation=json.loads((ROOT/'review/confirmation/review.json').read_text())
assert review['passed'] and confirmation['passed']
science=json.loads((OUT/'science-summary.json').read_text())
families=science['families']
for name in ['review.json','branch-checks.json']:(OUT/name).write_bytes((ROOT/'review'/name).read_bytes())
(OUT/'confirmation-review.json').write_bytes((ROOT/'review/confirmation/review.json').read_bytes())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
table='| History | Basal fold, inherited | Basal fold, exchanged | Coupling fold, inherited | Coupling fold, exchanged |\n| --- | --- | --- | --- | --- |\n'
for h in [1101,1102,1103]:
    vals=[next(r for r in families if r['history']==h and r['branch']=='polarity' and r['slice']==sl and r['start']==start)['folds'][0] for sl in ['basal','withdrawal'] for start in ['untouched','exact']]
    table+=f'| {h} | '+' | '.join(f'{v:.6f}' for v in vals)+' |\n'
step_error=max(r['event_parameter_error'] for r in review['arclength_pairs'])
clock_error=max(r['event_parameter_error'] for r in review['clock_pairs'])
dynamic_error=max(r['solver_log_error'] for r in review['dynamics'])
return_error=max(r['return_log_rms'] for r in confirmation['perturbations'])
pair_error=max(r['endpoint_log_error'] for r in confirmation['pairs'])
text=f'''# Full-network kinetics: finite branch limits and alternative patterns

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

{table}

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
log discrepancy {pair_error:.3g} <0.001). Both signs of the registered 1%
amount-preserving perturbation return on both endpoint graphs: maximum
volume-weighted log RMS return distance {return_error:.3g} <1e-4. Their full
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

- Maximum ODE residual: {review['max_residual']:.3g} <1e-8.
- Maximum independently corrected anchor log discrepancy:
  {review['max_anchor_log_error']:.3g} <1e-5.
- Maximum event-parameter discrepancy on halving the arclength step:
  {step_error:.3g} <1e-4; between source clocks: {clock_error:.3g} <1e-3.
- Full uniform Jacobian agrees with graph-mode dispersion to
  {review['max_uniform_dispersion_error']:.3g} in maximum growth.
- All 72 selected refined-graph integrations agree between Radau/BDF;
  maximum sampled log difference {dynamic_error:.3g} <1e-5. All settle within
  the registered window. Other than the three explicitly confirmed exceptions,
  these integration outcomes are reported on the refined source graphs.
- The targeted confirmation adds three coarse-source withdrawals and twelve
  perturbation paths. It was registered after identifying all three exceptions
  and before running those checks; the original design/results are preserved.

Continuation took {science['production_seconds']:.1f} seconds with four CPU
workers. The separate reconstruction and dynamics audit took
{review['seconds']:.1f} seconds; exception confirmation took
{confirmation['seconds']:.1f} seconds. Source snapshots and compact scientific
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
Raw data: `{ROOT}`.
'''
Path('docs/network_continuation_assessment.md').write_text(text)
assessment=dict(scoped_numerical_acceptance=True,independent_histories=[1101,1102,1103],new_histories=0,
                context_graphs=24,continuation_traces=192,all_tracked_families_have_finite_folds=True,
                full_network_rho_0p01_patterns_supported=True,
                alternative_withdrawal_patterns=[dict(history=r['history'],branch=r['branch']) for r in review['dynamics'] if r['slice']=='withdrawal' and r['outcome']=='pattern'],
                alternative_patterns_confirmed=True,all_attractors_mapped=False,biological_identity_established=False,
                root=str(ROOT),protocol_sha256=sha(ROOT/'protocol.json'),review_path=str(OUT/'review.json'),review_sha256=sha(OUT/'review.json'),
                confirmation_review_path=str(OUT/'confirmation-review.json'),confirmation_review_sha256=sha(OUT/'confirmation-review.json'))
Path('docs/network_continuation_assessment.json').write_text(json.dumps(assessment,indent=2)+'\n')
