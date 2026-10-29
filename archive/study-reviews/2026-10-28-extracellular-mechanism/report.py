"""Summarize independently audited mechanism controls; no new simulations."""
from pathlib import Path
import hashlib,json
from collections import Counter

here=Path(__file__).parent;review=here/'review.json';r=json.loads(review.read_text())
root=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/extracellular-mechanism')
p=json.loads((root/'protocol.json').read_text());s=json.loads((root/'summary.json').read_text())
assert r['all_numerical_gates_passed'] and r['saved_data_consistent']
assert all(q['thresholds_agree_across_repeats'] for q in r['panels'])
sha=lambda f:hashlib.sha256(Path(f).read_bytes()).hexdigest()
rows=[];improve={'restored','partially_improved'}
for h in r['independent_histories']:
 q=[x for x in r['panels'] if x['history']==h and x['arm']=='no_vacant_decay' and x['pair_class']!='mixed']
 k=[x for x in r['panels'] if x['history']==h and x['arm']=='kron_routes' and x['pair_class']!='mixed']
 rows.append(dict(history=h,selected=len(q),deleted_categorical=sum(x['deleted_primary'] in improve for x in q),
   retained_categorical=sum(x['retained_primary'] in improve for x in q),zero_decay_categorical=sum(x['primary'] in improve for x in q),
   kron_categorical=sum(x['primary'] in improve for x in k),deleted_continuous=sum(x['deleted_continuous']['classification']=='closer' for x in q),
   retained_continuous=sum(x['retained_continuous']['classification']=='closer' for x in q),zero_decay_continuous=sum(x['continuous_decision']['classification']=='closer' for x in q),
   kron_continuous=sum(x['continuous_decision']['classification']=='closer' for x in k)))
allclose=max(x['endpoint_log_range'][1] for x in r['storage_comparisons'])
algebra=r['algebra_checks'];peak=max(x['peak_log_range'][1] for x in r['storage_comparisons'])
assessment=dict(scoped_numerical_acceptance=True,accepted_scope='Three existing frozen mature histories; broader transport and fast responses only. All 72 new paired comparisons and three deletion replays pass. One excluded parent early comparison remains excluded.',
  independent_histories=[1101,1102,1103],new_histories=0,tests_passed=61,protocol_sha256=sha(root/'protocol.json'),summary_sha256=sha(root/'summary.json'),
  review_path=str(review.resolve()),review_sha256=sha(review),review_source_sha256=sha(here/'review.py'),
  source_clock_log_max=r['source_clock_log_max'],solver_log_max=r['solver_log_max'],replay_log_max=r['replay_log_max'],
  intervention_amount_error_max=r['intervention_amount_error_max'],new_population_paths=144,new_population_pairs=72,replays=3,solver_integrations=294,
  algebra_checks=len(algebra),algebra_max_error=max(x['full_reduced_max_error'] for x in algebra),
  capacity_removed_fraction_range=[min(x['capacity_removed_fraction'] for x in algebra),max(x['capacity_removed_fraction'] for x in algebra)],
  extra_route_weight_fraction_range=[min(x['extra_route_weight_fraction'] for x in algebra),max(x['extra_route_weight_fraction'] for x in algebra)],
  uniform_attenuation_range=[min(x['uniform_attenuation_range'][0] for x in algebra),max(x['uniform_attenuation_range'][1] for x in algebra)],
  mature_selective=rows,all_arm_categorical=dict(Counter(x['primary'] for x in r['panels'])),
  all_arm_continuous=dict(Counter(x['continuous_decision']['classification'] for x in r['panels'])),
  threshold_sensitive_new_pairs=sum(len(set(x['threshold_outcomes'].values()))>1 for x in r['panels']),
  all_thresholds_agree_across_numeric_repeats=True,same_stationary_endpoints=36,stationary_endpoint_log_max=allclose,
  transient_gene_log_max=peak,cross_model_residual_max=max(x['cross_model_residual_max'] for x in r['storage_comparisons']),
  wall_seconds=s['seconds'],output_bytes=sum(f.stat().st_size for f in root.rglob('*') if f.is_file()))
Path('docs/extracellular_mechanism_assessment.json').write_text(json.dumps(assessment,indent=2)+'\n')
table='\n'.join(f"| {x['history']} | {x['deleted_categorical']} / {x['deleted_continuous']} | {x['retained_categorical']} / {x['retained_continuous']} | {x['zero_decay_categorical']} / {x['zero_decay_continuous']} | {x['kron_categorical']} / {x['kron_continuous']} |" for x in rows)
text=fr'''# What extracellular removal changes: completed mechanism test

**Both clearance and transport routes matter, with different consequences in
different histories.** Removing ligand decay from empty spaces restores the
four selective recoveries in history 1101. In history 1103, the indirect routes
through those spaces suffice to remove the two recoveries seen after deleting
space. A single universal clearance-only explanation is therefore unsupported.

## Scope and numerical acceptance

This [registered study](extracellular_mechanism.md) uses the same three frozen
mature preparations, histories 1101–1103, with broader transport and fast
responses (tau_G=tau_F=0.1). Thirty-six selected removals include high, low and
mixed pairs; each receives two new controls. All **72 paired comparisons**,
144 new population paths and three baseline replays pass. There are **three
existing histories, zero new histories**, not 72 independent biological trials.
The earlier excluded source-clock comparison remains excluded.

The three-worker CPU run completed 294 integrations in **{s['seconds']:.1f} seconds**
and saved {assessment['output_bytes']/1e6:.1f} MB on data4. Sixty-one focused tests pass.
The [separate saved-data audit](../archive/study-reviews/2026-10-28-extracellular-mechanism/review.py)
reconstructs all 147 new paths, amount accounting, matching interventions,
RHS/Jacobians, endpoint stability, categorical outcomes and expression distances.
It uses 576 independent transport linear programs for the continuous metric.
Maximum solver log discrepancy is {r['solver_log_max']:.3g} (limit 1e-5),
source-clock discrepancy {r['source_clock_log_max']:.6g} (limit 0.01), and
replay discrepancy {r['replay_log_max']:.3g}. No horizon, pairing or tolerance changed.
All three threshold-band outcomes and final labels agree across numerical repeats.

## Four comparisons separate the effects

- **D: delete space**, the accepted parent intervention; remove cells, their
  extracellular sites and incident edges.
- **R: retain space**, the accepted reference; remove cells and secretion,
  keeping extracellular routes, capacity, ligand and decay.
- **Z: zero vacant decay**, new; identical to R except that ligand no longer
  decays at the two empty sites. Remaining occupied sites still degrade it.
- **K: reduced routes**, new; identical initial state and capacities to D, with
  indirect connections through empty sites added by exact stationary network
  elimination (Kron reduction).

R versus Z isolates vacant-site degradation. D versus K isolates the additional
routes. Z versus K preserves stationary occupied-cell equations but changes
transient storage in the empty sites. The reduction is exact at steady state;
it is not an exact reduction of finite-time dynamics.

Each entry below is **categorical / continuous improvements out of eight
selected high- or low-profile removals**. Mixed removals are separately included
in the full audit. The fractions describe nested cases, not population rates.
Categorical improvement means restoration or partial improvement of the N-high
fraction relative to the sham counterfactual. Continuous improvement means a
settled joint log-N/log-G distribution closer to the sham than unchanged
survivors would be, by the declared positive margin at all four numerical repeats.

| History | D: delete | R: retain | Z: no vacant decay | K: indirect routes |
| --- | ---: | ---: | ---: | ---: |
{table}

**History 1101:** all four selected G-high removals regain recovery when decay
in the empty compartments is disabled. All four new recoveries also pass the
continuous metric and all three type-threshold bands. The reduced-route model
reaches the same outcomes. Retained decay is therefore sufficient to block these
recoveries in this matched comparison; indirect routes alone do not block them.

**History 1102:** removal [21,27] becomes categorically restored in Z and K,
with improvement under all thresholds. Its deleted-space endpoint already moved
closer in continuous expression but was categorically unresolved. This is an
improvement in categorical resolution, not the first evidence of any continuous
compensation in this history. The other seven selective removals do not recover.

**History 1103:** deleting space produces two recoveries, [15,21] and [21,25].
Neither recovers in Z or K, and their expression distributions move farther
from the sham. D versus K changes only the transport routes, so those routes
are sufficient to remove recovery here. The [21,25] new endpoint is stationary
but unresolved under the primary binary thresholds; it is not a numerical
failure or a continuously improving distribution hidden by the cutoff.

Across all 36 removals, including mixed pairs, each new arm has five continuous
improvements and 31 movements farther from the sham. There are
{assessment['threshold_sensitive_new_pairs']} threshold-sensitive new paired classifications.
All continuous endpoints are settled. The ten new categorical restorations
(five in each arm) are also continuous improvements. Preserved composition
counts can still accompany expression moving farther away.

## What the equations establish

For fixed secretion, eliminating vacant extracellular variables from the
linear amount balance gives an exact operator on living-cell sites. With zero
vacant decay, this is a conservative Laplacian with added indirect routes. With
vacant decay, the stationary signal response decreases entrywise: a positive
source supplies less ligand to every receiving cell than on the same network
without vacant decay. The reduction with decay changes both effective routes
and loss; its difference is not merely a diagonal sink.

The inequality follows directly from the resolvent identity. Let H_0 be the
full amount operator without vacant decay, B=M_E C the source injection, and
Q the diagonal matrix containing the vacant capacities (zero on occupied sites).
Then H_1=H_0+Q and

$$
F_1-F_0=-H_1^{{-1}}QH_0^{{-1}}BN\leq 0.
$$

Both inverses are entrywise nonnegative for this connected diffusion network
with positive loss on occupied sites; Q, B and N are nonnegative. This proves
the fixed-secretion comparison without fitting the nonlinear outcomes.

The audit checks both source clocks in all 276 previously qualified removal
contexts: **552 matrix checks**, many sharing the same geometry. Full and reduced
stationary responses agree to maximum absolute error
{assessment['algebra_max_error']:.3g}. The removed sites contain 12.42–12.59% of
extracellular capacity. Preserving their indirect routes adds 6.23–13.16% to the
total conductance among surviving sites, relative to deleting the sites. Under
unit secretion by each survivor, retained decay lowers stationary received
signal by 0.53–21.63% across sites in these local and extended preparations.
These are mathematical checks and model effect sizes, not measured embryo values.

The signal inequality holds at **fixed N**, not for the final self-consistent
nonlinear circuit. Feedback can change secretion and select different states.
That is why the nonlinear controls, rather than the inequality alone, are
needed to explain the different history-level outcomes.

## Storage changes transients but not the reached endpoints here

Z and K reach the same occupied-cell N/G endpoints in **all 36 tested contexts**;
maximum endpoint gene-log difference is {allclose:.3g}. Their transient gene-log
difference reaches {peak:.5f}. Every endpoint is locally stable in its own full
system. Substituting the full zero-decay endpoints into the reduced equations
gives maximum residual {assessment['cross_model_residual_max']:.3g}.

Thus finite vacant-site storage does not change the attained endpoint in this
mature fast-response sample. This does not prove equal basins or identical
transients, and does not override the earlier slow-signal, early-stage finding
that initial ligand can select different endpoints.

## Interpretation and next decision

The supported claim is **context-dependent collective regulation whose outcome
depends on where ligand is transported and removed**. It is stronger than simply
noting sensitivity to the ablation convention, but it is not autonomous cellular
memory or validated embryonic identity. These frozen N/G/F comparisons remain
separate from the live developing GM model.

Before moving this circuit into development, explicitly distinguish extracellular
ligand degradation from cell-associated uptake. Empty spaces can retain the former;
removing cells should remove the latter. The current dimensionless decay combines
them, so neither d_v=0 nor d_v=1 is established as biological truth. Define that
physical interpretation and how extracellular capacities/routes change during
movement and division; preserve both limiting conventions as structural
uncertainty until calibrated. No larger memory grid or longer horizon is justified
by these completed controls alone.

Provenance and all nested outcomes are in the [machine-readable assessment](extracellular_mechanism_assessment.json)
and [audit](../archive/study-reviews/2026-10-28-extracellular-mechanism/review.json).
'''
Path('docs/extracellular_mechanism_assessment.md').write_text(text)
launch=dict(root=str(root),protocol_sha256=sha(root/'protocol.json'),registered_utc=p['created_utc'],workers=3,
            completed=True,wall_seconds=s['seconds'],backend='CPU Radau/BDF, BLAS threads=1',assessment='docs/extracellular_mechanism_assessment.json')
Path('docs/extracellular_mechanism_launch.json').write_text(json.dumps(launch,indent=2)+'\n')
print(json.dumps(assessment,indent=2))
