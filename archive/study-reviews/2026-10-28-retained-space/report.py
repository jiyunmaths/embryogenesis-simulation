"""Build history-level reporting from the separately audited saved data."""
from collections import Counter
import hashlib,json
from pathlib import Path

folder=Path(__file__).parent;review_path=folder/'review.json';r=json.loads(review_path.read_text())
root=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/retained-extracellular-space')
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert r['saved_data_consistent'] and r['all_numerical_gates_passed']
assert r['summary_sha256']==sha(root/'summary.json')
p=json.loads((root/'protocol.json').read_text());summary=json.loads((root/'summary.json').read_text())
improved={'restored','partially_improved'};panels=[]
for family in summary['results']:
    key=family['key']
    for stage in ['early','mature']:
        old=[q for q in r['parent_panels'] if q['key']==key and q['stage']==stage and q['operation']=='remove' and q['pair_class'] in ['high','low'] and q['numerical_gate']['passed']]
        row=dict(key=key,history=family['history'],mode=family['mode'],overrides=family['overrides'],stage=stage,n=len(old),
                 deleted_categorical=sum(q['primary_outcome'] in improved for q in old),
                 deleted_continuous=sum(q['continuous_decision']['classification']=='closer' for q in old))
        for arm in ['retained','cleared']:
            new=[q for q in r['new_panels'] if q['key']==key and q['stage']==stage and q['arm']==arm and q['pair_class'] in ['high','low']]
            assert len(new)==len(old) and all(q['qualified'] for q in new)
            row[arm+'_categorical']=sum(q['primary'] in improved for q in new)
            row[arm+'_continuous']=sum(q['continuous_decision']['classification']=='closer' for q in new)
            row[arm+'_all_threshold_improvements']=sum(all(o in improved for o in q['threshold_outcomes'].values()) for q in new)
        panels.append(row)
parent_counts=Counter((q['primary_outcome'],q['continuous_decision']['classification']) for q in r['parent_panels'])
new_counts=Counter((q['primary'],q['continuous_decision']['classification']) for q in r['new_panels'])
different=[q for q in r['arm_differences'] if q['distinct_settled_endpoints']]
same=[q for q in r['arm_differences'] if not q['distinct_settled_endpoints']]
assert all(q['qualified'] and q['stationary'] for q in r['arm_differences'])
assert all(q['stage']=='early' for q in different)
assert all(next(j for j in p['jobs'] if j['key']==q['key'])['overrides']['tau_f']==1 for q in different)
data=dict(scoped_numerical_acceptance=True,all_new_simulation_gates_passed=True,
          accepted_scope='All 1,104 new paths (552 paired comparisons) and thirteen deletion replays; continuous retrospective analysis retains the original one-of-580 exclusion.',
          independent_histories=[1101,1102,1103],new_histories=0,tests_passed=53,
          protocol_sha256=r['protocol_sha256'],summary_sha256=r['summary_sha256'],review_path=str(review_path.resolve()),review_sha256=sha(review_path),
          matched_removals=276,new_population_paths=1104,new_population_pairs=552,replay_paths=13,solver_integrations=2234,
          solver_log_max=r['solver_log_max'],source_clock_log_max=r['source_clock_log_max'],replay_log_max=r['replay_log_max'],
          intervention_amount_error_max=r['intervention_amount_error_max'],transport_linear_programs=r['transport_linear_programs'],
          parent_exclusions=p['inherited_exclusions'],selective_removal_panels=panels,
          parent_categorical_continuous=[dict(categorical=a,continuous=b,count=n) for (a,b),n in sorted(parent_counts.items())],
          new_categorical_continuous=[dict(categorical=a,continuous=b,count=n) for (a,b),n in sorted(new_counts.items())],
          distinct_retained_cleared_endpoints=different,
          same_endpoint_count=len(same),same_endpoint_log_max=max(q['endpoint_log_range'][1] for q in same),
          new_threshold_sensitive_cases=sum(len(set(q['threshold_outcomes'].values()))>1 for q in r['new_panels']),
          wall_seconds=json.loads((root/'status.json').read_text())['seconds'],
          output_bytes=sum(f.stat().st_size for f in root.rglob('*') if f.is_file()))
Path('docs/retained_space_assessment.json').write_text(json.dumps(data,indent=2)+'\n')

lines=['# Retained extracellular space: assessment','',
'**The earlier mature recovery under broader transport depends on deleting extracellular compartments together with cells.** When the space remains, that recovery disappears in the matched tests. Some early recovery survives, but its occurrence depends on timing and history. Continuous expression measurements expose additional limits of a two-profile count.','',
'[Prospective design](retained_space.md) · [Machine-readable assessment](retained_space_assessment.json) · [Separate saved-data audit](../archive/study-reviews/2026-10-28-retained-space/review.json)','',
'## Numerical scope','',
'All **552 new paired comparisons** pass, covering 276 matched removals with retained and initially cleared space. Thirteen no-vacancy replays also pass. These are nested interventions on three reused histories, not new embryos. The one failed parent comparison—history 1101, extended transport, slow regulator, early removal [18,21]—remains excluded. The eleven parent preparations without eligible stages remain absent.','',
f"Fifty-three focused tests pass. The six-worker run took {data['wall_seconds']:.1f} seconds, used no GPU, and saved {data['output_bytes']/1e6:.1f} MB on data4. It completed 2,234 solver integrations. The separate audit checks all 1,117 new saved paths, both solvers, source clocks, Jacobians, original cell mapping, secretion removal, capacity and ligand accounting, categorical outcomes and continuous measurements. It independently solves {r['transport_linear_programs']:,} transport linear programs to check the expression distances.",'',
f"Maximum solver log discrepancy: **{r['solver_log_max']:.3g}** (limit 1e-5); source-clock discrepancy: **{r['source_clock_log_max']:.6f}** (limit 0.01); replay discrepancy: **{r['replay_log_max']:.3g}** (limit 1e-5). Maximum intervention amount-accounting error is {r['intervention_amount_error_max']:.3g}. No simulation tolerance, stage, horizon or coefficient was changed. The [audit precision note](../archive/study-reviews/2026-10-28-retained-space/audit_precision_note.md) records tightening the independent linear program after its default precision failed the unchanged comparison assertion.",'',
'## Matched removal results','',
'D = delete cell and extracellular compartment; R = retain the space and its ligand; C = retain space but initially clear ligand at the removed sites. All cases stop secretion by removed cells. The extracellular graph, capacities and subsequent equations are identical between R and C.','',
'The table includes **selective removals only**, so its denominators differ from the parent tables that also included additions. “Categorical improvement” is restoration or partial improvement relative to the sham counterfactual. “Continuous improvement” means a settled expression distribution is closer to its full sham than the surviving-cell counterfactual, with a positive reduction at all four solver/source-clock evaluations above the declared 1e-4 guard. No gene-expression type threshold enters the latter metric. Neither count is a population success rate.','',
'### Early, broader transport','',
'| History | Timing | Selected removals | Categorical D / R / C | Continuous D / R / C |',
'| --- | --- | ---: | --- | --- |']
names=[('fast','Fast responses'),('slow_regulator','Slow G'),('slow_signal','Slow F'),('both_slow','Both slow')]
for h in [1101,1102,1103]:
    for variant,label in names:
        q=next(q for q in panels if q['key']==f'h{h}_extended_{variant}' and q['stage']=='early')
        categorical=' / '.join(str(q[a+'_categorical']) for a in ['deleted','retained','cleared'])
        continuous=' / '.join(str(q[a+'_continuous']) for a in ['deleted','retained','cleared'])
        lines.append(f"| {h} | {label} | {q['n']} | {categorical} | {continuous} |")
lines += ['',
'The previous all-timing early-regulation observation does not generalize to retained space. Some early cases still improve, including with both responses slow in histories 1101 and 1102, but entire selected panels now show no improvement. In history 1102 with slow signal, the primary fraction improves partially in one removal while the full expression distribution moves farther from its sham. A better high/low count alone is insufficient evidence of broader recovery.','',
'### Mature, broader transport','',
'At each of the four timing settings, history 1101 changes from **4/8 categorical improvements with deleted space to 0/8 with retained space**, and history 1103 from **2/8 to 0/8**. History 1102 stays at 0/8. Clearing the residual ligand does not restore any of these mature recoveries. No broader-transport mature removal—selective or mixed—moves the continuous expression distribution closer under either retained-space arm.','',
'The weaker-transport history-1103/slow-signal preparation is an explicit exception: removal [19,30] produces one mature improvement out of eight selective removals in both retained and cleared arms, supported by the continuous metric. Its stricter 0.15/0.85 categorical score is unresolved, so it should not be presented as threshold-independent binary restoration. This preparation was already separately eligible; no extra stage or horizon was selected.','',
'## What the continuous measurements add','',
'In the 579 numerically qualified parent pairs, 96 move closer to the sham expression distribution, 456 move farther, 26 shams are unchanged within the guard, and one remains unsettled. All 88 categorical restorations move closer, but **six of seven qualified partial categorical improvements move farther**. Seven of the 42 categorically unresolved cases nevertheless show a settled continuous improvement. Thus incomplete assignment to N-high/G-high is not automatically lack of an interpretable response.','',
'In the new retained-space arms, 21 of 552 nested comparisons move closer and 531 farther; all meet the continuous settling requirements. The 21 categorical restorations are the 21 continuous improvements. Two partial categorical improvements move farther. The 314 cases with unchanged composition error and 150 cases preserving the closest attainable composition nevertheless move farther in expression space. “Unchanged” is a statement about the count/error, not unchanged cells or an invariant profile distribution.','',
'There are 38 threshold-sensitive new categorical outcomes, including the two weak-transport restorations noted above. The continuous result avoids high/low cutoffs but still depends on a declared measurement: equal-cell-weight Wasserstein distance in equally weighted log-N/log-G coordinates. Marginal distances and cell-matched RMS responses are retained in the machine-readable audit. Closer distribution is not identity, restored cell number, biological function or an experimentally calibrated effect size.','',
'## Residual ligand can select a different endpoint','',
'Retained and initially cleared space converge to different locally stable endpoints in **eight selected early contexts**: two nested in history 1101 and six in history 1102; none in history 1103. All eight use the slower signal response. The other 268 comparisons agree at the endpoint to maximum gene-log discrepancy 1.62e-11, despite possible transient differences. The smallest maximum gene-log difference among the eight distinct outcomes is approximately 4.97 across the numerical repeats.','',
'Because the post-removal equations and extracellular graph are identical in these two arms, the initial ligand can change which locally stable endpoint is reached. This supports basin selection within the frozen model. It does not establish irreversible commitment, autonomous memory, the frequency of such events in embryos, or a complete map of attractors. Signal clearing can help or impair recovery in different contexts; it is not a generally beneficial intervention.','',
'## Interpretation and next decision','',
'Deleting compartments changes exchange paths and removes ligand-degrading capacity as well as removing cells. Retaining these spaces changes the environment in which the same regulatory circuit acts. The matched comparisons therefore identify a dependence on the extracellular-removal convention, not a universal intrinsic population-regulation mechanism. They do not yet separate the contribution of altered exchange routes from that of retained degradation capacity.','',
'Both removal conventions are abstract frozen approximations. Retaining space does not prove biological realism: actual extracellular volume, clearance, flow and wound closure can change after ablation. The correct conclusion is conditional collective regulation and context-sensitive expression, not that one proxy has validated embryonic cell identities.','',
'Before adding the new circuit to moving 3D development, use the linear extracellular balance to separate exchange-route changes from loss of degrading capacity, then decide how extracellular space should change during cell removal and division. Prefer this bounded mechanistic/theoretical check to another long memory or parameter grid. Retain continuous profiles alongside the categorical observations.','',
f"Protocol SHA256: `{r['protocol_sha256']}`.",
f"Summary SHA256: `{r['summary_sha256']}`.",'']
Path('docs/retained_space_assessment.md').write_text('\n'.join(lines))
launch=Path('docs/retained_space_launch.json');meta=json.loads(launch.read_text())
meta.update(status='complete_reviewed',scoped_numerical_acceptance=True,wall_seconds=data['wall_seconds'],assessment='docs/retained_space_assessment.json',active_jobs=0)
launch.write_text(json.dumps(meta,indent=2)+'\n')
print(json.dumps({k:data[k] for k in ['scoped_numerical_acceptance','matched_removals','new_population_paths','new_population_pairs','solver_integrations','wall_seconds','output_bytes']},indent=2))
