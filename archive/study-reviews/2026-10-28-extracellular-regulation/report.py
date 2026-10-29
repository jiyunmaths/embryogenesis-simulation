"""Summarize audited, threshold-qualified outcomes without treating cells as replicates."""
from collections import Counter
import hashlib
import json
from pathlib import Path

root=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/extracellular-regulation')
audit_path=Path(__file__).with_name('review.json')
audit=json.loads(audit_path.read_text())
summary=json.loads((root/'summary.json').read_text())
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert audit['saved_data_consistent'] and audit['summary_sha256']==sha(root/'summary.json')
improved={'restored','partially_improved'};primary='0.2:0.8'
panels=[];excluded=[];unresolved_reasons=Counter()
for family in summary['results']:
    for record in family['cases']:
        if record['clock']!='fine':continue
        if not record['numerical_gate']['passed']:
            excluded.append(dict(key=family['key'],stage=record['stage'],case=record['case'],
                operation=record['operation'],selected=record['selected'],gate=record['numerical_gate']))
        o=record['outcomes']['Radau'][primary];ep=record['endpoints']['Radau']
        if o['classification']=='unresolved':
            reason='stationary_intermediate_profile' if ep['residual']<1e-6 and ep['growth']<-1e-8 and o['final_intermediate'] else 'not_stationary'
            unresolved_reasons[reason]+=1
    for stage in ['early','mature']:
        info=family['stages'][stage]
        if not info['eligible']:continue
        all_rows=[q for q in family['cases'] if q['clock']=='fine' and q['stage']==stage and q['pair_class'] in ['high','low']]
        rows=[q for q in all_rows if q['numerical_gate']['passed']]
        good=[q for q in rows if q['outcomes']['Radau'][primary]['classification'] in improved]
        robust=[q for q in good if all(o['classification'] in improved for o in q['outcomes']['Radau'].values())]
        panels.append(dict(key=family['key'],history=family['history'],mode=family['mode'],overrides=family['overrides'],stage=stage,
            stage_time=info['time'],progenitors=info['progenitors'],qualified_selective=len(rows),excluded=len(all_rows)-len(rows),
            improved=len(good),improved_at_all_thresholds=len(robust),
            classifications=dict(Counter(q['outcomes']['Radau'][primary]['classification'] for q in rows)),
            improvement_operations=dict(Counter(q['operation']+'_'+q['pair_class'] for q in good)),
            original_progenitor_changes=sum(q['outcomes']['Radau'][primary]['original_progenitors_changed_vs_sham'] for q in good),
            other_original_changes=sum(q['outcomes']['Radau'][primary]['other_originals_changed_vs_sham'] for q in good),
            added_changes=sum(q['outcomes']['Radau'][primary]['added_changed_vs_sham'] for q in good)))

population_pairs=sum(len(f['cases']) for f in summary['results'])//2
duplicates=sum(q['operation']=='sham' for f in summary['results'] for q in f['cases'])
result=dict(scoped_numerical_acceptance=False,partial_scoped_acceptance=True,all_study_gates_passed=False,
    accepted_scope='All formation/autocrine/sham comparisons and 579/580 population pairs; one source-clock trajectory excluded. Stage ineligibility and threshold-dependent or intermediate profiles remain explicit.',
    independent_histories=[1101,1102,1103],new_histories=0,
    protocol_sha256=audit['protocol_sha256'],summary_sha256=audit['summary_sha256'],
    review_path=str(audit_path.resolve()),review_sha256=sha(audit_path),
    tests_passed=40,families=24,families_passing_all_numerical_gates=sum(f['passed'] for f in summary['results']),
    population_pairs=population_pairs,qualified_population_pairs=population_pairs-len(excluded),excluded_population_pairs=excluded,
    saved_paths=audit['checked_saved_paths'],solver_integrations=2*(audit['checked_saved_paths']-duplicates),
    solver_log_max=audit['solver_log_max'],source_clock_log_max=audit['source_clock_log_max'],
    amount_accounting_absolute_max=audit['amount_accounting_absolute_max'],
    unresolved_primary_cases=dict(unresolved_reasons),threshold_sensitive_primary_case_count=audit['threshold_classification_disagreements'],
    wall_seconds=json.loads((root/'status.json').read_text())['seconds'],
    output_bytes=sum(p.stat().st_size for p in root.rglob('*') if p.is_file()),
    selective_panels=panels,formation=audit['formation'],stage_eligibility=audit['stages'])
Path('docs/extracellular_regulation_assessment.json').write_text(json.dumps(result,indent=2)+'\n')

lines=['# Finite extracellular signaling: assessment','',
'**Some early population regulation survives explicit conservative signaling and slower response times, but it is conditional on transport and preparation.** This is a result on three reused frozen geometries, not new embryos or an established identity mechanism.','',
'The study has **partial scoped numerical acceptance**: 579/580 population pairs pass; one trajectory comparison remains excluded. All formation, autocrine and matched-sham numerical comparisons pass. Stage eligibility and scientific interpretation are separate from numerical agreement.','',
'[Prospective protocol](extracellular_regulation.md) · [Machine-readable assessment](extracellular_regulation_assessment.json) · [Separate saved-data audit](../archive/study-reviews/2026-10-28-extracellular-regulation/review.json)','',
'## What changed','',
'The N/G regulatory equations, observation thresholds and intervention rules are retained. The signal now occupies finite extracellular compartments with production, decay and conservative exchange. The exchange operator is volume weighted. Two fixed transport ranges and four regulator/signal timescale pairs are tested. The stationary signal kernel is unchanged by the timing perturbations. The live GPU model is unchanged.','',
'## Broader transport: recovery by history','',
'Each entry is **improved / numerically qualified selective interventions**, followed by the number of improvements supported at **all three threshold choices** in parentheses. Improvement combines restoration and partial improvement relative to the matched-sham counterfactual. Denominators include scientifically unresolved primary outcomes; the one numerical exclusion is removed. These are nested interventions, not independent embryos or recovery probabilities.','']
variants=['fast','slow_regulator','slow_signal','both_slow']
for stage in ['early','mature']:
    lines += ['### '+stage.capitalize(),'','| History | Fast G, fast F | Slow G | Slow F | Both slow |','| --- | --- | --- | --- | --- |']
    for h in [1101,1102,1103]:
        cells=[]
        for variant in variants:
            q=next(x for x in panels if x['key']==f'h{h}_extended_{variant}' and x['stage']==stage)
            cells.append(f"{q['improved']}/{q['qualified_selective']} ({q['improved_at_all_thresholds']})"+(' †' if q['excluded'] else ''))
        lines.append('| '+str(h)+' | '+' | '.join(cells)+' |')
    lines.append('')
lines += [
'† History 1101, slow-G early removal of cells [18,21], is excluded: maximum source-clock log discrepancy **0.018264 > 0.01**, despite agreeing final labels and primary outcome. No gate was relaxed and no horizon extended.','',
'Some early improvement survives every timing setting in every history, including the stricter and looser expression thresholds. The original fast-response assumption is therefore unnecessary for this bounded qualitative observation. Recovery counts still change with timing. Stage times and eligible cell pairs also change under the registered selection rule, so these panels are not identical-cell intervention comparisons.','',
'Early recovery is not exclusively mediated by progenitor-like cells: some successful cases also change already classified original cells. Added cells do not change their sham-predicted roles in the improved selective cases. With broader transport, mature recovery occurs after selected G-high removals in histories 1101 and 1103, and is absent among the tested selective interventions in history 1102. Only one of the four primary mature improvements in history 1101 survives all threshold choices; both in history 1103 do. A general claim that regulation disappears after maturation is unsupported.','',
'## Weaker transport and unresolved profiles','',
'All 24 preparations have positive uniform-state growth modes and develop heterogeneous expression over the fixed 120-unit window (final SD(log N) 1.776–3.070). Zero-exchange controls finish with all sixteen cells intermediate. Heterogeneity does not guarantee binary resolution or a usable mature assay.','',
'Eleven of twelve weaker-transport families are ineligible for the population comparison under the fixed stage/reference requirements: they lack a qualifying early window, retain intermediate sham profiles, or fail the mature endpoint requirements. These are not failures to form chemical differences. The exception is history 1103 with slow signal and fast regulator. Its eligible early and mature panels show no qualifying selective improvement, with 5/10 and 9/16 primary outcomes unresolved, respectively.','',
'Across the 580 fine-clock population cases (including shams and mixed interventions), **42 primary outcomes are unresolved**: 41 end in stable stationary states with intermediate profiles, and one is also nonstationary. Thus most unresolved classifications reflect the two-profile observational definition, not slow numerical convergence. **94/580 cases change outcome classification** under the alternate threshold choices. These cases must not be forced into two identities. The tables retain primary results and expose threshold-robust improvements separately.','',
'## Verification and scope','',
f"Forty targeted tests pass. The six-worker run took {result['wall_seconds']:.1f} seconds and saved {result['output_bytes']/1e6:.1f} MB on data4: 1,160 population paths, formation/autocrine and matched-sham references, and {result['solver_integrations']:,} solver integrations. The separate audit checks all {result['saved_paths']:,} saved path files, protocol/source hashes, initial states, generalized spectra, both endpoint Jacobians, conservative balances, compartment surgery, deterministic pair selection and sham-derived outcomes. It does not import the simulation model.",'',
f"Maximum solver log discrepancy is {result['solver_log_max']:.3g} (limit 1e-5); maximum source-clock discrepancy is {result['source_clock_log_max']:.6f} (limit 0.01; excluded case above). Maximum intervention amount-accounting discrepancy is {result['amount_accounting_absolute_max']:.3g}. Twenty-three of 24 families pass every numerical gate. Raw execution status remains `completed_pending_review`; this separate assessment records the partial acceptance.",'',
'These extracellular compartments still follow the cell-contact graph. Their capacities, secretion rates and exchange coefficients are not fitted to embryo measurements. Removal deletes the assigned extracellular fluid together with the cell; addition imports a compartment and its ligand. Changing that physical convention could change recovery. Conservative exchange does not establish extracellular spatial accuracy, autonomous memory, lineage commitment, inheritance or shape organization.','',
'## Decision','',
'Retain the conditional early-regulation result and the mature exceptions. Do not add this circuit to the moving 3D model yet or expand another long memory grid. A bounded next control should remove cells while retaining the extracellular space and residual ligand, with dead-cell production disabled. Score continuous expression and response distributions alongside the registered labels, using existing trajectories first. This separates a physical removal assumption from the apparent inability of some states to fit two profile categories.','',
f"Protocol SHA256: `{result['protocol_sha256']}`.",
f"Summary SHA256: `{result['summary_sha256']}`.",'']
Path('docs/extracellular_regulation_assessment.md').write_text('\n'.join(lines))
launch_path=Path('docs/extracellular_regulation_launch.json');launch=json.loads(launch_path.read_text())
launch.update(status='complete_partially_reviewed',execution='complete; no remaining job',
              scientific_acceptance=False,partial_scoped_acceptance=True,wall_seconds=result['wall_seconds'],
              assessment='docs/extracellular_regulation_assessment.json')
launch_path.write_text(json.dumps(launch,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if k not in ['selective_panels','formation','stage_eligibility']},indent=2))
