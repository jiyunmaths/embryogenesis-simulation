"""Describe qualified fresh formation and all-cell common-garden outcomes.

Postprocessing only: no ODE, root search, target selection or changed criterion.
Whole-preparation conjunctions retain all 24 preparations; conditional fractions
retain their explicit observed-origin denominators. Both inherited source
clocks and both solvers are kept, with Radau identified as the primary display.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fresh-identity-v1')
ARCHIVE=Path(__file__).resolve().parent
FLAGS=['band_retention','regenerated_retention','inheritance','return_to_common',
       'root_match','effective_displacement']
BANDS=['N','G','coexpressing','Other']


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()


def clean(value):
    if isinstance(value,np.ndarray):return clean(value.tolist())
    if isinstance(value,np.generic):return clean(value.item())
    if isinstance(value,dict):return {key:clean(item) for key,item in value.items()}
    if isinstance(value,(list,tuple)):return [clean(item) for item in value]
    return value


def stats(values):
    """None is declared inapplicability; nonfinite measured values are an error."""
    array=np.asarray([v for v in values if v is not None],float)
    if not np.isfinite(array).all():raise ValueError('Nonfinite qualified descriptive value')
    if not array.size:return dict(n=0,min=None,median=None,max=None)
    return dict(n=int(array.size),min=float(array.min()),median=float(np.median(array)),max=float(array.max()))


def require_qualified(result,audit,verification=None):
    if not(result['complete'] and result['numerical_pass'] and audit['qualified']):
        raise ValueError('Complete independent numerical qualification required before outcomes')
    if verification is not None and not verification['passed']:
        raise ValueError('An existing read-only verification must pass before outcomes')


def key(ci,pi,context,count,solver):
    return f'c{ci}-{pi:02d}-{context}-{count}-{solver}'


def formation_description(cfg,result,initial,diagnostics):
    f=cfg['formation'];obs=result['formation']['classification'];counts=np.asarray(obs['counts'])
    codes=np.asarray(obs['codes']);retained=np.asarray(obs['retained_opposing'],bool)
    stable=np.asarray(initial['stable_codes'],int);P,n=f['populations'],f['cells'];records=[]
    for ci,dt in enumerate(initial['source_dt']):
        conditions=[]
        for condition,name in enumerate(f['conditions']):
            preparations=[]
            for pi in range(P):
                preparations.append(dict(preparation=pi,
                    windows=[dict(time=time,counts={band:int(counts[ci,wi,condition,pi,bi]) for bi,band in enumerate(BANDS)},
                        fractions={band:float(counts[ci,wi,condition,pi,bi]/n) for bi,band in enumerate(BANDS)},
                        all_cell_codes=codes[ci,wi,condition,pi]) for wi,time in enumerate(f['readout_times'])],
                    retained_opposing=bool(retained[ci,condition,pi])))
            conditions.append(dict(condition=name,all_preparations=P,preparations=preparations,
                opposing_counts=np.asarray(obs['opposing'])[ci,:,condition].sum(-1),
                retained_opposing_count=int(retained[ci,condition].sum()),
                retained_ids=np.flatnonzero(retained[ci,condition]),
                pooled_band_fractions_by_window=(counts[ci,:,condition].mean(1)/n),
                pooled_fractions_are_descriptive_not_independent_cells=True))
        records.append(dict(source_clock=ci,source_dt=float(dt),conditions=conditions,
            stable_noisy_source_origins_by_preparation=[dict(preparation=pi,
                stable_N_ancestors=np.flatnonzero(stable[ci,pi]==0),
                stable_G_ancestors=np.flatnonzero(stable[ci,pi]==1),
                other_or_not_stable_strict_ancestors=np.flatnonzero(stable[ci,pi]<0),
                all_source_ancestor_count=n) for pi in range(P)],
            stable_source_origin_totals=dict(N=int((stable[ci]==0).sum()),G=int((stable[ci]==1).sum()),
                other_or_not_stable_strict=int((stable[ci]<0).sum()),all_ancestors=P*n)))
    projection=None
    if diagnostics is not None:
        p=cfg['parameters'];B=np.array([(p['vsg1']+p['vsg2'])/p['kdg'],(p['vsn1']+p['vsn2'])/p['kdn'],
                                      (p['vsfr1']+p['vsfr2'])/p['kdfr'],1.])
        hits=np.asarray(diagnostics['hits']);correction=np.asarray(diagnostics['correction']);steps=np.asarray(diagnostics['steps'])
        projection=[]
        for ci in range(2):
            projection.append(dict(source_clock=ci,steps=int(steps[ci]),
                per_preparation_hits=hits[ci],per_preparation_added_correction=correction[ci],
                hit_fraction_by_condition_preparation_variable=hits[ci]/(steps[ci]*n),
                normalized_correction_rate_by_condition_preparation_variable=correction[ci]/(n*f['duration']*B),
                max_hit_fraction=float((hits[ci]/(steps[ci]*n)).max()),
                max_normalized_correction_rate=float((correction[ci]/(n*f['duration']*B)).max()),
                above_production_bounds_hits=np.asarray(diagnostics['upper_hits'])[ci],
                interpretation='G/N/R upper hits are recorded, not clipped. Negative-state/ERK-bound corrections are numerical interventions in the declared Langevin approximation.'))
    return dict(all_preparations=P,initial_cells_per_preparation=n,noise_system_size=f['omega'],
        noise_system_size_is_experimentally_calibrated=False,source_records=records,
        robust_noise_on_retained_count=int(retained[:,0].all(0).sum()),
        robust_noise_on_retained_ids=np.flatnonzero(retained[:,0].all(0)),
        noise_on_late_formation=np.asarray(obs['late_opposing_formation']),
        exact_individual_source_band_mismatches=obs['individual_source_band_mismatches'],
        projection_diagnostics=projection,qualified_checks=result['formation']['checks'],
        scope='All new preparations begin with sixteen identical chemical progenitors. Formation from finite, uncalibrated expression noise is distinct from a linear instability or development from a single zygote.')


def family_groups(cfg,result,initial):
    g=cfg['garden'];P=g['populations'];groups=[]
    numeric_fields=['min_marker_production_ratio','max_mother_GN_RMS','max_return_GNRE',
                    'max_root_distance','min_displacement']
    for ci,dt in enumerate(initial['source_dt']):
        for solver in g['solvers']:
            for context in g['contexts']:
                for count in g['counts']:
                    cases=[result['readouts'][key(ci,pi,context,count,solver)] for pi in range(P)]
                    families=[];profiles={}
                    for code,profile in [(0,'N'),(1,'G')]:
                        selected=[(pi,int(a),obs) for pi,obs in enumerate(cases)
                                  for a in np.flatnonzero(np.asarray(obs['source_codes'])==code)]
                        denominator=len(selected);profile_summary=dict(stable_source_origins=denominator,
                            eligible_preparations=len({pi for pi,a,obs in selected}),conditional_flags={},numeric={})
                        for flag in FLAGS:
                            passed=sum(bool(obs[flag][a]) for pi,a,obs in selected)
                            bad=[dict(preparation=pi,ancestor=a) for pi,a,obs in selected if not obs[flag][a]]
                            profile_summary['conditional_flags'][flag]=dict(passed_origins=passed,
                                denominator_origins=denominator,fraction=passed/denominator if denominator else None,
                                failed_origins=bad)
                        for field in numeric_fields:
                            profile_summary['numeric'][field]=stats([obs[field][a] for pi,a,obs in selected])
                        for pi,a,obs in selected:
                            families.append(dict(preparation=pi,ancestor=a,source_profile=profile,
                                flags={flag:bool(obs[flag][a]) for flag in FLAGS},
                                min_dominant_new_production_ratio=obs['min_marker_production_ratio'][a],
                                cumulative_post_transfer_dominant_production_ratio=obs['min_marker_production_ratio'][a],
                                max_mother_GN_RMS=obs['max_mother_GN_RMS'][a],max_return_GNRE=obs['max_return_GNRE'][a],
                                max_endpoint_common_root_distance=obs['max_root_distance'][a],
                                least_descendant_GN_window_displacement_at100=obs['min_displacement'][a],
                                family_same_input_GN_response=np.asarray(obs['family_response'])[a]))
                        profiles[profile]=profile_summary
                    contrasts=[obs['same_input_profile_response_contrast'] for obs in cases]
                    groups.append(dict(source_clock=ci,source_dt=float(dt),solver=solver,
                        context=context,count=count,all_preparations=P,all_source_ancestors=P*g['cells'],
                        stable_source_profiles=profiles,every_eligible_family=families,
                        same_input_response_contrast=dict(stats=stats(contrasts),
                            by_preparation=[dict(preparation=pi,value=value) for pi,value in enumerate(contrasts)],
                            missing_means_no_both_stable_origin_profiles=True),
                        adverse_target_profile='G' if context=='low' else 'N' if context=='high' else None,
                        descendants_per_original_mother_at_readouts=[1,1,1,1] if count=='undivided' else[1,2,4,4],
                        interpretation='Family flags require every relevant descendant, not only the family mean. Conditional fractions exclude nonstable/non-strict origins and are not whole-preparation success rates.'))
    return groups


def production_since_last_birth(cfg,initial,root):
    """Describe actual daughter production separately from inherited counters.

    The registered tenfold condition uses cumulative post-transfer production.
    This additional window subtracts that inherited counter at phase3 entry.
    It defines no new gate, success threshold or replacement primary outcome.
    """
    g=cfg['garden'];P=g['populations'];stable=np.asarray(initial['stable_codes'],int)
    start=float(g['division_times'][-1]);end=float(g['duration']);duration=end-start
    results=[];root=Path(root)
    for ci,dt in enumerate(initial['source_dt']):
        for solver in g['solvers']:
            for context in g['contexts']:
                for count in g['counts']:
                    families=[];by_profile={profile:[] for profile in ['N','G']}
                    for pi in range(P):
                        source=stable[ci,pi];eligible=np.flatnonzero((source==0)|(source==1))
                        # All stable strict source families are included, even
                        # if their later identities or registered flags failed.
                        with np.load(root/'cases'/(key(ci,pi,context,count,solver)+'.npz'),allow_pickle=False) as data:
                            state=data['phase3_state'];V=data['phase3_capacities'];n=len(V)
                            ancestor=data['phase3_ancestor'];paths=data['phase3_path'];generation=data['phase3_generation']
                            clock=data['phase3_times'];actual_start=float(clock[0]);actual_end=float(clock[-1])
                            initial_x=state[0,:4*n].reshape(n,4)
                            beforeP=state[0,7*n:10*n].reshape(n,3)
                            afterP=state[-1,7*n:10*n].reshape(n,3)
                            increment=afterP-beforeP
                            for a in eligible:
                                code=int(source[a]);profile='N' if code==0 else 'G';marker=1 if code==0 else 0
                                descendants=[]
                                for d in np.flatnonzero(ancestor==a):
                                    origin=float(V[d]*initial_x[d,marker]);new=float(increment[d,marker])
                                    ratio=new/origin if origin>0 else None
                                    if ratio is not None and not np.isfinite(ratio):
                                        raise ValueError('Nonfinite post-birth production ratio')
                                    record=dict(descendant_index=int(d),lineage_path=str(paths[d]),generation=int(generation[d]),
                                        capacity=float(V[d]),actual_window_start_dominant_amount=origin,
                                        cumulative_production_inherited_at_window_start=float(beforeP[d,marker]),
                                        cumulative_production_at_window_end=float(afterP[d,marker]),
                                        newly_produced_dominant_amount_in_window=new,
                                        new_production_over_actual_window_start_amount=ratio,
                                        ratio_undefined_due_to_nonpositive_origin=bool(origin<=0))
                                    descendants.append(record);by_profile[profile].append(record)
                                ratios=[r['new_production_over_actual_window_start_amount'] for r in descendants]
                                families.append(dict(preparation=pi,ancestor=int(a),source_profile=profile,
                                    every_generation2_descendant=(count=='divided' and all(r['generation']==2 for r in descendants)),
                                    current_descendant_count=len(descendants),
                                    actual_window_start=actual_start,actual_window_end=actual_end,
                                    minimum_new_production_ratio=min(ratios) if ratios and all(r is not None for r in ratios) else None,
                                    descendant_ratio_range=stats(ratios),every_descendant=descendants))
                    summaries={profile:dict(descendant_count=len(values),
                        production_ratio=stats([r['new_production_over_actual_window_start_amount'] for r in values]),
                        new_dominant_amount=stats([r['newly_produced_dominant_amount_in_window'] for r in values]),
                        actual_window_start_dominant_amount=stats([r['actual_window_start_dominant_amount'] for r in values]),
                        undefined_ratio_count=sum(r['ratio_undefined_due_to_nonpositive_origin'] for r in values),
                        negative_saved_counter_increment_count=sum(r['newly_produced_dominant_amount_in_window']<0 for r in values))
                        for profile,values in by_profile.items()}
                    results.append(dict(source_clock=ci,source_dt=float(dt),solver=solver,context=context,count=count,
                        interpretation='Production after the second birth' if count=='divided' else 'Matching final75-unit observation window; no birth occurs',
                        window_start=start,window_end=end,duration=duration,
                        summary_by_source_profile=summaries,every_stable_source_family=families))
    return dict(descriptive_only=True,new_acceptance_threshold=None,changes_primary_criterion=False,
        registered_ratio_definition='Cumulative post-transfer production from0to200, including production counters inherited through births, divided by the allocated transfer-origin amount. The registered >=10 gate is unchanged.',
        additional_ratio_definition='For each current descendant, [P_GNR(200)-P_GNR(125+)]/[V_current*x_GNR(125+)] for its original dominant marker. Numerator subtracts inherited production; denominator is the actual post-event dominant-marker amount, not the transfer-origin allocation.',
        amount_units='Model compartment capacity times model activity/concentration. Production counters integrate capacity times production rate. Ratios are dimensionless and do not represent measured molecule counts.',
        last_birth_in_divided_arm=start,window_duration=duration,
        passive_window_start_stock_fraction_upper_bound={name:float(np.exp(-cfg['parameters'][loss]*duration))
            for name,loss in [('G','kdg'),('N','kdn'),('R','kdfr')]},
        passive_bound_interpretation='Fraction of actual125+G/N/R stock that can remain passively at200 under the modeled linear loss. It is distinct from the allocated-transfer-stock exp(-200) bound. ERK is not included.',
        groups=results)


def primary_failures(cfg,result,initial):
    g=cfg['garden'];P=g['populations'];stable=np.asarray(initial['stable_codes'],int)
    formation=np.asarray(initial['formation_opposing'],bool);stored=np.asarray(result['strong_flags'],bool)
    entries=[];all_match=True
    for ci in range(2):
        for mi,solver in enumerate(g['solvers']):
            for pi in range(P):
                source=stable[ci,pi];eligible=(source==0)|(source==1)
                N,G=np.flatnonzero(source==0),np.flatnonzero(source==1)
                failed=[]
                if not formation[ci,pi]:failed.append(dict(criterion='retained_opposing_formation'))
                if len(N)<2:failed.append(dict(criterion='at_least_two_stable_N_origins',actual=len(N)))
                if len(G)<2:failed.append(dict(criterion='at_least_two_stable_G_origins',actual=len(G)))
                if not result['naive_instruction'][solver]:failed.append(dict(criterion='canonical_naive_instruction'))
                for context in g['contexts']:
                    for count in g['counts']:
                        obs=result['readouts'][key(ci,pi,context,count,solver)]
                        requirements=['regenerated_retention','inheritance','root_match']
                        if context!='common':requirements.append('return_to_common')
                        for flag in requirements:
                            bad=np.flatnonzero(eligible&~np.asarray(obs[flag],bool))
                            if len(bad):failed.append(dict(criterion=flag,context=context,count=count,ancestors=bad))
                        if context!='common':
                            target=source==(1 if context=='low' else 0)
                            bad=np.flatnonzero(target&~np.asarray(obs['effective_displacement'],bool))
                            if len(bad):failed.append(dict(criterion='adverse_displacement',context=context,count=count,
                                source_profile='G' if context=='low' else'N',ancestors=bad))
                passed=not failed;match=passed==bool(stored[ci,mi,pi]);all_match&=match
                entries.append(dict(source_clock=ci,source_dt=float(initial['source_dt'][ci]),solver=solver,
                    preparation=pi,stable_N_origin_count=len(N),stable_G_origin_count=len(G),
                    stable_N_ancestors=N,stable_G_ancestors=G,all_source_ancestors=g['cells'],
                    eligible_origin_count=int(eligible.sum()),retained_opposing_formation=bool(formation[ci,pi]),
                    naive_opposing_instruction_pass=bool(result['naive_instruction'][solver]),
                    strongest_criterion_pass=passed,failed_requirements=failed,reported_flag_agrees=match))
    if not all_match:raise ValueError('Descriptive reconstruction disagrees with registered strongest flags')
    return dict(all_reported_flags_reconstructed=True,preparations=entries,
        interpretation='Each preparation retains all16 source ancestors; the primary conjunction requires every stable strict family, both types, all declared gardens/counts and effective adverse cues. Failures are not removed from the24 denominator.')


def naive_description(cfg,result):
    g=cfg['garden'];p=cfg['parameters'];B=np.array([(p['vsg1']+p['vsg2'])/p['kdg'],(p['vsn1']+p['vsn2'])/p['kdn']])
    entries=[]
    for solver in g['solvers']:
        for context in g['contexts']:
            for count in g['counts']:
                control=result['naive_controls'][f'naive-{context}-{count}-{solver}']
                windows=[]
                for wi,codes in enumerate(control['bands_by_window']):
                    codes=np.asarray(codes,int)
                    windows.append(dict(time=g['readout_times'][wi],all_descendants=len(codes),
                        counts={name:int((codes==code).sum()) for code,name in enumerate(BANDS)}))
                coordinates={}
                for name in ['exposure_GN','end_GN']:
                    values=np.asarray(control[name])/B
                    coordinates[name]=dict(G=stats(values[:,0]),N=stats(values[:,1]))
                entries.append(dict(solver=solver,context=context,count=count,
                    held_input=g['garden_signals'][context],expected_profile=BANDS[int(control['expected_code'])],
                    expected_profile_observed=control['expected_profile_observed'],
                    exposure_end_all_descendant_codes=control['exposure_end_codes'],windows=windows,coordinates=coordinates))
    return dict(canonical_paths=12,paths=entries,instruction_by_solver=result['naive_instruction'],
        instruction_measured_not_inferred_from_root_existence=True,
        interpretation='Deterministic canonical naive controls are not additional preparations. Opposing instruction is accepted only if undivided naive cells actually reach strictN at low input and strictG at high input after100.')


def source_sensitivity(cfg,result):
    g=cfg['garden'];P=g['populations'];continuous=[]
    fields=['min_marker_production_ratio','max_mother_GN_RMS','max_return_GNRE','max_root_distance',
            'min_displacement','family_response']
    for solver in g['solvers']:
        for context in g['contexts']:
            for count in g['counts']:
                comparisons={}
                for field in fields:
                    differences=[];missing=0
                    for pi in range(P):
                        a=result['readouts'][key(0,pi,context,count,solver)][field]
                        b=result['readouts'][key(1,pi,context,count,solver)][field]
                        for aa,bb in zip(np.asarray(a,dtype=object).ravel(),np.asarray(b,dtype=object).ravel()):
                            if aa is None or bb is None:missing+=1
                            else:differences.append(abs(float(aa)-float(bb)))
                    comparisons[field]=dict(absolute_difference=stats(differences),inapplicable_source_pairs=missing)
                continuous.append(dict(solver=solver,context=context,count=count,metrics=comparisons))
    return dict(exact_formation_band_entries=result['formation']['classification']['individual_source_band_mismatches'],
        exact_strong_preparation_entries=result['source_strong_mismatches'],
        exact_family_and_source_code_entries=result['source_family_mismatches'],
        continuous_differences=continuous,solver_decision_mismatches=result['solver_decision_mismatches'],
        interpretation='Both inherited source clocks are retained. Agreement of preparation counts does not imply that the same individual cells select the same profiles.')


def describe(cfg,result,audit,initial,diagnostics=None,verification=None,root=None):
    require_qualified(result,audit,verification)
    stable=np.asarray(initial['stable_codes'])
    if not np.isin(stable,[-1,0,1]).all():raise ValueError('Unexpected stable-source code')
    g=cfg['garden'];primary=g['primary_solver'];mi=list(g['solvers']).index(primary)
    strong=np.asarray(result['strong_flags'],bool);rows=result['robust_rows'];p=cfg['parameters']
    primary_rows=[r for r in rows if r['solver']==primary]
    if len(primary_rows)!=1:raise ValueError('One primary robust summary required')
    reconstructed_count=int(strong[:,mi].all(0).sum())
    if reconstructed_count!=primary_rows[0]['strongest_both_source_count']:
        raise ValueError('Robust count does not match saved source flags')
    return clean(dict(version='fresh-identity-descriptive-assessment-v1',qualified=True,
        primary_solver=primary,all_solver_rows=result['rows'],all_solver_robust_rows=rows,
        primary_rows=[r for r in result['rows'] if r['solver']==primary],
        primary_robust_row=primary_rows[0],
        formation=formation_description(cfg,result,initial,diagnostics),
        every_source_solver_garden_count=family_groups(cfg,result,initial),
        descriptive_production_after_last_birth=production_since_last_birth(cfg,initial,root) if root is not None else None,
        strongest_preparation_failures=primary_failures(cfg,result,initial),
        canonical_naive_controls=naive_description(cfg,result),source_sensitivity=source_sensitivity(cfg,result),
        cumulative_gene_stock_reference=dict(duration=g['duration'],variables=['G','N','R'],
            fraction_upper_bounds={name:float(np.exp(-p[loss]*g['duration'])) for name,loss in
                [('G','kdg'),('N','kdn'),('R','kdfr')]},
            registered_production_ratio_epoch='Cumulative transfer0to200, including inherited production counters; it is not restricted to production after daughter birth.',
            interpretation='Upper bound on passive transfer-origin stock under the linear loss terms, relative to each descendant allocated origin. Origin/cumulativeproduction/loss amounts are partitioned without resets. ERK is an activity fraction and receives no protein-stock interpretation.'),
        numerical=dict(producer_check_count=len(result['checks']),independent_check_count=len(audit['checks']),
            independent_numerical_check_count=len(audit['numerical_checks']),
            formation_checks=result['formation_checks'],garden_checks=[c for c in result['garden_checks'] if '/' not in c['name']],
            independent_maxima=audit.get('maxima'),root_maxima=audit.get('root_maxima'),
            trajectory_count=result['trajectory_count'],segments=result['solver_segments'],
            elapsed_seconds=result['elapsed_seconds'],stage_elapsed_seconds=result['stage_elapsed_seconds'],
            read_only_verification=verification),
        replication=dict(new_chemical_preparations=cfg['formation']['populations'],initial_cells=cfg['formation']['cells'],
            new_developmental_histories=0,canonical_naive_control_paths=12,
            nested='Source clocks, solvers, input contexts, count arms, cells and descendants.',
            bounds='Unconditional success uses all24 preparations. Conditional origin fractions use their exact observed stableG/N-origin denominators, not embryo success rates.'),
        interpretation=dict(positive='Only a passing registered conjunction supports regenerated state-choice memory across the declared common receptor inputs and two prescribed divisions.',
            mechanism='Formation uses finite uncalibrated expression noise and full shared ligand. Common-garden signaling is an idealized reception override; endogenous ligand evolves but is unperceived.',
            missing='No result establishes closed-cell ligand independence, experimental lineage identity or function, complete tissue resolution, physical cell movement, 3D mechanics or development from a zygote.'),
        new_integrations=0,new_root_searches=0))


def write_exact(path,payload):
    path=Path(path)
    if path.exists():
        if path.read_bytes()!=payload:raise ValueError('Different descriptive output already exists: '+str(path))
    else:
        with path.open('xb') as stream:stream.write(payload)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',default=str(ROOT));parser.add_argument('--output',default=str(ARCHIVE/'assessment_metrics.json'))
    args=parser.parse_args();root=Path(args.root)
    result=json.loads((root/'result.json').read_text());audit=json.loads((root/'independent_audit.json').read_text())
    verification_path=root/'verification.json'
    verification=json.loads(verification_path.read_text()) if verification_path.exists() else None
    require_qualified(result,audit,verification)
    cfg=json.loads((root/'registration.json').read_text())
    with np.load(root/'initial.npz',allow_pickle=False) as data:initial=dict(data)
    with np.load(root/'formation.npz',allow_pickle=False) as data:
        diagnostics={name:data[name] for name in ['hits','correction','steps','upper_hits']}
    report=describe(cfg,result,audit,initial,diagnostics,verification,root=root)
    names=['registration.json','result.json','independent_audit.json','initial.npz','formation.npz','precheck.json']
    if verification is not None:names.append('verification.json')
    report.update(input_hashes={name:sha(root/name) for name in names},descriptor_sha256=sha(__file__))
    payload=(json.dumps(report,indent=2,allow_nan=False)+'\n').encode()
    destinations=[Path(args.output),root/'assessment_metrics.json']
    # Validate both prospective destinations before writing either one.
    for path in destinations:
        if path.exists() and path.read_bytes()!=payload:raise ValueError('Different metrics already exist: '+str(path))
    for path in destinations:write_exact(path,payload)
    print(json.dumps(dict(qualified=True,primary_robust_row=report['primary_robust_row'],
        source_individual_band_mismatches=len(report['source_sensitivity']['exact_formation_band_entries']),
        metrics_sha256=hashlib.sha256(payload).hexdigest(),new_integrations=0)))


if __name__=='__main__':main()
