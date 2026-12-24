"""Describe only the qualified division-memory cube, without new integrations.

The audit and repeat/corruption verification must pass before case observations
are opened.  These are 24 reused chemical preparations, not new embryos.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/division-memory-v1')
ARCHIVE=Path(__file__).resolve().parent
FLAGS=['band_retention','daughter_retention','family_retention','paired_retention',
    'daughter_recovery','family_recovery','paired_recovery','turnover','pulse_effective',
    'pulse_resolved','memory_with_response','sham_stability','daughter_inheritance',
    'family_inheritance','paired_inheritance','common_memory_with_response',
    'root_settled_daughters','root_settled_families']
BAND_NAMES=['N','G','coexpressing','Other']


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
    if isinstance(value,float) and not np.isfinite(value):return None
    return value


def stats(values):
    values=np.asarray(values,float)
    if not values.size or not np.isfinite(values).all():
        raise ValueError('An empty/nonfinite descriptive input was not explicitly masked')
    return dict(n=int(values.size),min=float(values.min()),median=float(np.median(values)),max=float(values.max()))


def require_qualified(result,audit,verification):
    if not (result['complete'] and result['numerical_pass'] and audit['qualified'] and verification['passed']):
        raise ValueError('Producer, independent audit and repeat/corruption verification must qualify before outcomes are reviewed')


def case_name(ci,pi,context,count,arm,solver):
    return f'c{ci}-{pi:02d}-{context}-{count}-{arm}-{solver}'


def read_case(root,key):
    names=['post_times','post_state','post_signal','post_capacities',
        'post_target_indices','post_target_profiles','post_target_families',
        'post_origin_amount','root_state','root_jacobian','root_eigenvalues',
        'root_qualified','root_distance','root_settled']
    with np.load(Path(root)/'cases'/(key+'.npz'),allow_pickle=False) as data:
        return {name:data[name] for name in names if name in data}


def signal_epochs(cfg,case,j):
    """Ranges of saved samples, never claimed as continuous-time extrema."""
    t=case['post_times'];n=len(case['post_capacities']);target=case['post_target_indices'][j]
    start,end=cfg['pulse']['start'],cfg['pulse']['end'];window=cfg['readout_window']
    epochs=[('before',start-window,start,False),('during',start,end,False),
            ('early_after',end,end+window,False),('all_after',end,cfg['duration'],True),
            ('final_window',cfg['duration']-window,cfg['duration'],True)]
    result={}
    for name,lo,hi,inclusive in epochs:
        mask=(t>=lo)&((t<=hi) if inclusive else(t<hi))
        if not mask.any():raise ValueError('Empty registered-clock observation epoch '+name)
        result[name]=dict(start=lo,end=hi,end_inclusive=inclusive,saved_samples=int(mask.sum()),
            received_signal=stats(case['post_signal'][mask,target]),
            physical_ligand=stats(case['post_state'][mask,4*n+target]),
            ERK_activity=stats(case['post_state'][mask,4*target+3]))
    return result


def source_sensitivity(out,primary):
    categorical={key:np.argwhere(np.asarray(out[key])[0,primary]!=np.asarray(out[key])[1,primary]).tolist()
                 for key in FLAGS+['codes']}
    continuous={}
    for key in ['GN','raw_GNRE','ligand','signal','production_ratio','mother_GN_distance',
                'recovery_distance','family_response_GN','pulse_contrast','pulse_window_displacement','root_distance']:
        values=np.asarray(out[key],float)
        a,b=values[0,primary],values[1,primary]
        # Null daughter padding and local inapplicable common-root entries are
        # declared missing coordinates, not zero-valued measurements.
        valid=np.isfinite(a)&np.isfinite(b)
        continuous[key]=dict(absolute_difference=stats(abs(a[valid]-b[valid])) if valid.any() else None,
            applicable_coordinates=int(valid.sum()),missing_coordinates=int((~valid).sum()))
    return dict(primary_solver_categorical_entries=categorical,
        primary_solver_continuous_differences=continuous,
        producer_source_mismatches_all_solvers=out['source_mismatches'])


def describe(cfg,result,audit,verification,initial,root,preflight=None):
    require_qualified(result,audit,verification)
    primary=list(cfg['solvers']).index(cfg['primary_solver']);P=cfg['populations'];out=result['readouts']
    arrays={key:np.asarray(out[key]) for key in FLAGS+['codes']}
    numeric={key:np.asarray(out[key],float) for key in ['GN','raw_GNRE','ligand','signal',
        'production_ratio','mother_GN_distance','recovery_distance','response_GN',
        'family_response_GN','pulse_contrast','pulse_window_displacement','pulse_displacement','root_distance']}
    root=Path(root);sources=[];all_daughters=[];pulse_preparations=[]
    for ci in range(2):
      source_contexts=[]
      for hi,context in enumerate(cfg['contexts']):
       for ki,count in enumerate(cfg['counts']):
        num_daughters=2 if count=='divided' else 1
        for ai,arm in enumerate(cfg['interventions']):
            selected=[];per_family=[[],[]]
            for pi in range(P):
                key=case_name(ci,pi,context,count,arm,cfg['primary_solver']);case=read_case(root,key)
                n=len(case['post_capacities']);m=len(case['post_target_indices'])
                dominant_P=case['post_state'][-1,7*n:7*n+4*m].reshape(m,4)
                for j in range(m):
                    fi=int(case['post_target_profiles'][j]);di=j%2 if count=='divided' else 0
                    idx=(ci,primary,hi,ki,ai,pi,fi,di)
                    slot=(ci,primary,hi,ki,ai,pi,slice(None),fi,di)
                    mother=int(initial['targets'][fi,pi]);source_code=int(initial['source_codes'][ci,pi,mother])
                    record=dict(source_clock=ci,preparation_id=int(initial['ids'][pi]),context=context,count=count,arm=arm,
                        source_profile=cfg['profiles'][fi],source_mother_index=mother,source_band=BAND_NAMES[source_code],
                        descendant_index=int(case['post_target_indices'][j]),daughter_within_family=di,
                        capacity=float(case['post_capacities'][case['post_target_indices'][j]]),
                        ten_unit_windows=[dict(time=time,GN=numeric['GN'][slot][ti],
                            GNRE_instantaneous=numeric['raw_GNRE'][slot][ti],
                            band=BAND_NAMES[int(arrays['codes'][slot][ti])],
                            GN_RMS_from_undivided_sham_mother=float(numeric['mother_GN_distance'][slot][ti]),
                            full_GNRE_max_distance_from_same_count_sham=float(numeric['recovery_distance'][slot][ti]),
                            received_signal=float(numeric['signal'][slot][ti]),
                            physical_ligand=float(numeric['ligand'][slot][ti]))
                            for ti,time in enumerate(cfg['readout_times'])],
                        original_band_retained=bool(arrays['band_retention'][idx]),
                        regenerated_retention=bool(arrays['daughter_retention'][idx]),
                        division_inheritance=bool(arrays['daughter_inheritance'][idx]),
                        full_state_recovery=bool(arrays['daughter_recovery'][idx]),
                        turnover_met=bool(arrays['turnover'][idx]),
                        matched_sham_stable100_150_200=bool(arrays['sham_stability'][ci,primary,hi,ki,pi,fi,di]),
                        post50_dominant_production_ratio=float(numeric['production_ratio'][idx]),
                        post50_dominant_initial_amount=float(case['post_origin_amount'][j,fi]),
                        post50_new_dominant_amount=float(dominant_P[j,fi]),
                        sampled_signal_ERK_epochs=signal_epochs(cfg,case,j))
                    if context=='common':
                        record['common_4D_root']=dict(reference=case['root_state'][j],
                            largest_real_eigenvalue=float(case['root_eigenvalues'][j,:,0].max()),
                            reference_qualified=bool(case['root_qualified'][j]),
                            distances_at_readouts=case['root_distance'][:,j],
                            returned_at200=bool(arrays['root_settled_daughters'][idx]))
                    if arm=='pulse':
                        psi=(ci,primary,hi,ki,pi,fi,di)
                        stable=bool(arrays['sham_stability'][ci,primary,hi,ki,pi,fi,di])
                        effective=bool(arrays['pulse_effective'][psi]);recovered=record['full_state_recovery']
                        if not stable:interpretation='sham_profile_loss_prevents_clean_recovery_test'
                        elif not effective:interpretation='GN_window_perturbation_unresolved'
                        elif recovered:interpretation='resolved_perturbation_and_recovery'
                        else:interpretation='resolved_perturbation_without_registered_recovery'
                        record['pulse']=dict(sham_stable100_150_200=stable,
                            GN_window_effective=effective,classification=interpretation,
                            response_GN=numeric['response_GN'][ci,primary,hi,ki,pi,fi,di],
                            GN_window_max_displacement=float(numeric['pulse_window_displacement'][psi]),
                            instantaneous_GNRE_max_displacement=float(numeric['pulse_displacement'][psi]))
                    all_daughters.append(record);selected.append(record);per_family[fi].append(record)
            def total(flag):return int(np.asarray(out[flag])[ci,primary,hi,ki,ai].sum())
            entry=dict(context=context,count=count,arm=arm,all_preparations=P,
                regenerated_paired_retention_count=total('paired_retention'),
                paired_inheritance_count=total('paired_inheritance'),paired_recovery_count=total('paired_recovery'),
                family_retention_counts=np.asarray(out['family_retention'])[ci,primary,hi,ki,ai].sum(0),
                family_inheritance_counts=np.asarray(out['family_inheritance'])[ci,primary,hi,ki,ai].sum(0),
                family_recovery_counts=np.asarray(out['family_recovery'])[ci,primary,hi,ki,ai].sum(0),
                every_daughter_count=len(selected),daughters_per_selected_family=num_daughters,
                dominant_new_production_ratio_by_profile={cfg['profiles'][fi]:stats([r['post50_dominant_production_ratio'] for r in per_family[fi]]) for fi in range(2)},
                endpoint_common_4D_distance=stats([r['common_4D_root']['distances_at_readouts'][-1] for r in selected]) if context=='common' else None,
                final_GN_by_profile={cfg['profiles'][fi]:dict(G=stats([r['ten_unit_windows'][-1]['GN'][0] for r in per_family[fi]]),
                    N=stats([r['ten_unit_windows'][-1]['GN'][1] for r in per_family[fi]])) for fi in range(2)})
            if arm=='pulse':
                contrasts=numeric['pulse_contrast'][ci,primary,hi,ki]
                entry['origin_challenge_response_contrast']=stats(contrasts)
                entry['origin_challenge_response_resolved_count']=int(arrays['pulse_resolved'][ci,primary,hi,ki].sum())
                entry['memory_with_response_count']=int(arrays['memory_with_response'][ci,primary,hi,ki].sum())
                if context=='common':entry['certified_memory_with_response_count']=int(arrays['common_memory_with_response'][ci,primary,ki].sum())
                for pi in range(P):
                    members=[r for r in selected if r['preparation_id']==int(initial['ids'][pi])]
                    stable=all(r['pulse']['sham_stable100_150_200'] for r in members)
                    any_effective=any(r['pulse']['GN_window_effective'] for r in members)
                    all_effective=all(r['pulse']['GN_window_effective'] for r in members)
                    recovered=all(r['full_state_recovery'] for r in members)
                    if not stable:label='sham_failure'
                    elif not any_effective:label='no_resolved_target_perturbation'
                    elif recovered:label='resolved_perturbation_recovered'
                    else:label='resolved_perturbation_nonrecovery'
                    pulse_preparations.append(dict(source_clock=ci,context=context,count=count,
                        preparation_id=int(initial['ids'][pi]),classification=label,
                        sham_all_selected_stable=stable,any_selected_GN_window_effective=any_effective,
                        every_selected_GN_window_effective=all_effective,
                        every_selected_recovered=recovered,
                        family_response_GN=numeric['family_response_GN'][ci,primary,hi,ki,pi],
                        origin_response_contrast=float(contrasts[pi])))
                classes=[r['classification'] for r in pulse_preparations if r['source_clock']==ci and r['context']==context and r['count']==count]
                entry['preparation_challenge_classification_counts']={name:classes.count(name) for name in sorted(set(classes))}
            source_contexts.append(entry)
      sources.append(dict(source_clock=ci,source_dt=out['source_dt'][ci],primary_solver=cfg['primary_solver'],contexts=source_contexts))
    check_values={row['name']:row for row in result['numerical_checks'] if '/' not in row['name']}
    return clean(dict(version='division-memory-descriptive-assessment-v1',qualified=True,
        primary_solver=cfg['primary_solver'],cases=result['trajectory_count'],segments=result['solver_segments'],
        producer_elapsed_seconds=result['elapsed_seconds'],producer_checks=len(result['numerical_checks']),
        independent_checks=len(audit['checks']),independent_numerical_checks=len(audit['numerical_checks']),
        numerical_maxima=check_values,preflight=preflight,verification=verification,
        rows=[row for row in result['rows'] if row['solver']==cfg['primary_solver']],
        robust_rows=[row for row in result['robust_rows'] if row['solver']==cfg['primary_solver']],
        robust_flags_Radau={key:np.asarray(out['robust'][key])[primary] for key in FLAGS},
        per_source=sources,every_selected_descendant=all_daughters,
        pulse_preparation_classifications=pulse_preparations,
        source_sensitivity=source_sensitivity(out,primary),
        postdivision_old_stock_bound=dict(duration=cfg['duration']-cfg['division_time'],variables=['G','N','R'],
            fractions=out['passive_inherited_fraction'],
            interpretation='Linear-loss passive inherited-stock upper bound since post50 measurement reset; ERK is an activity flux, not protein turnover'),
        observation_axes=dict(source='inherited source clock',preparation='24 reused chemical preparations; no new independent zygote histories',
            nested='solver, context, count, intervention, selected profile and daughter',
            time='model units, not calibrated hours',signal_ranges='Extrema over saved unit-spaced samples, not continuous-time extrema'),
        interpretation=dict(common='Conditional intracellular regeneration/recovery across a prescribed division, if certified criteria pass; full physical ligand evolves but is unperceived',
            local='Finite-window coupled retention/recovery with full endogenous local ligand; no new stable network attractor is certified',
            challenge='G and N receive different opposing gains .95/1.05. Their challenge-response contrast is not evidence of different responses to an identical stimulus',
            efficacy='Registered strongest pair response does not require every selected N and G descendant to exceed the per-cell response floor',
            autonomy='No result establishes ligand independence, closed-cell self-sufficiency, autonomous biological lineage, moving 3D development or experimental validation'),
        new_integrations=0,new_developmental_histories=0))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',default=str(ROOT));parser.add_argument('--output',default=str(ARCHIVE/'assessment_metrics.json'))
    args=parser.parse_args();root=Path(args.root)
    # Read prerequisite receipts before any observation/case arrays.
    audit=json.loads((root/'independent_audit.json').read_text())
    verification=json.loads((root/'verification.json').read_text())
    if not(audit['qualified'] and verification['passed']):raise ValueError('Independent qualification and verification are not complete')
    result=json.loads((root/'result.json').read_text());require_qualified(result,audit,verification)
    cfg=json.loads((root/'registration.json').read_text())
    with np.load(root/'initial.npz',allow_pickle=False) as data:initial=dict(data)
    preflight_path=root/'preflight.json'
    if not preflight_path.exists():preflight_path=ARCHIVE/'preflight.json'
    preflight=json.loads(preflight_path.read_text())
    report=describe(cfg,result,audit,verification,initial,root,preflight)
    names=['registration.json','result.json','independent_audit.json','verification.json','initial.npz']
    report.update(inputs={name:sha(root/name) for name in names},descriptor_sha256=sha(__file__))
    with Path(args.output).open('x') as stream:stream.write(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(qualified=True,cases=report['cases'],segments=report['segments'],
        robust_rows=report['robust_rows'],source_sensitivity=report['source_sensitivity']['primary_solver_categorical_entries']),indent=2))


if __name__=='__main__':main()
