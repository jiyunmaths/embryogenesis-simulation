"""Declared observations for all-cell fresh formation and common-garden assays.

No observations affect physical dynamics or choose successful targets. Every
preparation and ancestor remains in the output and unconditional denominator.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from embryo.noise_formation import activity_bands
from embryo.tristable import TristableCircuit


def bounds(cfg):
    return TristableCircuit(cfg['parameters'],cfg['common_signal']).upper_bounds


def formation_readouts(cfg,formation):
    B=bounds(cfg);f=cfg['formation'];W=np.asarray(formation['window_GN'])
    codes=activity_bands(W[...,0],W[...,1],B[:2])
    counts=np.stack([(codes==i).sum(-1) for i in range(4)],-1)
    opposing=(counts[...,0]>=2)&(counts[...,1]>=2)
    nearly=opposing&((counts[...,0]+counts[...,1])>=12)
    retained=opposing.all(1)
    stable=np.full((2,f['populations'],f['cells']),-1,dtype=np.int64)
    for code in [0,1]:stable[(codes[:,:,0]==code).all(1)]=code
    rows=[]
    for ci in range(2):
        for condition,name in enumerate(f['conditions']):
            rows.append(dict(source_clock=ci,source_dt=float(formation['dt'][ci]),condition=name,
                all_preparations=f['populations'],retained_opposing_count=int(retained[ci,condition].sum()),
                retained_ids=np.flatnonzero(retained[ci,condition]).tolist(),
                opposing_counts=opposing[ci,:,condition].sum(-1).tolist(),
                nearly_resolved_counts=nearly[ci,:,condition].sum(-1).tolist(),
                pooled_band_fractions=(counts[ci,:,condition].mean(1)/f['cells']).tolist(),
                mean_normalized_GN=(W[ci,:,condition]/B[:2]).mean((1,2)).tolist(),
                evidence_floor_met=bool(retained[ci,condition].sum()>=6)))
    mismatches=np.argwhere(codes[0]!=codes[1])
    return dict(rows=rows,codes=codes,counts=counts,opposing=opposing,
        retained_opposing=retained,nearly_resolved=nearly,stable_codes=stable,
        individual_source_band_mismatches=[dict(window=float(f['readout_times'][w]),
            condition=f['conditions'][c],preparation=int(p),ancestor=int(a),
            fine_code=int(codes[0,w,c,p,a]),coarse_code=int(codes[1,w,c,p,a]))
            for w,c,p,a in mismatches],
        primary_noise_on_retained_both=retained[:,0].all(0),
        late_opposing_formation=(~opposing[:,0,0])&opposing[:,-1,0],
        interpretation='All24 new chemical preparations included; not zygote histories. Cell profiles and source-clock alternatives remain explicit; pooled readout qualification does not imply exact cell selection.')


def extract_initial(cfg,formation):
    """Take every noisy source cell, without washing, selecting or averaging."""
    obs=formation_readouts(cfg,formation);f=cfg['formation']
    shape=(2,f['populations'],f['cells'],4)
    x=np.asarray(formation['state'])[:,-1,0].copy()
    F=np.asarray(formation['ligand'])[:,-1,0].copy()
    if x.shape!=shape or F.shape!=shape[:-1]:raise ValueError('Complete two-clock all-cell source required')
    return dict(x=x,F=F,capacities=np.ones(f['cells']),ids=np.arange(f['populations']),
        source_dt=np.asarray(formation['dt']).copy(),source_windows=np.asarray(formation['window_GN'])[:,:,0].copy(),
        source_codes=obs['codes'][:,:,0].copy(),stable_codes=obs['stable_codes'].copy(),
        formation_opposing=obs['retained_opposing'][:,0].copy(),
        production=np.asarray(formation['production'])[:,-1,0].copy(),
        degradation=np.asarray(formation['degradation'])[:,-1,0].copy(),
        initial_total=np.full(f['populations'],f['cells']*cfg['common_signal']))


def load_case(root,key):
    with np.load(Path(root)/'cases'/(key+'.npz'),allow_pickle=False) as values:
        return {name:values[name] for name in values.files if name.startswith('w')}


def family_observations(cfg,source_codes,case,undivided,common,precheck):
    B=bounds(cfg);lim=cfg['garden_limits'];m=cfg['formation']['cells']
    eligible=(source_codes==0)|(source_codes==1)
    flags={key:np.zeros(m,bool) for key in ['band_retention','regenerated_retention',
        'inheritance','return_to_common','root_match','effective_displacement']}
    minimum_production=[None]*m;root_distance=[None]*m
    mother_distance=np.zeros(m);return_distance=np.zeros(m);minimum_displacement=np.zeros(m)
    all_codes=[]
    for wi in range(4):
        W=case[f'w{wi}_GN'];all_codes.append(activity_bands(W[:,0],W[:,1],B[:2]))
    n=len(case['w3_capacities']);state=case['w3_state']
    P=state[7*n:10*n].reshape(n,3);origin=case['w3_GNR_origin']
    delta=(case['w1_GN']-common['w1_GN'])/B[:2]
    displacement=abs(delta).max(-1)
    family_response=np.zeros((m,2))
    for a in range(m):
        first=case['w1_ancestor']==a;V=case['w1_capacities'][first]
        minimum_displacement[a]=float(displacement[first].min())
        family_response[a]=np.average(delta[first],axis=0,weights=V)
        md=[];rd=[]
        for wi in [2,3]:
            take=case[f'w{wi}_ancestor']==a
            other=undivided[f'w{wi}_GN'][undivided[f'w{wi}_ancestor']==a]
            if len(other)!=1:raise ValueError('Matched undivided ancestor must be unique')
            md.extend(np.sqrt(np.mean(((case[f'w{wi}_GN'][take]-other[0])/B[:2])**2,axis=-1)).tolist())
            rd.extend(abs((case[f'w{wi}_GNRE'][take]-common[f'w{wi}_GNRE'][take])/B).max(-1).tolist())
        mother_distance[a]=max(md);return_distance[a]=max(rd)
        if not eligible[a]:continue
        code=int(source_codes[a]);marker=1 if code==0 else 0
        final=case['w3_ancestor']==a
        ratio=P[final,marker]/origin[final,marker]
        minimum_production[a]=float(ratio.min())
        original=all(bool((all_codes[wi][case[f'w{wi}_ancestor']==a]==code).all()) for wi in [1,2,3])
        regenerated=original and minimum_production[a]>=lim['new_production_ratio']
        ud_stable=all(bool((activity_bands(undivided[f'w{wi}_GN'][:,0],
            undivided[f'w{wi}_GN'][:,1],B[:2])[undivided[f'w{wi}_ancestor']==a]==code).all()) for wi in [1,2,3])
        common_stable=all(bool((activity_bands(common[f'w{wi}_GN'][:,0],
            common[f'w{wi}_GN'][:,1],B[:2])[common[f'w{wi}_ancestor']==a]==code).all()) for wi in [1,2,3])
        profile='N' if code==0 else 'G'
        ref=np.asarray(precheck['root_certificates']['common/'+profile]['state'])
        root_distance[a]=float(abs((case['w3_GNRE'][final]-ref)/B).max())
        flags['band_retention'][a]=original
        flags['regenerated_retention'][a]=regenerated
        flags['inheritance'][a]=regenerated and ud_stable and mother_distance[a]<=lim['division_GN_distance']
        flags['return_to_common'][a]=regenerated and common_stable and return_distance[a]<=lim['return_distance']
        flags['root_match'][a]=root_distance[a]<=lim['root_match']
        flags['effective_displacement'][a]=minimum_displacement[a]>=lim['response_floor']
    contrast=None
    if (source_codes==0).any() and (source_codes==1).any():
        contrast=float(abs(family_response[source_codes==0].mean(0)-family_response[source_codes==1].mean(0)).max())
    return dict(eligible=eligible,source_codes=source_codes,**flags,
        min_marker_production_ratio=minimum_production,max_mother_GN_RMS=mother_distance,
        max_return_GNRE=return_distance,max_root_distance=root_distance,
        min_displacement=minimum_displacement,family_response=family_response,
        same_input_profile_response_contrast=contrast,
        bands_by_window=all_codes,
        all_cell_band_counts=[[(code==k).sum() for k in range(4)] for code in all_codes])


def garden_readouts(cfg,initial,root,precheck):
    """Read all cells; require all eligible origins rather than chosen winners."""
    g=cfg['garden'];P=cfg['formation']['populations'];B=bounds(cfg)
    records={};controls={};instruction={}
    for solver in g['solvers']:
        flags=[]
        for context in g['contexts']:
            for count in g['counts']:
                key=f'naive-{context}-{count}-{solver}';case=load_case(root,key)
                W=case['w1_GN'];codes=activity_bands(W[:,0],W[:,1],B[:2])
                expected=0 if context=='low' else 1 if context=='high' else 2
                actual=bool((codes==expected).all())
                controls[key]=dict(solver=solver,context=context,count=count,
                    exposure_end_codes=codes,expected_code=expected,expected_profile_observed=actual,
                    end_GN=case['w3_GN'],exposure_GN=W,
                    bands_by_window=[activity_bands(case[f'w{wi}_GN'][:,0],case[f'w{wi}_GN'][:,1],B[:2])
                        for wi in range(4)])
                if count=='undivided' and context!='common':flags.append(actual)
        instruction[solver]=all(flags)
    strong=np.zeros((2,len(g['solvers']),P),bool)
    rows=[]
    family_flag_keys=['band_retention','regenerated_retention','inheritance','return_to_common','root_match','effective_displacement']
    for ci in range(2):
        for mi,solver in enumerate(g['solvers']):
            for pi in range(P):
                group={(context,count):load_case(root,f'c{ci}-{pi:02d}-{context}-{count}-{solver}')
                    for context in g['contexts'] for count in g['counts']}
                source_codes=np.asarray(initial['stable_codes'][ci,pi]);eligible=(source_codes==0)|(source_codes==1)
                ok=bool(initial['formation_opposing'][ci,pi] and (source_codes==0).sum()>=2 and
                    (source_codes==1).sum()>=2 and instruction[solver])
                for context in g['contexts']:
                    for count in g['counts']:
                        key=f'c{ci}-{pi:02d}-{context}-{count}-{solver}'
                        obs=family_observations(cfg,source_codes,group[context,count],
                            group[context,'undivided'],group['common',count],precheck)
                        records[key]=dict(source_clock=ci,preparation=pi,solver=solver,
                            context=context,count=count,**obs)
                        for flag in ['regenerated_retention','inheritance','root_match']:
                            ok=ok and bool(obs[flag][eligible].all())
                        if context!='common':ok=ok and bool(obs['return_to_common'][eligible].all())
                        challenged=source_codes==(1 if context=='low' else 0)
                        if context!='common':ok=ok and bool(obs['effective_displacement'][challenged].all())
                strong[ci,mi,pi]=ok
            for context in g['contexts']:
                for count in g['counts']:
                    group=[records[f'c{ci}-{pi:02d}-{context}-{count}-{solver}'] for pi in range(P)]
                    row=dict(source_clock=ci,source_dt=float(initial['source_dt'][ci]),solver=solver,
                        context=context,count=count,all_preparations=P,all_source_ancestors=P*g['cells'])
                    for code,profile in [(0,'N'),(1,'G')]:
                        n=sum(int((q['source_codes']==code).sum()) for q in group)
                        row[profile+'_stable_source_origins']=n
                        for flag in family_flag_keys:
                            row[profile+'_'+flag+'_count']=sum(int(q[flag][q['source_codes']==code].sum()) for q in group)
                    row['same_input_profile_response_contrasts']=[q['same_input_profile_response_contrast'] for q in group]
                    rows.append(row)
    robust=strong.all(0)
    robust_rows=[dict(solver=solver,all_preparations=P,
        strongest_both_source_count=int(robust[mi].sum()),
        strongest_both_source_ids=np.flatnonzero(robust[mi]).tolist(),
        evidence_floor_met=bool(robust[mi].sum()>=6)) for mi,solver in enumerate(g['solvers'])]
    solver_mismatches=[]
    for ci in range(2):
        for pi in range(P):
            for context in g['contexts']:
                for count in g['counts']:
                    a=records[f'c{ci}-{pi:02d}-{context}-{count}-BDF']
                    b=records[f'c{ci}-{pi:02d}-{context}-{count}-Radau']
                    for flag in family_flag_keys:
                        bad=np.flatnonzero(a[flag]!=b[flag])
                        if len(bad):solver_mismatches.append(dict(source_clock=ci,preparation=pi,
                            context=context,count=count,flag=flag,ancestors=bad.tolist()))
                    for wi in range(4):
                        bad=np.flatnonzero(a['bands_by_window'][wi]!=b['bands_by_window'][wi])
                        if len(bad):solver_mismatches.append(dict(source_clock=ci,preparation=pi,
                            context=context,count=count,flag=f'bands_window{wi}',descendants=bad.tolist()))
    for context in g['contexts']:
        for count in g['counts']:
            a=controls[f'naive-{context}-{count}-BDF'];b=controls[f'naive-{context}-{count}-Radau']
            for wi in range(4):
                if not np.array_equal(a['bands_by_window'][wi],b['bands_by_window'][wi]):
                    solver_mismatches.append(dict(naive=True,context=context,count=count,flag=f'bands_window{wi}'))
    if not np.array_equal(strong[:,0],strong[:,1]):solver_mismatches.append(dict(flag='strongest_criterion'))
    source_mismatches=[];source_family_mismatches=[]
    for mi,solver in enumerate(g['solvers']):
        bad=np.flatnonzero(strong[0,mi]!=strong[1,mi])
        if len(bad):source_mismatches.append(dict(solver=solver,preparations=bad.tolist()))
        for pi in range(P):
            for context in g['contexts']:
                for count in g['counts']:
                    a=records[f'c0-{pi:02d}-{context}-{count}-{solver}']
                    b=records[f'c1-{pi:02d}-{context}-{count}-{solver}']
                    for flag in ['source_codes',*family_flag_keys]:
                        bad=np.flatnonzero(a[flag]!=b[flag])
                        if len(bad):source_family_mismatches.append(dict(solver=solver,
                            preparation=pi,context=context,count=count,flag=flag,ancestors=bad.tolist()))
    return dict(readouts=records,naive_controls=controls,naive_instruction=instruction,
        rows=rows,strong_flags=strong,robust_flags=robust,robust_rows=robust_rows,
        solver_decision_mismatches=solver_mismatches,solver_decision_disagreements=len(solver_mismatches),
        source_strong_mismatches=source_mismatches,source_family_mismatches=source_family_mismatches,
        replication='24 new sixteen-progenitor chemical preparations. All cells followed; no preselected target. Inputs, source clocks, cells, descendants, arms and solvers are nested, not independent histories.',
        interpretation='A positive conjunction supports autonomy of regenerated regulatory state choice within the declared permissive receptor-input environments. It does not establish closed-cell self-sufficiency, biological lineage function, complete tissue resolution, physical movement or zygote development.')
