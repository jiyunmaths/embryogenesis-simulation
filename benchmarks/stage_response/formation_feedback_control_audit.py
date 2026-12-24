"""Independent saved-array audit of baseline-matched formation controls.

No producer imports. All cells retain the full four-variable dynamics and a
finite endogenous ligand compartment; the declared interventions clamp only
the indicated production nonlinearity at its progenitor value.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import time

import numpy as np


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def bounds(p):
    return np.array([(p['vsg1']+p['vsg2'])/p['kdg'],
        (p['vsn1']+p['vsn2'])/p['kdn'],
        (p['vsfr1']+p['vsfr2'])/p['kdfr'],1.])


def terms(cfg,x,F):
    """Independent rational rates; arm is third from the end in x."""
    p=cfg['parameters'];G,N,R,E=np.moveaxis(np.asarray(x),-1,0)
    h=lambda v,k,power:v**power/(k**power+v**power)
    ag=h(G,p['Kag2'],p['s']).copy()
    an=h(N,p['Kan'],p['v']).copy()
    initial=np.asarray(cfg['initial_cell'])
    ag[...,2,:,:]=h(initial[0],p['Kag2'],p['s'])
    an[...,2,:,:]=h(initial[1],p['Kan'],p['v'])
    production=[(p['vsg1']*h(E,p['Kag1'],p['r'])+p['vsg2']*ag)/(1+(N/p['Kig'])**p['q']),
        (p['vsn1']/(1+(E/p['Kin1'])**p['u'])+p['vsn2']*an)/(1+(G/p['Kin2'])**p['w']),
        p['vsfr1']/(1+N/p['Kifr'])+p['vsfr2']*h(G,p['Kafr'],1)]
    loss=[p['kdg']*G,p['kdn']*N,p['kdfr']*R]
    dE=p['va']*R*F/(p['Kd']+F)*(1-E)/(p['Ka']+1-E)-p['vin']*E/(p['Ki']+E)
    return production,loss,dE


def ligand_source(cfg,N):
    l=cfg['ligand_parameters']
    q=l['basal']+l['vsf']*N**l['z']/(l['Kaf']**l['z']+N**l['z'])
    initial=cfg['initial_cell'][1]
    q[...,1,:,:]=l['basal']+l['vsf']*initial**l['z']/(l['Kaf']**l['z']+initial**l['z'])
    return q


def band_codes(GN,B):
    g,n=np.moveaxis(np.asarray(GN)/np.asarray(B[:2]),-1,0)
    return np.where((n>=.8)&(g<=.1),0,np.where((g>=.8)&(n<=.1),1,
        np.where((g>=.25)&(n>=.25),2,3)))


def classification(cfg,data):
    codes=band_codes(data['window_GN'],bounds(cfg['parameters']))
    counts=np.stack([(codes==k).sum(-1) for k in range(4)],-1)
    opposing=(counts[...,0]>=2)&(counts[...,1]>=2)
    nearly=opposing&((counts[...,0]+counts[...,1])>=12)
    retained=opposing.all(1)
    return codes,counts,opposing,nearly,retained


def contrast(values):
    values=np.asarray(values,dtype=float)
    mean=float(values.mean());se=float(values.std(ddof=1)/np.sqrt(values.size))
    return dict(mean=mean,standard_error=se,resolved=bool(abs(mean)>=.25 and abs(mean)>2*se))


def sampled_update(cfg,data):
    old,F=data['old_state'],data['old_ligand']
    prod,loss,dE=terms(cfg,old,F)
    dt=np.asarray(data['dt'])[:,None,None,None,None]
    xi=data['last_xi'][:,:,None]
    active=data['last_noise_on'][:,:,None,None,None]
    new=np.empty_like(old)
    for j in range(3):
        new[...,j]=old[...,j]+dt*(prod[j]-loss[j])+np.sqrt(dt*(prod[j]+loss[j])/cfg['omega'])*active*xi[...,j]
    new[...,3]=old[...,3]+dt*dE
    raw=new.copy()
    new=np.maximum(new,0.);new[...,3]=np.minimum(new[...,3],1.)
    q=ligand_source(cfg,old[...,1])
    dF=q.mean(-1,keepdims=True)-cfg['ligand_parameters']['kdf']*F
    return new,F+dt*dF,abs(new-raw)


def audit(root):
    started=time.perf_counter();root=Path(root)
    load=lambda name:json.loads((root/name).read_text())
    cfg,result=load('registration.json'),load('result.json')
    initial=dict(np.load(root/'initial.npz',allow_pickle=False))
    data=dict(np.load(root/'arrays.npz',allow_pickle=False))
    B=bounds(cfg['parameters']);limits=cfg['limits'];P=cfg['populations'];n=cfg['cells']
    checks,numerical=[],[]
    def check(name,value,limit=0.):
        checks.append(dict(name=name,value=float(value),limit=float(limit),
            passed=bool(np.isfinite(value) and value<=limit)))
    def number(name,value,limit):
        numerical.append(dict(name=name,value=float(value),limit=float(limit),
            passed=bool(np.isfinite(value) and value<=limit)))
    check('registration_hash',sha(root/'registration.json')!=result['protocol_sha256'])
    parent=Path(cfg['parent']['root'])
    for name,pin in cfg['parent']['hashes'].items():check('parent/'+name,sha(parent/name)!=pin)
    for name,pin in result['artifact_hashes'].items():check('artifact/'+name,sha(root/name)!=pin)
    repository=Path(__file__).resolve().parents[2]
    for name,pin in load('sources.json').items():
        relative=Path(name)
        if relative.is_absolute():relative=relative.relative_to(repository)
        check('snapshot/'+str(relative),sha(root/'source'/relative)!=pin)
        check('live/'+str(relative),sha(repository/relative)!=pin)
    parent_cfg=json.loads((parent/'registration.json').read_text())
    check('unchanged_cell_parameters',cfg['parameters']!=parent_cfg['parameters'])
    check('unchanged_ligand_parameters',cfg['ligand_parameters']!=parent_cfg['ligand_parameters'])
    check('unchanged_progenitor',cfg['initial_cell']!=parent_cfg['initial_cell'] or cfg['initial_ligand']!=parent_cfg['initial_ligand'])
    check('fixed_arms',cfg['arms']!=['intact','source_constant','self_activation_constant'])
    check('fixed_cohort',P!=24 or n!=16 or cfg['context']!='shared')
    check('fixed_exposure',cfg['omega']!=100. or cfg['noise_stop']!=100. or cfg['duration']!=200.)
    check('fixed_timesteps',cfg['fine_step']!=.000625 or cfg['coarse_factor']!=2)
    check('fixed_readouts',cfg['readout_times']!=[100.,150.,200.] or cfg['readout_window']!=10. or cfg['sample_interval']!=1.)
    check('paired_original_batches',[{k:b[k] for k in ['ids','noise_seed']} for b in cfg['batches']]!=parent_cfg['batches'])
    check('declared_bridge_seeds',[b['bridge_seed'] for b in cfg['batches']]!=list(range(2026114301,2026114305)))
    with np.load(parent/'initial.npz',allow_pickle=False) as old:
        check('parent_initial_x',not np.array_equal(initial['x'],old['x'][0]))
        check('parent_initial_F',not np.array_equal(initial['F'],old['F'][0]))
        check('parent_initial_ids',not np.array_equal(initial['ids'],old['ids']))
    check('initial_x_root',not np.array_equal(initial['x'],np.broadcast_to(cfg['initial_cell'],(P,n,4))))
    check('initial_F_root',not np.array_equal(initial['F'],np.full((P,n),cfg['initial_ligand'])))
    check('initial_total',not np.array_equal(initial['initial_total'],initial['F'].sum(-1)))
    check('all_population_ids',not np.array_equal(initial['ids'],np.arange(P)))
    root_x=np.broadcast_to(cfg['initial_cell'],(3,P,n,4)).copy()
    root_F=np.full((3,P,n),cfg['initial_ligand'])
    root_production,root_loss,root_erk=terms(cfg,root_x,root_F)
    for j,(production,loss) in enumerate(zip(root_production,root_loss)):
        check(f'baseline/production/{j}',max(abs(production[0]-production[1]).max(),abs(production[0]-production[2]).max()),0.)
        check(f'baseline/stationarity/{j}',abs((production-loss)/B[j]).max(),limits['initial_mean'])
    check('baseline/erk_stationarity',abs(root_erk).max(),limits['initial_mean'])
    root_q=ligand_source(cfg,root_x[...,1])
    check('baseline/source',max(abs(root_q[0]-root_q[1]).max(),abs(root_q[0]-root_q[2]).max()),0.)
    check('baseline/ligand_stationarity',abs(root_q.mean(-1,keepdims=True)-cfg['ligand_parameters']['kdf']*root_F).max(),limits['initial_mean'])
    expected_times=np.arange(1.,201.)
    check('observation_times',not np.array_equal(data['times'],expected_times))
    check('case_dimensions',data['state'].shape!=(2,200,3,P,n,4) or data['ligand'].shape!=(2,200,3,P,n))
    expected_dt=np.array([cfg['fine_step'],cfg['fine_step']*2])
    check('steps',not np.array_equal(data['steps'],np.round(cfg['duration']/expected_dt).astype(int)))
    check('timesteps',not np.array_equal(data['dt'],expected_dt))
    check('sampled_finite_physical',not(np.isfinite(data['state']).all() and np.isfinite(data['ligand']).all()
        and (data['state']>=0).all() and (data['state'][...,3]<=1).all() and (data['ligand']>=0).all()))
    # Reconstruct both independent streams in bounded chunks, retaining only
    # the mark-end increments. No stream is advanced during the noise-off chase.
    for batch in cfg['batches']:
        rg=np.random.Generator(np.random.PCG64(batch['noise_seed']))
        bg=np.random.Generator(np.random.PCG64(batch['bridge_seed']))
        ids=batch['ids'];count=len(ids);cursor=0
        for ti,t in enumerate(cfg['readout_times']):
            if t<=cfg['noise_stop']:
                remaining=round(t/expected_dt[1])-cursor
                while remaining:
                    amount=min(remaining,1024)
                    xi=rg.standard_normal((amount,count,n,3));zeta=bg.standard_normal((amount,count,n,3))
                    cursor+=amount;remaining-=amount
                expected=np.stack([(xi[-1]-zeta[-1])/np.sqrt(2.),xi[-1]])
                expected_bridge=zeta[-1]
            else:
                expected=np.zeros((2,count,n,3));expected_bridge=np.zeros((count,n,3))
            actual=np.take(data['last_xi'][:,ti],ids,axis=1)
            check(f'Brownian/{ids[0]}/{t}',not np.array_equal(actual,expected))
            check(f'Bridge/{ids[0]}/{t}',not np.array_equal(data['last_bridge'][ti,ids],expected_bridge))
    check('noise_clock',not np.array_equal(data['last_noise_on'],
        np.broadcast_to(np.asarray(cfg['readout_times'])<=cfg['noise_stop'],(2,3))))
    new,F,correction=sampled_update(cfg,data)
    indices=np.array([99,149,199])
    check('sampled_cell_update',abs(new-data['state'][:,indices]).max(),limits['independent_sample_update'])
    check('sampled_ligand_update',abs(F-data['ligand'][:,indices]).max(),limits['independent_sample_update'])
    for ti,index in enumerate(indices+1):
        check(f'window/{ti}',abs(data['window_GN'][:,ti]-data['block_GN'][:,index-10:index].mean(1)).max(),limits['window_reconstruction'])
    mass=data['ligand'].sum(-1)
    origin=np.broadcast_to(initial['initial_total'],mass.shape)
    scale=np.maximum.reduce([origin,abs(data['production']),abs(data['degradation'])])
    budget=abs(mass-origin-data['production']+data['degradation'])/scale
    check('sampled_budget',budget.max(),limits['relative_ligand_budget'])
    check('sampled_budget_below_record',max(0.,float(budget.max()-data['max_budget'].max())),1e-12)
    check('sampled_shared_spread',np.ptp(data['ligand'],axis=-1).max(),limits['shared_spread'])
    check('constant_source_ligand_from_root',abs(data['ligand'][:,:,1]-cfg['initial_ligand']).max(),limits['shared_spread'])
    check('sampled_projection_below_totals',max(0.,float((correction.sum((1,-2))-data['correction']).max())),1e-12)
    codes,counts,opposing,nearly,retained=classification(cfg,data)
    fractions=counts.mean(-2)/n
    means=(data['window_GN']/B[:2]).mean((-3,-2))
    # Every mismatch is retained as a descriptive result rather than requiring
    # identical stochastic cell paths at distinct Euler-Maruyama step sizes.
    for key,value in [('codes',codes),('opposing',opposing),('retained',retained)]:
        check('reported/'+key,not np.array_equal(result[key],value))
    expected_contrasts={cfg['arms'][ai]:[contrast(retained[ri,0].astype(float)-retained[ri,ai]) for ri in range(2)] for ai in [1,2]}
    check('reported/contrast_names',set(result['contrasts'])!=set(expected_contrasts))
    for name,values in expected_contrasts.items():
        for ri,value in enumerate(values):
            other=result['contrasts'][name][ri]
            check(f'reported/contrast/{name}/{ri}',max(abs(other['mean']-value['mean']),
                abs(other['standard_error']-value['standard_error']),float(other['resolved']!=value['resolved'])),1e-12)
    rows={r['arm']:r for r in result['rows']}
    check('reported/row_arms',set(rows)!=set(cfg['arms']))
    for ai,arm in enumerate(cfg['arms']):
        for ri in range(2):
            row=rows[arm]['steps'][ri];prefix=f'reported/row/{arm}/{ri}/'
            check(prefix+'retained_count',row['retained_count']!=int(retained[ri,ai].sum()))
            check(prefix+'retained_fraction',abs(row['retained_fraction']-retained[ri,ai].mean()),1e-12)
            check(prefix+'opposing_counts',not np.array_equal(row['opposing_counts'],opposing[ri,:,ai].sum(-1)))
            check(prefix+'nearly_resolved_counts',not np.array_equal(row['nearly_resolved_counts'],nearly[ri,:,ai].sum(-1)))
            check(prefix+'band_fractions',abs(np.asarray(row['band_fractions'])-fractions[ri,:,ai]).max(),1e-12)
            check(prefix+'mean_GN',abs(np.asarray(row['mean_GN'])-means[ri,:,ai]).max(),1e-12)
            sd=(data['window_GN'][ri,:,ai]/B[:2]).std(-2).mean(-2)
            check(prefix+'dispersion',abs(np.asarray(row['mean_cell_GN_sd'])-sd).max(),1e-12)
            transitions=np.zeros((P,4,4),dtype=int)
            for pi in range(P):np.add.at(transitions[pi],(codes[ri,0,ai,pi],codes[ri,-1,ai,pi]),1)
            check(prefix+'transitions',not np.array_equal(row['transitions_100_to_200'],transitions))
    band_mismatches=[dict(time=cfg['readout_times'][ti],arm=cfg['arms'][ai],population_id=int(data['ids'][pi]),
        cell=int(cell),fine_code=int(codes[0,ti,ai,pi,cell]),coarse_code=int(codes[1,ti,ai,pi,cell]))
        for ti,ai,pi,cell in np.argwhere(codes[0]!=codes[1])]
    retained_mismatches=[dict(arm=cfg['arms'][ai],population_id=int(data['ids'][pi]),
        fine=bool(retained[0,ai,pi]),coarse=bool(retained[1,ai,pi])) for ai,pi in np.argwhere(retained[0]!=retained[1])]
    check('reported/band_mismatches',result['mismatches']['cell_bands']!=band_mismatches)
    check('reported/retained_mismatches',result['mismatches']['retained_preparations']!=retained_mismatches)
    replay={}
    with np.load(parent/'arrays.npz',allow_pickle=False) as old:
        for key in ['state','ligand','block_GN','production','degradation']:
            expected=old[key][0,:,0,2,0]
            observed=data[key][1,:,0]
            replay[key]=float(abs(observed-expected).max())
            check('parent_replay/'+key,not np.array_equal(observed,expected))
        for key in ['window_GN','old_state','old_ligand']:
            expected=old[key][0,1:,0,2,0]
            observed=data[key][1,:,0]
            replay[key]=float(abs(observed-expected).max())
            check('parent_replay/'+key,not np.array_equal(observed,expected))
        for key in ['hits','correction','upper_hits']:
            expected=old[key][0,0,2,0]
            observed=data[key][1,0]
            replay[key]=float(abs(observed-expected).max())
            check('parent_replay/'+key,not np.array_equal(observed,expected))
        check('parent_replay/last_xi',not np.array_equal(data['last_xi'][1],old['last_xi'][0,1:]))
        check('parent_replay/noise_clock',not np.array_equal(data['last_noise_on'][1],old['last_noise_on'][0,1:]))
    # Deterministic qualification uses only the declared off-root numerical
    # subset. It is not an additional scientific formation preparation.
    deterministic_initial=dict(np.load(root/'deterministic_initial.npz',allow_pickle=False))
    deterministic=dict(np.load(root/'deterministic.npz',allow_pickle=False))
    check('reference/source_amplitude',cfg['references']['initial_amplitude_index']!=2)
    check('reference/populations',cfg['references']['population_ids']!=[0,1])
    check('reference/methods',cfg['references']['methods']!=['BDF','Radau'])
    with np.load(parent/'initial.npz',allow_pickle=False) as source:
        check('reference/initial_x',not np.array_equal(deterministic_initial['x'],source['x'][2,:2]))
        check('reference/initial_F',not np.array_equal(deterministic_initial['F'],source['F'][2,:2]))
    check('reference/initial_ids',not np.array_equal(deterministic_initial['ids'],[0,1]))
    check('reference/initial_total',not np.array_equal(deterministic_initial['initial_total'],deterministic_initial['F'].sum(-1)))
    check('reference/no_stochastic_input',np.count_nonzero(deterministic['last_xi'])+np.count_nonzero(deterministic['last_bridge'])+np.count_nonzero(deterministic['last_noise_on']))
    refnew,refF,_=sampled_update(cfg,deterministic)
    check('reference/sampled_cell_update',abs(refnew-deterministic['state'][:,indices]).max(),limits['independent_sample_update'])
    check('reference/sampled_ligand_update',abs(refF-deterministic['ligand'][:,indices]).max(),limits['independent_sample_update'])
    for ti,index in enumerate(indices+1):
        check(f'reference/window/{ti}',abs(deterministic['window_GN'][:,ti]-deterministic['block_GN'][:,index-10:index].mean(1)).max(),limits['window_reconstruction'])
    references=load('references.json')
    lookup={(r['population_id'],r['arm'],r['method']):r for r in references}
    expected={(pi,arm,method) for pi in [0,1] for arm in cfg['arms'] for method in ['BDF','Radau']}
    check('reference/coverage',set(lookup)!=expected or len(references)!=len(expected))
    state_scales=np.r_[np.tile(B,n),np.full(n,cfg['initial_ligand'])]
    quad_scales=np.r_[np.tile(B[:2],n)*cfg['duration'],np.full(2,n*cfg['initial_ligand']*cfg['duration'])]
    reference_path_errors=np.zeros(2);reference_window_errors=np.zeros(2)
    reference_solver=reference_budget=reference_solver_amounts=0.
    for key,row in lookup.items():
        pi,arm,method=key;ai=cfg['arms'].index(arm)
        check('reference/success/'+str(key),not row['success'])
        check('reference/times/'+str(key),not np.array_equal(row['times'],np.r_[0.,expected_times]))
        y=np.asarray(row['state'])
        check('reference/finite/'+str(key),not np.isfinite(y).all())
        check('reference/shape/'+str(key),y.shape!=(201,7*n+2))
        expected_initial=np.r_[deterministic_initial['x'][pi].ravel(),deterministic_initial['F'][pi],np.zeros(2*n+2)]
        check('reference/full_initial/'+str(key),not np.array_equal(y[0],expected_initial))
        observed=np.concatenate([deterministic['state'][:,:,ai,pi].reshape(2,200,4*n),deterministic['ligand'][:,:,ai,pi]],-1)
        for ri in range(2):
            reference_path_errors[ri]=max(reference_path_errors[ri],float(abs((observed[ri]-y[1:,:5*n])/state_scales).max()))
        for ti,t in enumerate(cfg['readout_times']):
            end=round(t);begin=round(t-cfg['readout_window'])
            window=((y[end,5*n:7*n]-y[begin,5*n:7*n])/cfg['readout_window']).reshape(n,2)
            for ri in range(2):reference_window_errors[ri]=max(reference_window_errors[ri],float(abs((deterministic['window_GN'][ri,ti,ai,pi]-window)/B[:2]).max()))
        other=np.asarray(lookup[(pi,arm,'Radau' if method=='BDF' else 'BDF')]['state'])
        reference_solver=max(reference_solver,float(abs((y[:,:7*n]-other[:,:7*n])/np.r_[state_scales,quad_scales[:-2]]).max()))
        reference_solver_amounts=max(reference_solver_amounts,float(abs((y[:,-2:]-other[:,-2:])/quad_scales[-2:]).max()))
        origin=float(deterministic_initial['initial_total'][pi])
        scale=np.maximum.reduce([np.full(len(y),origin),abs(y[:,-2]),abs(y[:,-1])])
        reference_budget=max(reference_budget,float((abs(y[:,4*n:5*n].sum(-1)-origin-y[:,-2]+y[:,-1])/scale).max()))
    number('reference_saved_budget',reference_budget,limits['relative_ligand_budget'])
    check('reference_solver_amounts',reference_solver_amounts,limits['reference_solver_difference'])
    expected_numeric=[]
    def expected(name,value,limit=0.):expected_numeric.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(np.isfinite(value) and value<=limit)))
    expected('finite_physical',not data['all_physical'].all())
    expected('initial_mean',abs(initial['x'].mean(-2)-cfg['initial_cell']).max(),limits['initial_mean'])
    initial_codes=band_codes(initial['x'][...,:2],B)
    expected('no_initial_opposing_band_cells',((initial_codes==0)|(initial_codes==1)).sum())
    for key,limit in [('max_budget','relative_ligand_budget'),('max_shared','shared_spread'),('max_transport','transport_sum')]:expected(key,data[key].max(),limits[limit])
    expected('timestep_band_fractions',abs(fractions[0]-fractions[1]).max(),limits['fine_coarse_band_fraction'])
    expected('timestep_mean_GN',abs(means[0]-means[1]).max(),limits['fine_coarse_mean_GN'])
    expected('timestep_retained_fraction',abs(retained[0].mean(-1)-retained[1].mean(-1)).max(),limits['retained_fraction_step_difference'])
    expected('timestep_contrast_decisions',sum(v[0]['resolved']!=v[1]['resolved'] for v in expected_contrasts.values()),limits['paired_decision_disagreements'])
    hits=data['hits']/data['steps'][:,None,None,None]/n
    rate=data['correction']/n/cfg['duration']/B
    expected('projection_hit_fraction',hits.max(),limits['projection_hit_fraction'])
    expected('normalized_projection_rate',rate.max(),limits['normalized_projection_rate'])
    producer_replay={}
    for key in ['state','ligand','block_GN','production','degradation','window_GN','hits','correction','upper_hits']:
        expected('parent_bitwise_replay/'+key,replay[key]!=0.)
        producer_replay[key]=bool(replay[key]==0.)
    check('reported/parent_replay',result['parent_replay']!=producer_replay)
    expected('deterministic_physical',not deterministic['all_physical'].all())
    expected('deterministic_projection',abs(deterministic['correction']).max())
    expected('deterministic_budget',deterministic['max_budget'].max(),limits['relative_ligand_budget'])
    for key,row in lookup.items():
        expected('reference_success/'+str(key),not row['success'])
        pi,arm,method=key
        init=np.r_[deterministic_initial['x'][pi].ravel(),deterministic_initial['F'][pi],np.zeros(2*n+2)]
        expected('reference_initial/'+str(key),abs(np.asarray(row['state'])[0]-init).max())
    expected('reference_coverage',set(lookup)!={(pi,arm,method) for pi in [0,1] for arm in cfg['arms'] for method in ['BDF','Radau']})
    expected('deterministic_reference_paths',reference_path_errors.max(),limits['reference_endpoint'])
    expected('deterministic_reference_windows',reference_window_errors.max(),limits['reference_endpoint'])
    expected('reference_solver_difference',reference_solver,limits['reference_solver_difference'])
    expected('reference_budget',reference_budget,limits['relative_ligand_budget'])
    produced={c['name']:c for c in result['checks']}
    check('numerical_gate_names',set(produced)!=set(c['name'] for c in expected_numeric))
    for c in expected_numeric:
        other=produced[c['name']]
        check('reported/numerical/'+c['name'],max(abs(c['value']-other['value']),abs(c['limit']-other['limit']),
            float(c['passed']!=other['passed'])),1e-12)
    numerical.extend(expected_numeric)
    numeric_pass=all(c['passed'] for c in expected_numeric)
    check('reported/numerical_pass',result['numerical_pass']!=numeric_pass)
    check('reported/reference_count',result['reference_count']!=12)
    check('reported/reference_path_errors',abs(np.asarray(result['reference_path_error_by_step'])-reference_path_errors).max(),1e-12)
    check('reported/reference_window_errors',abs(np.asarray(result['reference_window_error_by_step'])-reference_window_errors).max(),1e-12)
    check('reported/reference_solver_difference',abs(result['reference_solver_difference']-reference_solver),1e-12)
    check('reported/projection_hit_fraction',abs(result['projection']['max_hit_fraction']-hits.max()),1e-12)
    check('reported/projection_rate',abs(result['projection']['max_normalized_rate']-rate.max()),1e-12)
    check('reported/projection_hits',not np.array_equal(result['projection']['hits'],data['hits'].sum((1,2))))
    check('reported/upper_bound_exceedances',not np.array_equal(result['projection']['upper_bound_exceedances'],data['upper_hits'].sum((1,2))))
    check('reported/complete',not result['complete'])
    check('reported/population_ids',result['population_ids']!=list(range(P)))
    check('reported/no_new_histories',result['new_developmental_histories']!=0)
    return dict(version='formation-feedback-control-independent-audit-v1',
        passed=all(c['passed'] for c in checks),numerical_pass=all(c['passed'] for c in numerical),
        qualified=all(c['passed'] for c in checks) and all(c['passed'] for c in numerical),
        checks=checks,numerical_checks=numerical,result_sha256=sha(root/'result.json'),
        elapsed_seconds=time.perf_counter()-started,
        limitations='Independent saved-update, Brownian-bridge, budget, parent-replay and readout reconstruction; unsaved all-step maxima and projection totals remain producer records. No new integrations or biological identity validation.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root');args=parser.parse_args()
    result=audit(args.root)
    (Path(args.root)/'independent_audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(passed=result['passed'],numerical_pass=result['numerical_pass'],qualified=result['qualified'],
        checks=len(result['checks']),failed=[c for c in result['checks']+result['numerical_checks'] if not c['passed']])))
    raise SystemExit(0 if result['passed'] else 1)
