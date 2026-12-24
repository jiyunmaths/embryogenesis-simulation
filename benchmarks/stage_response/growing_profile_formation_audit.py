"""Independent audit of one prescribed division during noisy profile formation.

No producer imports. Capacities and one imposed partition event are bookkeeping
assumptions; qualified formation does not imply autonomous biological identity.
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
    return np.array([(p['vsg1']+p['vsg2'])/p['kdg'],(p['vsn1']+p['vsn2'])/p['kdn'],
        (p['vsfr1']+p['vsfr2'])/p['kdfr'],1.])


def terms(p,x,F):
    G,N,R,E=np.moveaxis(np.asarray(x),-1,0)
    h=lambda v,k,power:v**power/(k**power+v**power)
    production=[(p['vsg1']*h(E,p['Kag1'],p['r'])+p['vsg2']*h(G,p['Kag2'],p['s']))/(1+(N/p['Kig'])**p['q']),
        (p['vsn1']/(1+(E/p['Kin1'])**p['u'])+p['vsn2']*h(N,p['Kan'],p['v']))/(1+(G/p['Kin2'])**p['w']),
        p['vsfr1']/(1+N/p['Kifr'])+p['vsfr2']*h(G,p['Kafr'],1)]
    loss=[p['kdg']*G,p['kdn']*N,p['kdfr']*R]
    dE=p['va']*R*F/(p['Kd']+F)*(1-E)/(p['Ka']+1-E)-p['vin']*E/(p['Ki']+E)
    return production,loss,dE


def source(l,N):
    return l['basal']+l['vsf']*N**l['z']/(l['Kaf']**l['z']+N**l['z'])


def step(cfg,x,F,capacities,dt,xi,noise_on):
    """One independently reconstructed concentration EM and finite-pool step."""
    capacities=np.asarray(capacities);production,loss,dE=terms(cfg['parameters'],x,F)
    new=np.empty_like(x)
    for j in range(3):
        new[...,j]=x[...,j]+dt*(production[j]-loss[j])
        if noise_on:new[...,j]+=np.sqrt(dt*(production[j]+loss[j])/(cfg['omega']*capacities))*xi[...,j]
    new[...,3]=x[...,3]+dt*dE
    raw=new.copy();new=np.maximum(new,0.);new[...,3]=np.minimum(new[...,3],1.)
    q=source(cfg['ligand_parameters'],x[...,1])
    average=np.sum(q*capacities,axis=-1,keepdims=True)/capacities.sum()
    ligand=F+dt*(average-cfg['ligand_parameters']['kdf']*F)
    return new,ligand,abs(new-raw)


def rotate_daughter_noise(xi,eta,f=.45):
    """Orthogonal sibling decomposition; preserves maternal amount noise."""
    a=np.sqrt(f);b=np.sqrt(1-f)
    children=np.stack([a*xi+b*eta,b*xi-a*eta],axis=-2)
    return children.reshape(xi.shape[:-2]+(2*xi.shape[-2],xi.shape[-1]))


def band_codes(GN,B):
    g,n=np.moveaxis(np.asarray(GN)/np.asarray(B[:2]),-1,0)
    return np.where((n>=.8)&(g<=.1),0,np.where((g>=.8)&(n<=.1),1,
        np.where((g>=.25)&(n>=.25),2,3)))


def band_capacity(codes,capacities):
    return np.stack([np.sum((codes==k)*capacities,axis=-1) for k in range(4)],axis=-1)


def paired(values):
    values=np.asarray(values,dtype=float)
    mean=float(values.mean());se=float(values.std(ddof=1)/np.sqrt(len(values)))
    return dict(mean=mean,standard_error=se,resolved=bool(abs(mean)>=.25 and abs(mean)>2*se))


def classification(cfg,data,arm):
    """Capacity-based primary patterning; raw and family counts descriptive."""
    B=bounds(cfg['parameters']);mothers=cfg['cells']
    capacities=np.ones(mothers) if arm=='undivided' else np.tile(cfg['daughter_fractions'],mothers)
    family=np.arange(mothers) if arm=='undivided' else np.repeat(np.arange(mothers),2)
    GN=data[arm+'_window_GN']/B[:2];codes=band_codes(data[arm+'_window_GN'],B)
    counts=np.stack([(codes==k).sum(-1) for k in range(4)],axis=-1)
    amounts=band_capacity(codes,capacities)
    opposing=(amounts[...,0]>=2.)&(amounts[...,1]>=2.)
    raw_opposing=(counts[...,0]>=2)&(counts[...,1]>=2)
    all_N=np.stack([(codes[...,family==i]==0).all(-1) for i in range(mothers)],axis=-1)
    all_G=np.stack([(codes[...,family==i]==1).all(-1) for i in range(mothers)],axis=-1)
    family_opposing=(all_N.sum(-1)>=2)&(all_G.sum(-1)>=2)
    mean=np.sum(GN*capacities[None,None,None,:,None],axis=-2)/capacities.sum()
    sd=np.sqrt(np.sum((GN-mean[...,None,:])**2*capacities[None,None,None,:,None],axis=-2)/capacities.sum())
    pre_codes=band_codes(data['pre_window_GN'],B)
    pre_counts=np.stack([(pre_codes==k).sum(-1) for k in range(4)],axis=-1)
    preexisting=(pre_counts[...,0]>=2)&(pre_counts[...,1]>=2)
    instant_codes=band_codes(data['event_before_state'][...,:2],B)
    instant_counts=np.stack([(instant_codes==k).sum(-1) for k in range(4)],axis=-1)
    instant_opposing=(instant_counts[...,0]>=2)&(instant_counts[...,1]>=2)
    retained=opposing.all(1)
    observed=np.concatenate([preexisting[:,None],opposing],axis=1)
    first=np.full(retained.shape,-1.)
    for ti,t in enumerate([cfg['division_time'],*cfg['readout_times']]):
        choose=(first<0)&observed[:,ti];first[choose]=t
    return dict(codes=codes,counts=counts,capacity_amounts=amounts,
        capacity_fractions=amounts/capacities.sum(),unweighted_fractions=counts/len(capacities),
        weighted_mean_GN=mean,unweighted_mean_GN=GN.mean(-2),weighted_cell_GN_sd=sd,
        unweighted_cell_GN_sd=GN.std(-2),capacity_opposing=opposing,raw_opposing=raw_opposing,
        all_N=all_N,all_G=all_G,family_opposing=family_opposing,retained_capacity=retained,
        preexisting=preexisting,instant_preexisting=instant_opposing,
        maintenance=retained&preexisting,new_formation=retained&~preexisting,
        first_observed_opposing=first)


def numerical_reconstruction(cfg,initial,data,det_initial,deterministic,refs,parent):
    """Reconstruct the registered numerical decisions and report metadata.

    This routine imports neither the model kernel nor its summary functions.
    Stored all-step maxima are checked as records, separately from the sampled
    conservation and update reconstruction in :func:`audit`.
    """
    checks=[];B=bounds(cfg['parameters']);lim=cfg['limits'];N=cfg['cells']
    duration,event=cfg['duration'],cfg['division_time']
    def gate(name,value,limit=0.):
        checks.append(dict(name=name,value=float(value),limit=float(limit),
            passed=bool(np.isfinite(value) and value<=limit)))
    gate('initial_exact_root',abs(initial['x']-cfg['initial_cell']).max(),lim['initial_mean'])
    gate('initial_ligand_root',abs(initial['F']-cfg['initial_ligand']).max(),lim['initial_mean'])
    gate('no_initial_opposing_band_cells',np.isin(band_codes(initial['x'][...,:2],B),[0,1]).sum())
    for arm in cfg['arms']:gate('capacity_total_'+arm,abs(data['capacities_'+arm].sum()-N),lim['event_conservation'])
    replay={}
    for field in ['state','ligand','block_GN','production','degradation']:
        replay[field]=bool(np.array_equal(np.concatenate([data['prefix_'+field],data['undivided_'+field]],axis=1),parent[field][:,:,0]))
    for field in ['window_GN','old_state','old_ligand']:
        replay[field]=bool(np.array_equal(data['undivided_'+field],parent[field][:,:,0]))
    replay['last_xi']=bool(np.array_equal(data['undivided_last_xi'],parent['last_xi']))
    replay['coarse_xi']=bool(np.array_equal(data['coarse_xi'],parent['last_xi'][1]))
    replay['temporal_bridge']=bool(np.array_equal(data['temporal_bridge'],parent['last_bridge']))
    for field in ['hits','correction','upper_hits']:
        replay[field]=bool(np.array_equal(data['undivided_'+field],parent[field][:,0]))
    for field,ok in replay.items():gate('baseline_bitwise/'+field,not ok)
    for field in ['state','F','integral_GN']:
        before,after=data['event_before_'+field],data['event_after_'+field]
        gate('event_copy/'+field,not np.array_equal(after,np.repeat(before,2,axis=2)))
        error=0.
        for mother in range(N):
            a=after[:,:,2*mother];b=after[:,:,2*mother+1]
            error=max(error,float(abs(cfg['daughter_fractions'][0]*a+cfg['daughter_fractions'][1]*b-before[:,:,mother]).max()))
        gate('event_per_mother_conservation/'+field,error,lim['event_conservation'])
    for field in ['P','D']:gate('event_copy/'+field,not np.array_equal(data['event_after_'+field],data['event_before_'+field]))
    core={arm:classification(cfg,data,arm) for arm in cfg['arms']};projection={}
    for arm in cfg['arms']:
        cell_time=N*duration if arm=='undivided' else N*event+2*N*(duration-event)
        noise_time=N*cfg['noise_stop'] if arm=='undivided' else N*event+2*N*(cfg['noise_stop']-event)
        gate(arm+'/cell_time',abs(data[arm+'_cell_time']-cell_time).max(),lim['event_conservation'])
        gate(arm+'/noise_cell_time',abs(data[arm+'_noise_cell_time']-noise_time).max(),lim['event_conservation'])
        gate(arm+'/cell_steps',abs(data[arm+'_cell_steps']-cell_time/data['dt']).max())
        gate(arm+'/capacity_steps',abs(data[arm+'_capacity_steps']-N*duration/data['dt']).max(),lim['event_conservation'])
        gate(arm+'/physical',not data[arm+'_all_physical'].all())
        for field,limit in [('max_budget','relative_ligand_budget'),('max_shared','shared_spread'),('max_transport','transport_sum')]:
            gate(arm+'/'+field,data[arm+'_'+field].max(),lim[limit])
        hit=data[arm+'_hits']/data[arm+'_cell_steps'][:,None,None]
        rate=data[arm+'_correction']/data[arm+'_cell_time'][:,None,None]/B
        gate(arm+'/projection_hit_fraction',hit.max(),lim['projection_hit_fraction'])
        gate(arm+'/normalized_projection_rate',rate.max(),lim['normalized_projection_rate'])
        proj=dict(max_hit_fraction=float(hit.max()),max_normalized_rate=float(rate.max()),
            actual_cell_time=data[arm+'_cell_time'].tolist(),actual_cell_steps=data[arm+'_cell_steps'].tolist(),
            class_capacities=data[arm+'_class_capacities'][0].tolist())
        for reported,field in [('hits','hits'),('weighted_hits','weighted_hits'),('noise_hits','noise_hits'),('upper_bound_exceedances','upper_hits'),
                ('postclass_hits','class_hits'),('postclass_correction','class_correction'),('postclass_noise_hits','class_noise_hits'),('postclass_noise_correction','class_noise_correction')]:
            proj[reported]=data[arm+'_'+field].sum(1).tolist()
        for field in ['cell_steps','cell_time','noise_cell_steps','noise_cell_time']:
            proj['postclass_'+field]=data[arm+'_class_'+field].tolist()
        projection[arm]=proj
        for key in ['capacity_fractions','unweighted_fractions','weighted_mean_GN','unweighted_mean_GN']:
            average=core[arm][key].mean(2)
            gate(arm+'/timestep_'+key,abs(average[0]-average[1]).max(),lim['fine_coarse_mean_GN'] if 'mean_GN' in key else lim['fine_coarse_band_fraction'])
        retained=core[arm]['retained_capacity']
        gate(arm+'/timestep_retained_fraction',abs(retained[0].mean()-retained[1].mean()),lim['retained_fraction_step_difference'])
        inherited=lambda field: data['prefix_'+field] if arm=='undivided' else np.repeat(data['prefix_'+field],2,axis=3)
        block=np.concatenate([inherited('block_GN'),data[arm+'_block_GN']],axis=1)
        integral=np.concatenate([inherited('integral_GN'),data[arm+'_integral_GN']],axis=1)
        gate(arm+'/integral_reconstruction',abs((integral-np.cumsum(block*cfg['sample_interval'],axis=1))/B[:2]/duration).max(),lim['integral_window_reconstruction'])
        for ti,t in enumerate(cfg['readout_times']):
            start=round((t-cfg['readout_window'])/cfg['sample_interval']);end=round(t/cfg['sample_interval'])
            direct=block[:,start:end].mean(1)
            gate(arm+'/window_reconstruction/'+str(t),abs((direct-data[arm+'_window_GN'][:,ti])/B[:2]).max(),lim['window_reconstruction'])
            window=(integral[:,end-1]-integral[:,start-1])/cfg['readout_window']
            gate(arm+'/integral_window/'+str(t),abs((window-data[arm+'_window_GN'][:,ti])/B[:2]).max(),lim['integral_window_reconstruction'])
        for field in ['hits','correction','noise_hits','noise_correction']:
            post=data[arm+'_'+field]-data['prefix_'+field]
            err=abs(data[arm+'_class_'+field].sum(2)-post)/np.maximum(1.,abs(post))
            gate(arm+'/class_sum/'+field,err.max(),0. if 'hits' in field else lim['projection_accounting_relative'])
    decisions=[paired(core['divided']['retained_capacity'][ri].astype(float)-core['undivided']['retained_capacity'][ri]) for ri in range(2)]
    gate('timestep_paired_decision',decisions[0]['resolved']!=decisions[1]['resolved'])
    for field,event_field in [('state','state'),('ligand','F'),('integral_GN','integral_GN'),('production','P'),('degradation','D')]:
        gate('event_prefix_sample/'+field,not np.array_equal(data['prefix_'+field][:,-1],data['event_before_'+event_field]))
    path_error=np.zeros(2);window_error=np.zeros(2);lift_error=np.zeros(2);lookup={}
    for row in refs:
        key=(row['population_id'],row['method']);gate('reference_success/'+str(key),not row['success'])
        if not row['success']:continue
        y=np.asarray(row['state']);times=np.r_[0.,data['prefix_times'],data['post_times']]
        if y.shape!=(len(times),7*N+2) or not np.isfinite(y).all() or not np.array_equal(row['times'],times):
            gate('reference_content/'+str(key),1.);continue
        if key in lookup:gate('reference_duplicate/'+str(key),1.)
        lookup[key]=y;pi=key[0]
        expected=np.r_[det_initial['x'][pi].ravel(),det_initial['F'][pi],np.zeros(2*N+2)]
        gate('reference_initial/'+str(key),abs(y[0]-expected).max())
        for arm in cfg['arms']:
            family=np.arange(N) if arm=='undivided' else np.repeat(np.arange(N),2)
            x=np.concatenate([deterministic['prefix_state'][:,:,pi][:,:,family],deterministic[arm+'_state'][:,:,pi]],axis=1)
            F=np.concatenate([deterministic['prefix_ligand'][:,:,pi][:,:,family],deterministic[arm+'_ligand'][:,:,pi]],axis=1)
            target_x=y[1:,:4*N].reshape(-1,N,4)[:,family];target_F=y[1:,4*N:5*N][:,family]
            for ri in range(2):path_error[ri]=max(path_error[ri],float(abs((x[ri]-target_x)/B).max()),float(abs((F[ri]-target_F)/cfg['initial_ligand']).max()))
            for ti,t in enumerate(cfg['readout_times']):
                start=round((t-cfg['readout_window'])/cfg['sample_interval']);end=round(t/cfg['sample_interval'])
                target=((y[end,5*N:7*N]-y[start,5*N:7*N])/cfg['readout_window']).reshape(N,2)[family]
                for ri in range(2):window_error[ri]=max(window_error[ri],float(abs((deterministic[arm+'_window_GN'][ri,ti,pi]-target)/B[:2]).max()))
        origin=det_initial['initial_total'][pi];prod,deg=y[:,-2],y[:,-1]
        budget=abs(y[:,4*N:5*N].sum(-1)-origin-prod+deg)/np.maximum.reduce([np.full(len(y),origin),abs(prod),abs(deg)])
        gate('reference_budget/'+str(key),budget.max(),lim['relative_ligand_budget'])
    expected={(pi,m) for pi in cfg['references']['population_ids'] for m in cfg['references']['methods']}
    gate('reference_coverage',set(lookup)!=expected)
    solver_error=0.;scale=np.r_[np.tile(B,N),np.full(N,cfg['initial_ligand']),np.tile(B[:2],N)*duration]
    for pi in cfg['references']['population_ids']:
        if all((pi,method) in lookup for method in ['BDF','Radau']):
            solver_error=max(solver_error,float(abs((lookup[(pi,'BDF')][:,:7*N]-lookup[(pi,'Radau')][:,:7*N])/scale).max()))
    for ri in range(2):
        for field,normalizer in [('state',B),('ligand',cfg['initial_ligand']),('integral_GN',B[:2]*duration)]:
            target=np.repeat(deterministic['undivided_'+field][ri],2,axis=2)
            lift_error[ri]=max(lift_error[ri],float(abs((deterministic['divided_'+field][ri]-target)/normalizer).max()))
        gate('deterministic_lift/'+str(ri),lift_error[ri],lim['copy_reference_lift'])
    for arm in cfg['arms']:
        gate('deterministic_physical/'+arm,not deterministic[arm+'_all_physical'].all())
        gate('deterministic_projection/'+arm,abs(deterministic[arm+'_correction']).max())
        gate('deterministic_budget/'+arm,deterministic[arm+'_max_budget'].max(),lim['relative_ligand_budget'])
    gate('reference_paths',path_error.max(),lim['reference_endpoint'])
    gate('reference_windows',window_error.max(),lim['reference_endpoint'])
    gate('reference_solver_difference',solver_error,lim['reference_solver_difference'])
    return checks,dict(baseline_replay=replay,reference_count=len(refs),
        reference_path_error_by_step=path_error.tolist(),reference_window_error_by_step=window_error.tolist(),
        reference_solver_difference=solver_error,deterministic_lift_error_by_step=lift_error.tolist(),projection=projection)


def audit(root):
    started=time.perf_counter();root=Path(root)
    load=lambda name:json.loads((root/name).read_text())
    cfg,result=load('registration.json'),load('result.json')
    initial=dict(np.load(root/'initial.npz',allow_pickle=False));data=dict(np.load(root/'arrays.npz',allow_pickle=False))
    B=bounds(cfg['parameters']);limits=cfg['limits'];P=cfg['populations'];N=cfg['cells']
    checks,numerical=[],[]
    def check(name,value,limit=0.):
        checks.append(dict(name=name,value=float(value),limit=float(limit),
            passed=bool(np.isfinite(value) and value<=limit)))
    def number(name,value,limit):
        numerical.append(dict(name=name,value=float(value),limit=float(limit),
            passed=bool(np.isfinite(value) and value<=limit)))
    check('registration_hash',sha(root/'registration.json')!=result['protocol_sha256'])
    for label in ['parent','baseline']:
        for name,pin in cfg[label]['hashes'].items():check(label+'/'+name,sha(Path(cfg[label]['root'])/name)!=pin)
    for name,pin in result['artifact_hashes'].items():check('artifact/'+name,sha(root/name)!=pin)
    repository=Path(__file__).resolve().parents[2]
    sources=load('sources.json')
    check('snapshot/includes_kernel_test','tests/test_growing_profile_kernel.py' not in sources)
    for name,pin in sources.items():
        relative=Path(name)
        if relative.is_absolute():relative=relative.relative_to(repository)
        check('snapshot/'+str(relative),sha(root/'source'/relative)!=pin)
        check('live/'+str(relative),sha(repository/relative)!=pin)
    baseline=Path(cfg['baseline']['root']);base_cfg=json.loads((baseline/'registration.json').read_text())
    check('qualified_baseline',not(json.loads((baseline/'result.json').read_text())['numerical_pass'] and json.loads((baseline/'independent_audit.json').read_text())['qualified']))
    for key in ['parameters','ligand_parameters','initial_cell','initial_ligand','omega','fine_step','coarse_factor','readout_times','duration','noise_stop','sample_interval','readout_window']:
        check('unchanged/'+key,cfg[key]!=base_cfg[key])
    check('bounded_cohort',P!=24 or N!=16 or cfg['arms']!=['undivided','divided'])
    check('bounded_event',cfg['division_time']!=50. or cfg['daughter_fractions']!=[.45,.55])
    check('old_random_streams',[{k:b[k] for k in ['ids','noise_seed','bridge_seed']} for b in cfg['batches']]!=base_cfg['batches'])
    check('branch_streams',[b['branch_seed'] for b in cfg['batches']]!=list(range(2026116301,2026116305)) or [b['branch_bridge_seed'] for b in cfg['batches']]!=list(range(2026117301,2026117305)))
    with np.load(baseline/'initial.npz',allow_pickle=False) as source:
        for name in ['x','F','initial_total','ids']:check('initial/'+name,not np.array_equal(initial[name],source[name]))
    check('initial_root',not np.array_equal(initial['x'],np.broadcast_to(cfg['initial_cell'],(P,N,4))))
    check('initial_population_ids',not np.array_equal(initial['ids'],np.arange(P)))
    expected_dt=np.array([cfg['fine_step'],cfg['fine_step']*2])
    check('timesteps',not np.array_equal(data['dt'],expected_dt))
    check('prefix_clock',not np.array_equal(data['prefix_times'],np.arange(1.,51.)))
    check('post_clock',not np.array_equal(data['post_times'],np.arange(51.,201.)))
    capacities={'prefix':np.ones(N),'undivided':np.ones(N),'divided':np.tile([.45,.55],N)}
    family=np.repeat(np.arange(N),2)
    for arm in ['undivided','divided']:check('capacities/'+arm,not np.array_equal(data['capacities_'+arm],capacities[arm]))
    check('daughter_families',not np.array_equal(data['family_divided'],family))
    for stage in ['prefix','undivided','divided']:
        v=capacities[stage];S=50 if stage=='prefix' else 150
        x,F=data[stage+'_state'],data[stage+'_ligand']
        check(stage+'/shape',x.shape!=(2,S,P,len(v),4) or F.shape!=(2,S,P,len(v)))
        check(stage+'/sampled_physical',not(np.isfinite(x).all() and np.isfinite(F).all() and(x>=0).all() and(F>=0).all() and(x[...,3]<=1).all()))
        check(stage+'/shared_ligand',np.ptp(F,axis=-1).max(),limits['shared_spread'])
        amount=np.sum(F*v,axis=-1);production=data[stage+'_production'];degradation=data[stage+'_degradation']
        origin=np.broadcast_to(initial['initial_total'],amount.shape)
        scale=np.maximum.reduce([origin,abs(production),abs(degradation)])
        budget=abs(amount-origin-production+degradation)/scale
        check(stage+'/sampled_budget',budget.max(),limits['relative_ligand_budget'])
        check(stage+'/budget_below_record',max(0.,float(budget.max()-data[stage+'_max_budget'].max())),1e-12)
        integral=data[stage+'_integral_GN']
        start=np.zeros_like(integral[:,:1]) if stage=='prefix' else data['event_'+('after' if stage=='divided' else 'before')+'_integral_GN'][:,None]
        from_integral=np.diff(np.concatenate([start,integral],axis=1),axis=1)/cfg['sample_interval']
        check(stage+'/block_from_integral',abs((from_integral-data[stage+'_block_GN'])/B[:2]).max(),limits['integral_window_reconstruction'])
    for field,key in [('state','state'),('F','ligand'),('integral_GN','integral_GN'),('P','production'),('D','degradation')]:
        check('event/prefix_'+field,not np.array_equal(data['event_before_'+field],data['prefix_'+key][:,-1]))
    for field in ['state','F','integral_GN']:
        before,after=data['event_before_'+field],data['event_after_'+field]
        axis=-1 if field=='F' else -2
        check('event/copy_'+field,not np.array_equal(after,np.take(before,family,axis=axis)))
    for field in ['P','D']:check('event/counters_'+field,not np.array_equal(data['event_before_'+field],data['event_after_'+field]))
    v=capacities['divided']
    for mother in range(N):
        selected=family==mother
        inherited=(data['event_after_state'][...,selected,:3]*v[selected,None]).sum(-2)
        check(f'event/GNR_amount/{mother}',abs(inherited-data['event_before_state'][...,mother,:3]).max(),limits['event_conservation'])
        integral=(data['event_after_integral_GN'][...,selected,:]*v[selected,None]).sum(-2)
        check(f'event/marker_integral/{mother}',abs(integral-data['event_before_integral_GN'][...,mother,:]).max(),limits['event_conservation'])
    before_Q=data['event_before_F'].sum(-1);after_Q=np.sum(data['event_after_F']*v,axis=-1)
    check('event/ligand_amount',abs(before_Q-after_Q).max(),limits['event_conservation'])
    check('prewindow_from_blocks',abs(data['pre_window_GN']-data['prefix_block_GN'][:,-10:].mean(1)).max(),limits['window_reconstruction'])
    # Original maternal and temporal streams include the complete 0--100
    # exposure; branch streams begin only after the event at 50.
    for batch in cfg['batches']:
        ids=batch['ids'];shape=(len(ids),N,3)
        streams=[np.random.Generator(np.random.PCG64(batch[key])) for key in ['noise_seed','bridge_seed','branch_seed','branch_bridge_seed']]
        cursor=0
        saved={}
        for t in [50.,100.]:
            goal=round(t/expected_dt[1]);last=[]
            while cursor<goal:
                chunk=min(1024,goal-cursor)
                draws=[rg.standard_normal((chunk,)+shape) for rg in streams[:2]]
                if t>50.:draws.extend(rg.standard_normal((chunk,)+shape) for rg in streams[2:])
                cursor+=chunk;last=[a[-1] for a in draws]
            saved[t]=last
        xi,zeta=saved[50.]
        check(f'event_rng/{ids[0]}/coarse',not np.array_equal(data['event_coarse_xi'][ids],xi))
        check(f'event_rng/{ids[0]}/temporal',not np.array_equal(data['event_temporal_bridge'][ids],zeta))
        expected=np.stack([(xi-zeta)/np.sqrt(2.),xi])
        check(f'event_rng/{ids[0]}/used',not np.array_equal(np.take(data['event_last_xi'],ids,axis=1),expected))
        for ti,t in enumerate(cfg['readout_times']):
            raw=saved[100.] if t<=cfg['noise_stop'] else [np.zeros(shape) for _ in range(4)]
            for name,value in zip(['coarse_xi','temporal_bridge','branch_xi','branch_temporal_bridge'],raw):
                check(f'noise/{ids[0]}/{ti}/{name}',not np.array_equal(data[name][ti,ids],value))
            xi,zeta,eta,eta_zeta=raw
            maternal=np.stack([(xi-zeta)/np.sqrt(2.),xi])
            sibling=np.stack([(eta-eta_zeta)/np.sqrt(2.),eta])
            for arm,expected in [('undivided',maternal),('divided',rotate_daughter_noise(maternal,sibling))]:
                check(f'noise/{ids[0]}/{ti}/{arm}',not np.array_equal(np.take(data[arm+'_last_xi'][:,ti],ids,axis=1),expected))
    check('noise_clock',not np.array_equal(data['last_noise_on'],np.broadcast_to(np.asarray(cfg['readout_times'])<=cfg['noise_stop'],(2,3))))
    # Independent Euler updates at both the event and each registered outcome.
    for ri,dt in enumerate(expected_dt):
        new,F,_=step(cfg,data['event_old_state'][ri],data['event_old_ligand'][ri],capacities['prefix'],dt,data['event_last_xi'][ri],True)
        check(f'event/update_state/{ri}',abs(new-data['event_before_state'][ri]).max(),limits['independent_sample_update'])
        check(f'event/update_ligand/{ri}',abs(F-data['event_before_F'][ri]).max(),limits['independent_sample_update'])
        for arm in cfg['arms']:
            for ti,t in enumerate(cfg['readout_times']):
                index=round(t-51.)
                new,F,delta=step(cfg,data[arm+'_old_state'][ri,ti],data[arm+'_old_ligand'][ri,ti],capacities[arm],dt,data[arm+'_last_xi'][ri,ti],t<=cfg['noise_stop'])
                check(f'update/{arm}/{ri}/{ti}/state',abs(new-data[arm+'_state'][ri,index]).max(),limits['independent_sample_update'])
                check(f'update/{arm}/{ri}/{ti}/ligand',abs(F-data[arm+'_ligand'][ri,index]).max(),limits['independent_sample_update'])
    for arm in cfg['arms']:
        for ti,t in enumerate(cfg['readout_times']):
            end=round(t-50.);start=round(t-cfg['readout_window']-50.)
            direct=data[arm+'_block_GN'][:,start:end].mean(1)
            check(f'window/{arm}/{ti}',abs(direct-data[arm+'_window_GN'][:,ti]).max(),limits['window_reconstruction'])
            integral=data[arm+'_integral_GN']
            from_integral=(integral[:,end-1]-integral[:,start-1])/cfg['readout_window']
            check(f'integral_window/{arm}/{ti}',abs((from_integral-data[arm+'_window_GN'][:,ti])/B[:2]).max(),limits['integral_window_reconstruction'])
    # Both baseline timesteps, including all exact stochastic inputs and
    # projection totals, remain an immutable replay control.
    with np.load(baseline/'arrays.npz',allow_pickle=False) as base:
        for field in ['state','ligand','block_GN','production','degradation']:
            joined=np.concatenate([data['prefix_'+field],data['undivided_'+field]],axis=1)
            check('baseline/'+field,not np.array_equal(joined,base[field][:,:,0]))
        for field in ['window_GN','old_state','old_ligand','last_xi']:
            expected=base[field][:,:,0] if field!='last_xi' else base[field]
            check('baseline/'+field,not np.array_equal(data['undivided_'+field],expected))
        for field in ['hits','correction','upper_hits']:check('baseline/'+field,not np.array_equal(data['undivided_'+field],base[field][:,0]))
        check('baseline/coarse_xi',not np.array_equal(data['coarse_xi'],base['last_xi'][1]))
        check('baseline/temporal_bridge',not np.array_equal(data['temporal_bridge'],base['last_bridge']))
    # Projection opportunity counts include 16 cells before and 16/32 after;
    # per-capacity class statistics are post-event-only and must close totals.
    accounting=limits.get('projection_accounting_relative',1e-10)
    for stage in ['prefix','undivided','divided']:
        divided=stage=='divided';prefix=stage=='prefix'
        duration=50. if prefix else 200.;noise_time=50. if prefix else 100.
        cell_time=16*duration if not divided else 16*50+32*150
        noise_cell_time=16*noise_time if not divided else 16*50+32*50
        expected_meta=dict(steps=duration/expected_dt,cell_steps=cell_time/expected_dt,
            cell_time=np.full(2,cell_time),capacity_steps=16*duration/expected_dt,
            noise_cell_steps=noise_cell_time/expected_dt,noise_cell_time=np.full(2,noise_cell_time),
            noise_capacity_steps=16*noise_time/expected_dt)
        for name,expected in expected_meta.items():check(stage+'/opportunities/'+name,abs(data[stage+'_'+name]-expected).max(),1e-8)
        class_v=np.array([.45,.55]) if divided else np.array([1.])
        count=np.full(len(class_v),16);post_time=50. if prefix else 150.;post_noise=50.
        for name,expected in [('capacities',class_v),('counts',count),('cell_steps',post_time/expected_dt[:,None]*count),
                ('cell_time',np.broadcast_to(post_time*count,(2,len(count)))),
                ('noise_cell_steps',post_noise/expected_dt[:,None]*count),('noise_cell_time',np.broadcast_to(post_noise*count,(2,len(count))))]:
            target=np.broadcast_to(expected,(2,len(class_v)))
            check(stage+'/class_'+name,abs(data[stage+'_class_'+name]-target).max(),1e-8)
        for raw,cl in [('hits','class_hits'),('correction','class_correction'),('noise_hits','class_noise_hits'),('noise_correction','class_noise_correction')]:
            actual=data[stage+'_'+raw]-(0. if prefix else data['prefix_'+raw])
            reconstructed=data[stage+'_'+cl].sum(-2)
            scale=np.maximum(1.,np.maximum(abs(actual),abs(reconstructed)))
            check(stage+'/accounting/'+raw,abs(actual-reconstructed).max() if 'hits' in raw else (abs(actual-reconstructed)/scale).max(),0. if 'hits' in raw else accounting)
        for weighted,cl in [('weighted_hits','class_hits'),('weighted_correction','class_correction'),('noise_weighted_hits','class_noise_hits'),('noise_weighted_correction','class_noise_correction')]:
            actual=data[stage+'_'+weighted]-(0. if prefix else data['prefix_'+weighted])
            reconstructed=np.sum(data[stage+'_'+cl]*class_v[None,None,:,None],axis=-2)
            scale=np.maximum(1.,np.maximum(abs(actual),abs(reconstructed)))
            check(stage+'/accounting/'+weighted,(abs(actual-reconstructed)/scale).max(),accounting)
    calculated={arm:classification(cfg,data,arm) for arm in cfg['arms']}
    for arm,value in calculated.items():
        check('reported/readout_fields/'+arm,set(result['readouts'][arm])!=set(value))
        for key,expected in value.items():
            expected=np.asarray(expected);actual=np.asarray(result['readouts'][arm][key])
            if expected.shape!=actual.shape:check('reported/'+arm+'/'+key+'/shape',1.)
            elif expected.dtype.kind in 'biu':check('reported/'+arm+'/'+key,not np.array_equal(actual,expected))
            else:check('reported/'+arm+'/'+key,abs(actual-expected).max(initial=0.),1e-12)
    pre_codes=band_codes(data['pre_window_GN'],B);instant_codes=band_codes(data['event_before_state'][...,:2],B)
    check('reported/prewindow_codes',not np.array_equal(result['prewindow_codes'],pre_codes))
    check('reported/instant_codes',not np.array_equal(result['instant_event_codes'],instant_codes))
    expected_contrast=[paired(calculated['divided']['retained_capacity'][ri].astype(float)-calculated['undivided']['retained_capacity'][ri]) for ri in range(2)]
    check('reported/contrast_names',set(result['contrasts'])!={'divided_minus_undivided'})
    for ri,value in enumerate(expected_contrast):
        other=result['contrasts']['divided_minus_undivided'][ri]
        check(f'reported/contrast/{ri}',max(abs(other['mean']-value['mean']),abs(other['standard_error']-value['standard_error']),float(other['resolved']!=value['resolved'])),1e-12)
    rows={row['arm']:row for row in result['rows']}
    for arm,value in calculated.items():
        for ri in range(2):
            saved=rows[arm]['steps'][ri];prefix=f'reported/row/{arm}/{ri}/'
            integers={'retained_count':int(value['retained_capacity'][ri].sum()),
                'preexisting_count':int(value['preexisting'][ri].sum()),'instant_preexisting_count':int(value['instant_preexisting'][ri].sum()),
                'maintenance_count':int(value['maintenance'][ri].sum()),'maintenance_eligible':int(value['preexisting'][ri].sum()),
                'new_formation_count':int(value['new_formation'][ri].sum()),'new_formation_eligible':int((~value['preexisting'][ri]).sum()),
                'never_observed_count':int((value['first_observed_opposing'][ri]<0).sum())}
            for name,expected in integers.items():check(prefix+name,saved[name]!=expected)
            check(prefix+'retained_fraction',abs(saved['retained_fraction']-value['retained_capacity'][ri].mean()),1e-12)
            for name,key in [('capacity_opposing_counts','capacity_opposing'),('raw_opposing_counts','raw_opposing'),('family_opposing_counts','family_opposing')]:
                check(prefix+name,not np.array_equal(saved[name],value[key][ri].sum(-1)))
            for name,key in [('capacity_band_fractions','capacity_fractions'),('cell_band_fractions','unweighted_fractions'),('weighted_mean_GN','weighted_mean_GN'),('unweighted_mean_GN','unweighted_mean_GN')]:
                check(prefix+name,abs(np.asarray(saved[name])-value[key][ri].mean(-2)).max(),1e-12)
            first_counts=[int((value['first_observed_opposing'][ri]==t).sum()) for t in [50.,100.,150.,200.]]
            check(prefix+'first_observed_counts',saved['first_observed_opposing_counts']!=first_counts)
    band_mismatches=[];retained_mismatches=[];opposing_mismatches=[]
    for arm,value in calculated.items():
        codes=value['codes'];retained=value['retained_capacity'];capacity=value['capacity_opposing']
        for ti,pi,cell in np.argwhere(codes[0]!=codes[1]):
            band_mismatches.append(dict(arm=arm,time=cfg['readout_times'][ti],population_id=int(data['ids'][pi]),cell=int(cell),fine_code=int(codes[0,ti,pi,cell]),coarse_code=int(codes[1,ti,pi,cell])))
        for pi in np.flatnonzero(retained[0]!=retained[1]):retained_mismatches.append(dict(arm=arm,population_id=int(data['ids'][pi]),fine=bool(retained[0,pi]),coarse=bool(retained[1,pi])))
        for ti,pi in np.argwhere(capacity[0]!=capacity[1]):opposing_mismatches.append(dict(arm=arm,time=cfg['readout_times'][ti],population_id=int(data['ids'][pi]),fine=bool(capacity[0,ti,pi]),coarse=bool(capacity[1,ti,pi])))
    pre_mismatches=[dict(population_id=int(data['ids'][pi]),cell=int(cell),fine_code=int(pre_codes[0,pi,cell]),coarse_code=int(pre_codes[1,pi,cell])) for pi,cell in np.argwhere(pre_codes[0]!=pre_codes[1])]
    expected_mismatches=dict(cell_bands=band_mismatches,retained_preparations=retained_mismatches,capacity_opposing=opposing_mismatches,prewindow_bands=pre_mismatches)
    check('reported/mismatches',result['mismatches']!=expected_mismatches)
    deterministic_initial=dict(np.load(root/'deterministic_initial.npz',allow_pickle=False))
    deterministic=dict(np.load(root/'deterministic.npz',allow_pickle=False))
    check('deterministic/initial_file',sha(root/'deterministic_initial.npz')!=cfg['baseline']['hashes']['deterministic_initial.npz'])
    for field in ['coarse_xi','temporal_bridge','branch_xi','branch_temporal_bridge','event_last_xi','event_coarse_xi','event_temporal_bridge','last_noise_on','undivided_last_xi','divided_last_xi']:
        check('deterministic/no_randomness/'+field,np.count_nonzero(deterministic[field]))
    spec=cfg['references'];reference_file=Path(spec['source_root'])/spec['source_file']
    check('reference/source_hash',sha(reference_file)!=spec['source_sha256'])
    refs=[row for row in json.loads(reference_file.read_text()) if row['arm']==spec['select_arm'] and row['population_id'] in spec['population_ids'] and row['method'] in spec['methods']]
    index=[dict(population_id=row['population_id'],arm=row['arm'],method=row['method'],source_sha256=spec['source_sha256'],
        row_sha256=hashlib.sha256(json.dumps(row,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()) for row in refs]
    check('reference/index',load('reference_index.json')!=index)
    check('reference/bounded_selection',spec['population_ids']!=[0,1] or spec['methods']!=['BDF','Radau'] or spec['select_arm']!='intact' or len(refs)!=4)
    lookup={(row['population_id'],row['method']):row for row in refs}
    expected_refs={(pi,method) for pi in [0,1] for method in ['BDF','Radau']}
    check('reference/coverage',set(lookup)!=expected_refs)
    reference_errors=np.zeros(2);reference_windows=np.zeros(2);reference_lift=np.zeros(2)
    reference_solver=0.;reference_budget=0.;reference_times=np.arange(0.,201.)
    for key,row in lookup.items():
        pi,method=key;y=np.asarray(row['state'])
        check('reference/success/'+str(key),not row['success'])
        check('reference/times/'+str(key),not np.array_equal(row['times'],reference_times))
        invalid=y.shape!=(201,7*N+2) or not np.isfinite(y).all()
        check('reference/content/'+str(key),invalid)
        if invalid:continue
        expected_initial=np.r_[deterministic_initial['x'][pi].ravel(),deterministic_initial['F'][pi],np.zeros(2*N+2)]
        check('reference/initial/'+str(key),not np.array_equal(y[0],expected_initial))
        for arm in cfg['arms']:
            parent_id=np.arange(N) if arm=='undivided' else family
            actualx=np.concatenate([deterministic['prefix_state'][:,:,pi][:,:,parent_id],deterministic[arm+'_state'][:,:,pi]],axis=1)
            actualF=np.concatenate([deterministic['prefix_ligand'][:,:,pi][:,:,parent_id],deterministic[arm+'_ligand'][:,:,pi]],axis=1)
            expectedx=y[1:,:4*N].reshape(200,N,4)[:,parent_id];expectedF=y[1:,4*N:5*N][:,parent_id]
            for ri in range(2):reference_errors[ri]=max(reference_errors[ri],float(abs((actualx[ri]-expectedx)/B).max()),float(abs((actualF[ri]-expectedF)/cfg['initial_ligand']).max()))
            for ti,t in enumerate(cfg['readout_times']):
                window=((y[round(t),5*N:7*N]-y[round(t-cfg['readout_window']),5*N:7*N])/cfg['readout_window']).reshape(N,2)[parent_id]
                for ri in range(2):reference_windows[ri]=max(reference_windows[ri],float(abs((deterministic[arm+'_window_GN'][ri,ti,pi]-window)/B[:2]).max()))
        origin=deterministic_initial['initial_total'][pi];production=y[:,-2];degradation=y[:,-1]
        scale=np.maximum.reduce([np.full(len(y),origin),abs(production),abs(degradation)])
        reference_budget=max(reference_budget,float((abs(y[:,4*N:5*N].sum(-1)-origin-production+degradation)/scale).max()))
    state_scale=np.r_[np.tile(B,N),np.full(N,cfg['initial_ligand']),np.tile(B[:2],N)*cfg['duration']]
    for pi in [0,1]:
        if not all((pi,method) in lookup for method in ['BDF','Radau']):continue
        a,b=[np.asarray(lookup[(pi,method)]['state']) for method in ['BDF','Radau']]
        if a.shape!=(201,7*N+2) or b.shape!=(201,7*N+2):continue
        reference_solver=max(reference_solver,float(abs((a[:,:7*N]-b[:,:7*N])/state_scale).max()))
    for ri in range(2):
        for field,normalizer in [('state',B),('ligand',cfg['initial_ligand']),('integral_GN',B[:2]*cfg['duration'])]:
            expected=np.repeat(deterministic['undivided_'+field][ri],2,axis=2)
            reference_lift[ri]=max(reference_lift[ri],float(abs((deterministic['divided_'+field][ri]-expected)/normalizer).max()))
    with np.load(baseline/'arrays.npz',allow_pickle=False) as base:
        numerical,metadata=numerical_reconstruction(cfg,initial,data,deterministic_initial,deterministic,refs,base)
    # Check complete named gate coverage, values, thresholds and decisions, so
    # a producer failure cannot be hidden by an independently valid readout.
    named={item['name']:item for item in result['checks']}
    independent={item['name']:item for item in numerical}
    check('reported/numerical_unique_names',len(named)!=len(result['checks']))
    check('reported/numerical_gate_names',set(named)!=set(independent))
    for name,expected in independent.items():
        if name not in named:continue
        actual=named[name]
        check('reported/gate_limit/'+name,actual['limit']!=expected['limit'])
        check('reported/gate_pass/'+name,actual['passed']!=expected['passed'])
        check('reported/gate_value/'+name,abs(actual['value']-expected['value'])/max(1.,abs(expected['value'])),1e-12)
    check('reported/numerical_pass',result['numerical_pass']!=all(item['passed'] for item in numerical))
    check('producer_qualified',not result['numerical_pass'])
    check('reported/complete',not result['complete'])
    check('reported/version',result['version']!=cfg['version'])
    check('reported/population_ids',result['population_ids']!=list(range(P)))
    check('reported/no_new_histories',result['new_developmental_histories']!=0)
    check('reported/reference_count',result['reference_count']!=metadata['reference_count'])
    check('reported/baseline_replay',result['baseline_replay']!=metadata['baseline_replay'])
    for field in ['reference_path_error_by_step','reference_window_error_by_step','reference_solver_difference','deterministic_lift_error_by_step']:
        check('reported/'+field,abs(np.asarray(result[field])-np.asarray(metadata[field])).max(),1e-12)
    check('reported/projection_arm_names',set(result['projection'])!=set(metadata['projection']))
    for arm,fields in metadata['projection'].items():
        check('reported/projection_fields/'+arm,set(result['projection'][arm])!=set(fields))
        for name,expected in fields.items():
            check('reported/projection/'+arm+'/'+name,abs(np.asarray(result['projection'][arm][name])-np.asarray(expected)).max(initial=0.),1e-12)
    return dict(version='growing-profile-formation-independent-audit-v1',
        passed=all(c['passed'] for c in checks),numerical_pass=all(c['passed'] for c in numerical),
        qualified=all(c['passed'] for c in checks) and all(c['passed'] for c in numerical),
        checks=checks,numerical_checks=numerical,result_sha256=sha(root/'result.json'),
        elapsed_seconds=time.perf_counter()-started,
        limitations='Saved updates, four RNG streams, partition event, capacities, budgets and registered windows are reconstructed independently; unsaved all-step maxima remain producer records. No additional adaptive integrations or fresh zygote histories.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root');args=parser.parse_args()
    result=audit(args.root)
    (Path(args.root)/'independent_audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(passed=result['passed'],numerical_pass=result['numerical_pass'],qualified=result['qualified'],
        checks=len(result['checks']),failed=[c for c in result['checks']+result['numerical_checks'] if not c['passed']])))
    raise SystemExit(0 if result['qualified'] else 1)
