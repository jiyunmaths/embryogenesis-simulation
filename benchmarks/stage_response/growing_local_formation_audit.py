"""Independent audit of conservative local ligand transport across one division.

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


def step(cfg,x,F,capacities,dt,xi,noise_on,delta):
    """One independently reconstructed concentration EM and finite-pool step."""
    capacities=np.asarray(capacities);production,loss,dE=terms(cfg['parameters'],x,F)
    new=np.empty_like(x)
    for j in range(3):
        new[...,j]=x[...,j]+dt*(production[j]-loss[j])
        if noise_on:new[...,j]+=np.sqrt(dt*(production[j]+loss[j])/(cfg['omega']*capacities))*xi[...,j]
    new[...,3]=x[...,3]+dt*dE
    raw=new.copy();new=np.maximum(new,0.);new[...,3]=np.minimum(new[...,3],1.)
    q=source(cfg['ligand_parameters'],x[...,1])
    ligand=F+dt*(q-cfg['ligand_parameters']['kdf']*F+F@np.asarray(delta).T)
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


def ring_geometry(widths,diffusivity,area=1.):
    """Independent 1D periodic finite-volume geometry, no degree scaling."""
    widths=np.asarray(widths,dtype=float)
    if widths.ndim!=1 or len(widths)<3 or not np.isfinite(widths).all() or np.any(widths<=0):
        raise ValueError('Positive finite periodic cell widths required')
    if not np.isfinite(diffusivity) or diffusivity<0 or not np.isfinite(area) or area<=0:
        raise ValueError('Finite nonnegative diffusivity and positive area required')
    centers=np.cumsum(widths)-.5*widths;length=widths.sum();n=len(widths)
    G=np.zeros((n,n));distances=np.empty(n)
    for i in range(n):
        j=(i+1)%n;d=(centers[j]-centers[i])%length
        distances[i]=d;G[i,j]=G[j,i]=diffusivity*area/d
    V=widths*area;K=np.diag(G.sum(1))-G;delta=-K/V[:,None]
    symmetric=K/np.sqrt(V[:,None]*V[None,:])
    return dict(widths=widths,centers=centers,volumes=V,distances=distances,
        conductance=G,stiffness=K,delta=delta,symmetric=symmetric,
        eigenvalues=np.linalg.eigvalsh(symmetric),loss_rate=G.sum(1)/V)


def ligand_rhs(cfg,x,F,geometry):
    q=source(cfg['ligand_parameters'],np.asarray(x)[...,1]);V=geometry['volumes']
    flow=np.asarray(F)@geometry['delta'].T
    return q-cfg['ligand_parameters']['kdf']*F+flow,np.sum(q*V,axis=-1),flow


def context_reconstruction(cfg,data):
    """Entire independently reconstructed scientific report for one context."""
    core={arm:classification(cfg,data,arm) for arm in cfg['arms']}
    rows=[];mismatches=dict(cell_bands=[],retained_preparations=[],capacity_opposing=[],prewindow_bands=[])
    B=bounds(cfg['parameters']);pre=band_codes(data['pre_window_GN'],B)
    instant=band_codes(data['event_before_state'][...,:2],B)
    for arm,c in core.items():
        steps=[]
        for ri in range(2):
            steps.append(dict(retained_count=int(c['retained_capacity'][ri].sum()),
                retained_fraction=float(c['retained_capacity'][ri].mean()),
                capacity_opposing_counts=c['capacity_opposing'][ri].sum(-1).tolist(),
                raw_opposing_counts=c['raw_opposing'][ri].sum(-1).tolist(),
                family_opposing_counts=c['family_opposing'][ri].sum(-1).tolist(),
                capacity_band_fractions=c['capacity_fractions'][ri].mean(-2).tolist(),
                cell_band_fractions=c['unweighted_fractions'][ri].mean(-2).tolist(),
                weighted_mean_GN=c['weighted_mean_GN'][ri].mean(-2).tolist(),
                unweighted_mean_GN=c['unweighted_mean_GN'][ri].mean(-2).tolist(),
                preexisting_count=int(c['preexisting'][ri].sum()),
                instant_preexisting_count=int(c['instant_preexisting'][ri].sum()),
                maintenance_count=int(c['maintenance'][ri].sum()),
                maintenance_eligible=int(c['preexisting'][ri].sum()),
                new_formation_count=int(c['new_formation'][ri].sum()),
                new_formation_eligible=int((~c['preexisting'][ri]).sum()),
                first_observed_opposing_counts=[int((c['first_observed_opposing'][ri]==t).sum()) for t in [cfg['division_time'],*cfg['readout_times']]],
                never_observed_count=int((c['first_observed_opposing'][ri]<0).sum())))
        rows.append(dict(arm=arm,steps=steps))
        for ti,pi,cell in np.argwhere(c['codes'][0]!=c['codes'][1]):
            mismatches['cell_bands'].append(dict(arm=arm,time=cfg['readout_times'][ti],population_id=int(data['ids'][pi]),cell=int(cell),fine_code=int(c['codes'][0,ti,pi,cell]),coarse_code=int(c['codes'][1,ti,pi,cell])))
        for pi in np.flatnonzero(c['retained_capacity'][0]!=c['retained_capacity'][1]):
            mismatches['retained_preparations'].append(dict(arm=arm,population_id=int(data['ids'][pi]),fine=bool(c['retained_capacity'][0,pi]),coarse=bool(c['retained_capacity'][1,pi])))
        for ti,pi in np.argwhere(c['capacity_opposing'][0]!=c['capacity_opposing'][1]):
            mismatches['capacity_opposing'].append(dict(arm=arm,time=cfg['readout_times'][ti],population_id=int(data['ids'][pi]),fine=bool(c['capacity_opposing'][0,ti,pi]),coarse=bool(c['capacity_opposing'][1,ti,pi])))
    for pi,cell in np.argwhere(pre[0]!=pre[1]):
        mismatches['prewindow_bands'].append(dict(population_id=int(data['ids'][pi]),cell=int(cell),fine_code=int(pre[0,pi,cell]),coarse_code=int(pre[1,pi,cell])))
    return dict(rows=rows,readouts={arm:{key:value.tolist() for key,value in c.items()} for arm,c in core.items()},
        contrasts={'divided_minus_undivided':[paired(core['divided']['retained_capacity'][ri].astype(float)-core['undivided']['retained_capacity'][ri]) for ri in range(2)]},
        mismatches=mismatches,prewindow_codes=pre.tolist(),instant_event_codes=instant.tolist())


def crossed_contrasts(contexts):
    effects={context:np.asarray(value['readouts']['divided']['retained_capacity'],dtype=float)-np.asarray(value['readouts']['undivided']['retained_capacity'],dtype=float) for context,value in contexts.items()}
    return {name:[paired(v[ri]) for ri in range(2)] for name,v in [
        ('local_divided_minus_undivided',effects['local']),
        ('shared_divided_minus_undivided',effects['shared']),
        ('difference_of_differences',effects['local']-effects['shared']),
        ('local_minus_shared_undivided',np.asarray(contexts['local']['readouts']['undivided']['retained_capacity'],float)-np.asarray(contexts['shared']['readouts']['undivided']['retained_capacity'],float)),
        ('local_minus_shared_divided',np.asarray(contexts['local']['readouts']['divided']['retained_capacity'],float)-np.asarray(contexts['shared']['readouts']['divided']['retained_capacity'],float))]}


def compare_structure(check,name,actual,expected,tolerance=1e-12):
    """Compare full nested output fields; numeric tolerances cannot hide labels."""
    if isinstance(expected,dict):
        check(name+'/keys',set(actual)!=set(expected))
        for key,value in expected.items():
            if key in actual:compare_structure(check,name+'/'+str(key),actual[key],value,tolerance)
    elif isinstance(expected,(list,tuple)):
        try:array=np.asarray(expected)
        except ValueError:array=np.asarray(expected,dtype=object)
        if array.dtype.kind in 'biuf' and array.size:
            other=np.asarray(actual)
            check(name+'/shape',other.shape!=array.shape)
            if other.shape==array.shape:
                if array.dtype.kind in 'biu':check(name,not np.array_equal(other,array))
                else:check(name,float(np.max(abs(other-array)/np.maximum(1.,abs(array)))),tolerance)
        else:
            check(name+'/length',len(actual)!=len(expected))
            for index,(a,b) in enumerate(zip(actual,expected)):compare_structure(check,name+'/'+str(index),a,b,tolerance)
    elif isinstance(expected,(bool,str,int,np.integer)):
        check(name,actual!=expected)
    else:
        check(name,abs(float(actual)-float(expected))/max(1.,abs(float(expected))),tolerance)


def physical_rates(cfg,y,volumes,delta):
    """Physical state is [4n intracellular coordinates, n local ligands]."""
    n=len(volumes);y=np.asarray(y);x=y[...,:4*n].reshape(y.shape[:-1]+(n,4));F=y[...,4*n:5*n]
    production,loss,dE=terms(cfg['parameters'],x,F)
    dx=np.stack([production[j]-loss[j] for j in range(3)]+[dE],axis=-1)
    dF=source(cfg['ligand_parameters'],x[...,1])-cfg['ligand_parameters']['kdf']*F+F@np.asarray(delta).T
    return np.concatenate([dx.reshape(y.shape[:-1]+(4*n,)),dF],axis=-1)


def augmented_rates(cfg,y,volumes,delta):
    """Augment physical state by cell GN quadratures and inherited P/D."""
    n=len(volumes);y=np.asarray(y);x=y[...,:4*n].reshape(y.shape[:-1]+(n,4));F=y[...,4*n:5*n]
    return np.concatenate([physical_rates(cfg,y[...,:5*n],volumes,delta),x[...,:2].reshape(y.shape[:-1]+(2*n,)),
        np.sum(source(cfg['ligand_parameters'],x[...,1])*volumes,axis=-1)[...,None],
        (cfg['ligand_parameters']['kdf']*np.sum(F*volumes,axis=-1))[...,None]],axis=-1)


def uniform_spectrum(cfg,geometry):
    """Complex-step Jacobian is independent of the producer's analytic matrix."""
    n=len(geometry['volumes']);root=np.r_[np.tile(cfg['initial_cell'],n),np.full(n,cfg['initial_ligand'])]
    jacobian=np.empty((5*n,5*n));h=1e-25
    for column in range(5*n):
        perturbed=root.astype(complex);perturbed[column]+=1j*h
        jacobian[:,column]=physical_rates(cfg,perturbed,geometry['volumes'],geometry['delta']).imag/h
    eigenvalues=np.linalg.eigvals(jacobian)
    return dict(jacobian=jacobian,eigenvalues=eigenvalues,spectral_max=float(eigenvalues.real.max()),
        physical_drift_max=float(abs(physical_rates(cfg,root,geometry['volumes'],geometry['delta'])).max()))

def validate_local_arrays(cfg,initial,data,geometries,check):
    """Reconstruct sampled transport, event, Brownian inputs and all accounting."""
    B=bounds(cfg['parameters']);limits=cfg['limits'];P=cfg['populations'];N=cfg['cells']
    expected_dt=np.array([cfg['fine_step'],cfg['fine_step']*2])
    check('timesteps',not np.array_equal(data['dt'],expected_dt))
    check('prefix_clock',not np.array_equal(data['prefix_times'],np.arange(1,round(cfg['division_time']/cfg['sample_interval'])+1)*cfg['sample_interval']))
    check('post_clock',not np.array_equal(data['post_times'],cfg['division_time']+np.arange(1,round((cfg['duration']-cfg['division_time'])/cfg['sample_interval'])+1)*cfg['sample_interval']))
    capacities={'prefix':np.ones(N),'undivided':np.ones(N),'divided':np.tile([.45,.55],N)}
    family=np.repeat(np.arange(N),2)
    for arm in ['undivided','divided']:check('capacities/'+arm,not np.array_equal(data['capacities_'+arm],capacities[arm]))
    check('daughter_families',not np.array_equal(data['family_divided'],family))
    for stage in ['prefix','undivided','divided']:
        v=capacities[stage];S=round((cfg['division_time'] if stage=='prefix' else cfg['duration']-cfg['division_time'])/cfg['sample_interval'])
        x,F=data[stage+'_state'],data[stage+'_ligand']
        check(stage+'/shape',x.shape!=(2,S,P,len(v),4) or F.shape!=(2,S,P,len(v)))
        check(stage+'/sampled_physical',not(np.isfinite(x).all() and np.isfinite(F).all() and(x>=0).all() and(F>=0).all() and(x[...,3]<=1).all()))
        geometry=geometries['undivided' if stage=='prefix' else stage]
        flow=F@geometry['delta'].T
        check(stage+'/conservative_sampled_flow',abs(np.sum(flow*v,axis=-1)).max(),limits['transport_sum'])
        check(stage+'/recorded_physical',not data[stage+'_all_physical'].all())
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
        ligand=(data['event_after_F'][...,selected]*v[selected]).sum(-1)
        check(f'event/ligand_amount/{mother}',abs(ligand-data['event_before_F'][...,mother]).max(),limits['event_conservation'])
        integral=(data['event_after_integral_GN'][...,selected,:]*v[selected,None]).sum(-2)
        check(f'event/marker_integral/{mother}',abs(integral-data['event_before_integral_GN'][...,mother,:]).max(),limits['event_conservation'])
    before_Q=data['event_before_F'].sum(-1);after_Q=np.sum(data['event_after_F']*v,axis=-1)
    check('event/ligand_amount',abs(before_Q-after_Q).max(),limits['event_conservation'])
    check('prewindow_from_blocks',abs(data['pre_window_GN']-data['prefix_block_GN'][:,-round(cfg['readout_window']/cfg['sample_interval']):].mean(1)).max(),limits['window_reconstruction'])
    # Original maternal and temporal streams include the complete 0--100
    # exposure; branch streams begin only after the event at 50.
    for batch in cfg['batches']:
        ids=batch['ids'];shape=(len(ids),N,3)
        streams=[np.random.Generator(np.random.PCG64(batch[key])) for key in ['noise_seed','bridge_seed','branch_seed','branch_bridge_seed']]
        cursor=0
        saved={}
        for t in [cfg['division_time'],cfg['noise_stop']]:
            goal=round(t/expected_dt[1]);last=[]
            while cursor<goal:
                chunk=min(1024,goal-cursor)
                draws=[rg.standard_normal((chunk,)+shape) for rg in streams[:2]]
                if t>cfg['division_time']:draws.extend(rg.standard_normal((chunk,)+shape) for rg in streams[2:])
                cursor+=chunk;last=[a[-1] for a in draws]
            saved[t]=last
        xi,zeta=saved[cfg['division_time']]
        check(f'event_rng/{ids[0]}/coarse',not np.array_equal(data['event_coarse_xi'][ids],xi))
        check(f'event_rng/{ids[0]}/temporal',not np.array_equal(data['event_temporal_bridge'][ids],zeta))
        expected=np.stack([(xi-zeta)/np.sqrt(2.),xi])
        check(f'event_rng/{ids[0]}/used',not np.array_equal(np.take(data['event_last_xi'],ids,axis=1),expected))
        for ti,t in enumerate(cfg['readout_times']):
            raw=saved[cfg['noise_stop']] if t<=cfg['noise_stop'] else [np.zeros(shape) for _ in range(4)]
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
        new,F,_=step(cfg,data['event_old_state'][ri],data['event_old_ligand'][ri],capacities['prefix'],dt,data['event_last_xi'][ri],True,geometries['undivided']['delta'])
        check(f'event/update_state/{ri}',abs(new-data['event_before_state'][ri]).max(),limits['independent_sample_update'])
        check(f'event/update_ligand/{ri}',abs(F-data['event_before_F'][ri]).max(),limits['independent_sample_update'])
        for arm in cfg['arms']:
            for ti,t in enumerate(cfg['readout_times']):
                index=round((t-cfg['division_time'])/cfg['sample_interval'])-1
                new,F,delta=step(cfg,data[arm+'_old_state'][ri,ti],data[arm+'_old_ligand'][ri,ti],capacities[arm],dt,data[arm+'_last_xi'][ri,ti],t<=cfg['noise_stop'],geometries[arm]['delta'])
                check(f'update/{arm}/{ri}/{ti}/state',abs(new-data[arm+'_state'][ri,index]).max(),limits['independent_sample_update'])
                check(f'update/{arm}/{ri}/{ti}/ligand',abs(F-data[arm+'_ligand'][ri,index]).max(),limits['independent_sample_update'])
    for arm in cfg['arms']:
        for ti,t in enumerate(cfg['readout_times']):
            end=round((t-cfg['division_time'])/cfg['sample_interval']);start=round((t-cfg['readout_window']-cfg['division_time'])/cfg['sample_interval'])
            direct=data[arm+'_block_GN'][:,start:end].mean(1)
            check(f'window/{arm}/{ti}',abs(direct-data[arm+'_window_GN'][:,ti]).max(),limits['window_reconstruction'])
            integral=data[arm+'_integral_GN']
            from_integral=(integral[:,end-1]-integral[:,start-1])/cfg['readout_window']
            check(f'integral_window/{arm}/{ti}',abs((from_integral-data[arm+'_window_GN'][:,ti])/B[:2]).max(),limits['integral_window_reconstruction'])

    # Projection opportunity counts include 16 cells before and 16/32 after;
    # per-capacity class statistics are post-event-only and must close totals.
    accounting=limits.get('projection_accounting_relative',1e-10)
    for stage in ['prefix','undivided','divided']:
        divided=stage=='divided';prefix=stage=='prefix'
        duration=cfg['division_time'] if prefix else cfg['duration'];noise_time=cfg['division_time'] if prefix else cfg['noise_stop']
        cell_time=N*duration if not divided else N*cfg['division_time']+2*N*(cfg['duration']-cfg['division_time'])
        noise_cell_time=N*noise_time if not divided else N*cfg['division_time']+2*N*(cfg['noise_stop']-cfg['division_time'])
        expected_meta=dict(steps=duration/expected_dt,cell_steps=cell_time/expected_dt,
            cell_time=np.full(2,cell_time),capacity_steps=N*duration/expected_dt,
            noise_cell_steps=noise_cell_time/expected_dt,noise_cell_time=np.full(2,noise_cell_time),
            noise_capacity_steps=N*noise_time/expected_dt)
        for name,expected in expected_meta.items():check(stage+'/opportunities/'+name,abs(data[stage+'_'+name]-expected).max(),1e-8)
        class_v=np.array([.45,.55]) if divided else np.array([1.])
        count=np.full(len(class_v),N);post_time=cfg['division_time'] if prefix else cfg['duration']-cfg['division_time'];post_noise=cfg['division_time'] if prefix else cfg['noise_stop']-cfg['division_time']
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


def validate_references(cfg,initial,deterministic,refs,geometries,check):
    """Reference provenance, conservative remapping, internal states and paths."""
    N=cfg['cells'];B=bounds(cfg['parameters']);lim=cfg['limits'];spec=cfg['references']
    dtimes=np.r_[0.,deterministic['prefix_times']];ptimes=np.r_[cfg['division_time'],deterministic['post_times']]
    expected={(pi,arm,method) for pi in spec['population_ids'] for arm in cfg['arms'] for method in spec['methods']}
    lookup={};path_error=np.zeros(2);window_error=np.zeros(2);solver_error=0.
    for row in refs:
        key=(row['population_id'],row['arm'],row['method']);pi,arm,method=key
        check('reference/success/'+str(key),not row['success'])
        check('reference/duplicate/'+str(key),key in lookup)
        if key not in expected:
            check('reference/unregistered/'+str(key),1.);continue
        lookup[key]=row
        n=N if arm=='undivided' else 2*N;volumes=geometries[arm]['volumes']
        expected0=np.r_[initial['x'][pi].ravel(),initial['F'][pi],np.zeros(2*N+2)]
        before=np.asarray(row['event_before']);after=np.asarray(row['event_after'])
        check('reference/event_before_shape/'+str(key),before.shape!=(7*N+2,))
        check('reference/event_after_shape/'+str(key),after.shape!=(7*n+2,))
        if before.shape!=(7*N+2,) or after.shape!=(7*n+2,):continue
        if arm=='undivided':mapped=before.copy()
        else:mapped=np.r_[np.repeat(before[:4*N].reshape(N,4),2,axis=0).ravel(),np.repeat(before[4*N:5*N],2),np.repeat(before[5*N:7*N].reshape(N,2),2,axis=0).ravel(),before[-2:]]
        check('reference/event_copy/'+str(key),not np.array_equal(mapped,after))
        if arm=='divided':
            for field,a,b,tail in [('GNR',before[:4*N].reshape(N,4)[:,:3],after[:4*n].reshape(n,4)[:,:3],(3,)),
                    ('F',before[4*N:5*N],after[4*n:5*n],()),('GN_integral',before[5*N:7*N].reshape(N,2),after[5*n:7*n].reshape(n,2),(2,))]:
                weight=volumes.reshape((N,2)+(1,)*len(tail))
                amount=(b.reshape((N,2)+tail)*weight).sum(1)
                check('reference/event_amount/'+str(key)+'/'+field,abs(amount-a).max(),lim['reference_remap'])
        origin=initial['initial_total'][pi]
        valid=True
        for stage,times,expected_times,m,V in [('prefix',row['prefix_times'],dtimes,N,np.ones(N)),('post',row['post_times'],ptimes,n,volumes)]:
            y=np.asarray(row[stage+'_state']);internal=np.asarray(row[stage+'_internal_state']);internal_times=np.asarray(row[stage+'_internal_times'])
            check('reference/'+stage+'/times/'+str(key),not np.array_equal(times,expected_times))
            malformed=y.shape!=(len(expected_times),7*m+2) or internal.shape!=(len(internal_times),7*m+2) or not np.isfinite(y).all() or not np.isfinite(internal).all()
            check('reference/'+stage+'/content/'+str(key),malformed)
            if malformed:valid=False;continue
            check('reference/'+stage+'/internal_clock/'+str(key),len(internal_times)<2 or not np.all(np.diff(internal_times)>0) or internal_times[0]!=expected_times[0] or internal_times[-1]!=expected_times[-1])
            start=expected0 if stage=='prefix' else after;end=before if stage=='prefix' else internal[-1]
            check('reference/'+stage+'/initial/'+str(key),not np.array_equal(y[0],start))
            check('reference/'+stage+'/internal_initial/'+str(key),not np.array_equal(internal[0],start))
            check('reference/'+stage+'/end/'+str(key),abs(y[-1]-end).max(),lim['reference_remap'])
            check('reference/'+stage+'/internal_end/'+str(key),not np.array_equal(internal[-1],end))
            for kind,values in [('sample',y),('internal',internal)]:
                x=values[:,:4*m].reshape(-1,m,4);F=values[:,4*m:5*m]
                slack=10*spec['atol']
                check('reference/'+stage+'/'+kind+'_physical/'+str(key),not((x>=-slack).all() and(F>=-slack).all() and(x[...,3]<=1+slack).all()))
                production,degradation=values[:,-2],values[:,-1]
                scale=np.maximum.reduce([np.full(len(values),origin),abs(production),abs(degradation)])
                residual=abs((F*V).sum(-1)-origin-production+degradation)/scale
                check('reference/'+stage+'/'+kind+'_budget/'+str(key),residual.max(),lim['relative_ligand_budget'])
        if not valid:continue
        beforey=np.asarray(row['prefix_state']);posty=np.asarray(row['post_state'])
        for stage,y,m in [('prefix',beforey,N),(arm,posty,n)]:
            x=y[1:,:4*m].reshape(-1,m,4);F=y[1:,4*m:5*m]
            for ri in range(2):
                path_error[ri]=max(path_error[ri],float(abs((deterministic[stage+'_state'][ri,:,pi]-x)/B).max()),float(abs((deterministic[stage+'_ligand'][ri,:,pi]-F)/cfg['initial_ligand']).max()))
        for ti,t in enumerate(cfg['readout_times']):
            end=round((t-cfg['division_time'])/cfg['sample_interval']);start=round((t-cfg['readout_window']-cfg['division_time'])/cfg['sample_interval'])
            window=((posty[end,5*n:7*n]-posty[start,5*n:7*n])/cfg['readout_window']).reshape(n,2)
            for ri in range(2):window_error[ri]=max(window_error[ri],float(abs((deterministic[arm+'_window_GN'][ri,ti,pi]-window)/B[:2]).max()))
    check('reference/coverage',set(lookup)!=expected)
    for pi in spec['population_ids']:
        for arm in cfg['arms']:
            keys=[(pi,arm,method) for method in ['BDF','Radau']]
            if not all(key in lookup for key in keys):continue
            for stage,m in [('prefix',N),('post',N if arm=='undivided' else 2*N)]:
                a,b=[np.asarray(lookup[key][stage+'_state']) for key in keys]
                scale=np.r_[np.tile(B,m),np.full(m,cfg['initial_ligand']),np.tile(B[:2],m)*cfg['duration']]
                if a.shape!=b.shape or a.ndim!=2 or a.shape[-1]!=7*m+2:continue
                solver_error=max(solver_error,float(abs((a[:,:7*m]-b[:,:7*m])/scale).max()))
    return dict(reference_path_error_by_step=path_error.tolist(),reference_window_error_by_step=window_error.tolist(),reference_solver_difference=solver_error,reference_count=len(refs))

def geometry_reconstruction(cfg,geometry):
    """Serializable geometry receipt, including reciprocal-flux positivity CFL."""
    L=geometry['delta'];V=geometry['volumes'];K=geometry['stiffness'];n=len(V)
    return dict(widths=geometry['widths'].tolist(),centers=geometry['centers'].tolist(),
        face_distances=geometry['distances'].tolist(),
        edge_conductances=geometry['conductance'][np.arange(n),(np.arange(n)+1)%n].tolist(),
        K=K.tolist(),laplacian=L.tolist(),length=float(geometry['widths'].sum()),area=1.,
        transport_eigenvalues=(-geometry['eigenvalues'][::-1]).tolist(),
        cfl_numbers=[float(dt*(cfg['ligand_parameters']['kdf']+geometry['loss_rate']).max()) for dt in [cfg['fine_step'],cfg['fine_step']*cfg['coarse_factor']]],
        row_sum_error=float(abs(L.sum(1)).max()),mass_weighted_column_sum_error=float(abs(V@L).max()),
        K_symmetry_error=float(abs(K-K.T).max()),weighted_symmetry_error=float(abs(V[:,None]*L-(V[:,None]*L).T).max()))


def validate_spectrum(cfg,receipt,geometries,check):
    """Rebuild physical and modal spectra without producer Jacobians."""
    check('spectrum/coverage',len(receipt['rows'])!=2)
    for row,arm in zip(receipt['rows'],cfg['arms']):
        geom=geometries[arm];n=len(geom['volumes']);calculated=uniform_spectrum(cfg,geom)
        check('spectrum/'+arm+'/mode_count',row['physical_modes']!=5*n)
        check('spectrum/'+arm+'/length',abs(row['length']-geom['volumes'].sum()),1e-12)
        check('spectrum/'+arm+'/widths',abs(np.asarray(row['widths'])-geom['widths']).max(),1e-12)
        check('spectrum/'+arm+'/transport_eigenvalues',abs(np.asarray(row['laplacian_negative_eigenvalues'])-geom['eigenvalues']).max(),1e-12)
        check('spectrum/'+arm+'/root_drift',abs(row['uniform_rate_residual']-calculated['physical_drift_max']),1e-12)
        check('spectrum/'+arm+'/full_growth',abs(row['full_spectral_max']-calculated['spectral_max']),1e-10)
        # One homogeneous cell plus one local-ligand coordinate gives the
        # same5x5 kinetic block at each conservative graph eigenvalue.
        local=calculated['jacobian'];A=local[:4,:4];b=local[:4,4*n];c=local[4*n,:4]
        modal=[]
        for eigenvalue in geom['eigenvalues']:
            block=np.zeros((5,5));block[:4,:4]=A;block[:4,4]=b;block[4,:4]=c;block[4,4]=-cfg['ligand_parameters']['kdf']-eigenvalue
            modal.append(float(np.linalg.eigvals(block).real.max()))
        check('spectrum/'+arm+'/modal_growth',abs(np.asarray(row['modal_growth_rates'])-modal).max(),1e-10)
        check('spectrum/'+arm+'/modal_max',abs(row['modal_spectral_max']-max(modal)),1e-10)
        check('spectrum/'+arm+'/unstable_modes',row['unstable_modes']!=sum(value>0. for value in modal))


def numerical_reconstruction(cfg,initial,data,det_initial,deterministic,refs,shared,geometry):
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
        for field,limit in [('max_budget','relative_ligand_budget'),('max_transport','transport_sum')]:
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
    for field,event_field in [('state','state'),('ligand','F'),('integral_GN','integral_GN'),('production','P'),('degradation','D')]:
        gate('event_prefix_sample/'+field,not np.array_equal(data['prefix_'+field][:,-1],data['event_before_'+event_field]))
    for label,receipt in geometry.items():
        V=np.asarray(receipt['widths']);K=np.asarray(receipt['K']);L=np.asarray(receipt['laplacian'])
        gate('geometry/'+label+'/length',abs(V.sum()-N),lim['event_conservation'])
        gate('geometry/'+label+'/positive_widths',not(V>0).all())
        gate('geometry/'+label+'/positive_faces',not(np.asarray(receipt['edge_conductances'])>0).all())
        gate('geometry/'+label+'/symmetric_K',abs(K-K.T).max(),lim['geometry_symmetry'])
        gate('geometry/'+label+'/constant_nullspace',abs(L.sum(-1)).max(),lim['geometry_nullspace'])
        gate('geometry/'+label+'/weighted_conservation',abs(V@L).max(),lim['geometry_nullspace'])
        gate('geometry/'+label+'/negative_K_eigenvalue',max(0.,-float(np.linalg.eigvalsh(K).min())),lim['geometry_negative_eigenvalue'])
        gate('geometry/'+label+'/cfl',max(receipt['cfl_numbers']),lim['local_cfl'])
    path_error=np.zeros(2);window_error=np.zeros(2);solver_error=0.;lookup={}
    expected={(pi,arm,method) for pi in cfg['references']['population_ids'] for arm in cfg['arms'] for method in cfg['references']['methods']}
    for row in refs:
        key=(row['population_id'],row['arm'],row['method']);gate('reference_success/'+str(key),not row['success'])
        for flag in ['prefix_success','post_success','prefix_reached_end','post_reached_end']:gate('reference_'+flag+'/'+str(key),not row[flag])
        if not row['success']:continue
        pi,arm,method=key;n=N if arm=='undivided' else 2*N
        V=np.ones(n) if arm=='undivided' else np.tile(cfg['daughter_fractions'],N)
        a,b=np.asarray(row['prefix_state']),np.asarray(row['post_state'])
        pt=np.r_[0.,data['prefix_times']];qt=np.r_[event,data['post_times']]
        valid=a.shape==(len(pt),7*N+2) and b.shape==(len(qt),7*n+2) and np.isfinite(a).all() and np.isfinite(b).all() and np.array_equal(row['prefix_times'],pt) and np.array_equal(row['post_times'],qt)
        gate('reference_content/'+str(key),not valid)
        if not valid:continue
        gate('reference_duplicate/'+str(key),key in lookup);lookup[key]=(a,b)
        gate('reference_initial/'+str(key),abs(a[0]-np.r_[det_initial['x'][pi].ravel(),det_initial['F'][pi],np.zeros(2*N+2)]).max())
        before,after=np.asarray(row['event_before']),np.asarray(row['event_after'])
        gate('reference_event_before/'+str(key),abs(before-a[-1]).max(),lim['reference_remap'])
        gate('reference_event_after/'+str(key),abs(after-b[0]).max(),lim['reference_remap'])
        lifted=before if arm=='undivided' else np.r_[np.repeat(before[:4*N].reshape(N,4),2,axis=0).ravel(),np.repeat(before[4*N:5*N],2),np.repeat(before[5*N:7*N].reshape(N,2),2,axis=0).ravel(),before[-2:]]
        gate('reference_event_lift/'+str(key),abs(after-lifted).max(),lim['reference_remap'])
        gate('reference_event_Q/'+str(key),abs((after[4*n:5*n]*V).sum()-before[4*N:5*N].sum()),lim['event_conservation'])
        for stage,y,volumes in [('prefix',a,np.ones(N)),('post',b,V)]:
            m=len(volumes);origin=det_initial['initial_total'][pi];production,degradation=y[:,-2],y[:,-1]
            scale=np.maximum.reduce([np.full(len(y),origin),abs(production),abs(degradation)])
            gate('reference_budget/'+str(key)+'/'+stage,(abs((y[:,4*m:5*m]*volumes).sum(-1)-origin-production+degradation)/scale).max(),lim['relative_ligand_budget'])
            internal=np.asarray(row[stage+'_internal_state']);it=np.asarray(row[stage+'_internal_times'])
            gate('reference_internal_content/'+str(key)+'/'+stage,internal.ndim!=2 or internal.shape!=(len(it),7*m+2) or not np.isfinite(internal).all() or not(np.diff(it)>0).all())
            if internal.ndim==2 and internal.shape==(len(it),7*m+2):
                gate('reference_internal_endpoints/'+str(key)+'/'+stage,max(abs(internal[0]-y[0]).max(),abs(internal[-1]-y[-1]).max()),lim['reference_remap'])
                prod,deg=internal[:,-2],internal[:,-1];scale=np.maximum.reduce([np.full(len(internal),origin),abs(prod),abs(deg)])
                gate('reference_internal_budget/'+str(key)+'/'+stage,(abs((internal[:,4*m:5*m]*volumes).sum(-1)-origin-prod+deg)/scale).max(),lim['relative_ligand_budget'])
                gate('reference_internal_physical/'+str(key)+'/'+stage,not((internal[:,:5*m]>=0).all() and(internal[:,:4*m].reshape(-1,m,4)[...,3]<=1).all()))
        for ri in range(2):
            prefix=np.concatenate([deterministic['prefix_state'][ri,:,pi].reshape(len(pt)-1,4*N),deterministic['prefix_ligand'][ri,:,pi]],axis=-1)
            post=np.concatenate([deterministic[arm+'_state'][ri,:,pi].reshape(len(qt)-1,4*n),deterministic[arm+'_ligand'][ri,:,pi]],axis=-1)
            path_error[ri]=max(path_error[ri],float(abs((prefix-a[1:,:5*N])/np.r_[np.tile(B,N),np.full(N,cfg['initial_ligand'])]).max()),float(abs((post-b[1:,:5*n])/np.r_[np.tile(B,n),np.full(n,cfg['initial_ligand'])]).max()))
        for ti,t in enumerate(cfg['readout_times']):
            start=round((t-cfg['readout_window']-event)/cfg['sample_interval']);end=round((t-event)/cfg['sample_interval'])
            window=((b[end,5*n:7*n]-b[start,5*n:7*n])/cfg['readout_window']).reshape(n,2)
            for ri in range(2):window_error[ri]=max(window_error[ri],float(abs((deterministic[arm+'_window_GN'][ri,ti,pi]-window)/B[:2]).max()))
    gate('reference_coverage',set(lookup)!=expected)
    for pi in cfg['references']['population_ids']:
        for arm in cfg['arms']:
            one,two=lookup.get((pi,arm,'BDF')),lookup.get((pi,arm,'Radau'))
            if one is None or two is None:continue
            for stage,(a,b) in enumerate(zip(one,two)):
                m=N if stage==0 or arm=='undivided' else 2*N
                scale=np.r_[np.tile(B,m),np.full(m,cfg['initial_ligand']),np.tile(B[:2],m)*duration]
                solver_error=max(solver_error,float(abs((a[:,:7*m]-b[:,:7*m])/scale).max()))
    for arm in cfg['arms']:
        gate('deterministic_physical/'+arm,not deterministic[arm+'_all_physical'].all())
        gate('deterministic_projection/'+arm,abs(deterministic[arm+'_correction']).max())
        gate('deterministic_budget/'+arm,deterministic[arm+'_max_budget'].max(),lim['relative_ligand_budget'])
        gate('deterministic_transport/'+arm,deterministic[arm+'_max_transport'].max(),lim['transport_sum'])
    gate('reference_paths',path_error.max(),lim['reference_endpoint'])
    gate('reference_windows',window_error.max(),lim['reference_endpoint'])
    gate('reference_solver_difference',solver_error,lim['reference_solver_difference'])
    contexts={'shared':context_reconstruction(cfg,shared),'local':context_reconstruction(cfg,data)}
    for name,value in crossed_contrasts(contexts).items():gate('timestep_paired_decision/'+name,value[0]['resolved']!=value[1]['resolved'],lim['paired_decision_disagreements'])
    return checks,dict(projection=projection,reference_count=len(refs),reference_path_error_by_step=path_error.tolist(),reference_window_error_by_step=window_error.tolist(),reference_solver_difference=solver_error)


def audit(root):
    started=time.perf_counter();root=Path(root)
    read=lambda name:json.loads((root/name).read_text())
    cfg,result=read('registration.json'),read('result.json');B=bounds(cfg['parameters'])
    initial=dict(np.load(root/'initial.npz',allow_pickle=False));data=dict(np.load(root/'arrays.npz',allow_pickle=False))
    checks=[]
    def check(name,value,limit=0.):
        checks.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(np.isfinite(value) and value<=limit)))
    check('registration_hash',sha(root/'registration.json')!=result['protocol_sha256'])
    for label in ['parent','shared']:
        for name,pin in cfg[label]['hashes'].items():check(label+'/'+name,sha(Path(cfg[label]['root'])/name)!=pin)
    for name,pin in result['artifact_hashes'].items():check('artifact/'+name,sha(root/name)!=pin)
    repo=Path(__file__).resolve().parents[2];sources=read('sources.json')
    required=['embryo/growing_local_formation.py','embryo/growing_local_transport.py',
        'benchmarks/stage_response/growing_local_formation.py','benchmarks/stage_response/growing_local_formation_audit.py',
        'tests/test_growing_local_formation.py','tests/test_growing_local_formation_audit.py','tests/test_growing_local_transport.py',
        'docs/growing_local_formation_protocol.json','docs/growing_local_uniform_spectrum.json',
        'tests/test_growing_local_physics.py','docs/growing_local_transport_preflight.json']
    for name in required:check('sources/required/'+name,name not in sources)
    for name,pin in sources.items():
        relative=Path(name)
        if relative.is_absolute():relative=relative.relative_to(repo)
        check('snapshot/'+str(relative),sha(root/'source'/relative)!=pin)
        check('live/'+str(relative),sha(repo/relative)!=pin)
    sharedroot=Path(cfg['shared']['root']);sharedcfg=json.loads((sharedroot/'registration.json').read_text())
    shared=dict(np.load(sharedroot/'arrays.npz',allow_pickle=False));sharedresult=json.loads((sharedroot/'result.json').read_text())
    prereq=bool(sharedresult['numerical_pass'] and json.loads((sharedroot/'independent_audit.json').read_text())['qualified'])
    check('qualified_shared_controls',not prereq)
    check('verified_shared_controls',not json.loads((sharedroot/'verification.json').read_text())['passed'])
    for key in ['parameters','ligand_parameters','cells','initial_cell','initial_ligand','omega','fine_step','coarse_factor','readout_times','duration','noise_stop','sample_interval','readout_window','division_time','daughter_fractions','batches']:
        check('unchanged/'+key,cfg[key]!=sharedcfg[key])
    check('bounded_cohort',cfg['populations']!=24 or cfg['cells']!=16 or cfg['arms']!=['undivided','divided'] or cfg['contexts']!=['shared','local'] or cfg['context']!='local')
    check('bounded_transport',cfg['diffusivity']!=.0825)
    for name in ['initial.npz','deterministic_initial.npz']:check('copied_input/'+name,sha(root/name)!=cfg['shared']['hashes'][name])
    check('initial_root',not np.array_equal(initial['x'],np.broadcast_to(cfg['initial_cell'],(24,16,4))))
    check('initial_ligand',not np.array_equal(initial['F'],np.full((24,16),cfg['initial_ligand'])))
    check('initial_total',not np.array_equal(initial['initial_total'],initial['F'].sum(-1)))
    check('population_ids',not np.array_equal(data['ids'],np.arange(24)) or not np.array_equal(initial['ids'],np.arange(24)))
    geometries={'undivided':ring_geometry(np.ones(cfg['cells']),cfg['diffusivity']),
        'divided':ring_geometry(np.tile(cfg['daughter_fractions'],cfg['cells']),cfg['diffusivity'])}
    geometry={label:geometry_reconstruction(cfg,geometries[arm]) for label,arm in [('prefix','undivided'),('divided','divided')]}
    compare_structure(check,'geometry',read('geometry.json'),geometry)
    check('transport_preflight/snapshot_copy',sha(root/'transport_preflight.json')!=sources['docs/growing_local_transport_preflight.json'])
    preflight=read('transport_preflight.json')
    compare_structure(check,'transport_preflight/pre',preflight['pre'],geometry['prefix'])
    compare_structure(check,'transport_preflight/post',preflight['post'],geometry['divided'])
    for row in preflight['manufactured']:
        errors=np.asarray(row['errors']);orders=np.log2(errors[:-1]/errors[1:])
        check('transport_preflight/'+row['mesh']+'/orders',abs(np.asarray(row['orders'])-orders).max(),1e-12)
        check('transport_preflight/'+row['mesh']+'/reported_all_pairs',row['strict_all_pairs_second_order']!=bool(np.all(orders>1.8)))
        check('transport_preflight/'+row['mesh']+'/reported_last_two',row['last_two_pairs_second_order']!=bool(np.all(orders[-2:]>1.8)))
    validate_spectrum(cfg,json.loads((root/'source/docs/growing_local_uniform_spectrum.json').read_text()),geometries,check)
    validate_local_arrays(cfg,initial,data,geometries,check)
    # Reusing controls means immutable external arrays, not another integration.
    # Their random inputs, event clocks and capacity mapping must be paired.
    for field in ['coarse_xi','temporal_bridge','branch_xi','branch_temporal_bridge','event_coarse_xi','event_temporal_bridge','event_last_xi','undivided_last_xi','divided_last_xi','last_noise_on','dt','prefix_times','post_times','capacities_undivided','capacities_divided','family_divided','ids']:
        check('shared_pairing/'+field,not np.array_equal(data[field],shared[field]))
    contexts={'shared':context_reconstruction(cfg,shared),'local':context_reconstruction(cfg,data)}
    compare_structure(check,'reported/contexts',result['contexts'],contexts)
    rows=[dict(row,context=context) for context in ['shared','local'] for row in contexts[context]['rows']]
    compare_structure(check,'reported/rows',result['rows'],rows)
    compare_structure(check,'reported/contrasts',result['contrasts'],crossed_contrasts(contexts))
    # The pinned shared numerical reference index is copied, not refitted.
    spec=cfg['shared_references'];sourcefile=Path(spec['source_root'])/spec['source_file']
    check('shared_reference/source_hash',sha(sourcefile)!=spec['source_sha256'])
    selected=[row for row in json.loads(sourcefile.read_text()) if row['arm']==spec['select_arm'] and row['population_id'] in spec['population_ids'] and row['method'] in spec['methods']]
    index=[dict(population_id=row['population_id'],arm=row['arm'],method=row['method'],source_sha256=spec['source_sha256'],row_sha256=hashlib.sha256(json.dumps(row,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()) for row in selected]
    compare_structure(check,'shared_reference/index',read('shared_reference_index.json'),index)
    check('shared_reference/coverage',len(selected)!=4)
    detinitial=dict(np.load(root/'deterministic_initial.npz',allow_pickle=False));det=dict(np.load(root/'deterministic.npz',allow_pickle=False))
    for field in ['coarse_xi','temporal_bridge','branch_xi','branch_temporal_bridge','event_last_xi','event_coarse_xi','event_temporal_bridge','last_noise_on','undivided_last_xi','divided_last_xi']:
        check('deterministic/no_randomness/'+field,np.count_nonzero(det[field]))
    refs=read('references.json')
    check('reference/declared_input',cfg['references']['population_ids']!=[0,1] or cfg['references']['methods']!=['BDF','Radau'] or cfg['references']['count']!=8 or cfg['references']['initial_amplitude_index']!=2)
    validate_references(cfg,detinitial,det,refs,geometries,check)
    numerical,metadata=numerical_reconstruction(cfg,initial,data,detinitial,det,refs,shared,geometry)
    numerical.append(dict(name='qualified_shared_controls',value=float(not prereq),limit=0.,passed=prereq))
    named={row['name']:row for row in result['checks']};independent={row['name']:row for row in numerical}
    check('reported/unique_numerical_names',len(named)!=len(result['checks']))
    check('reported/numerical_names',set(named)!=set(independent))
    for name,value in independent.items():
        if name not in named:continue
        compare_structure(check,'reported/gate/'+name,named[name],value)
    check('reported/complete',not result['complete'])
    check('reported/version',result['version']!=cfg['version'])
    check('reported/numerical_pass',result['numerical_pass']!=all(item['passed'] for item in numerical))
    check('producer_qualified',not result['numerical_pass'])
    check('reported/population_ids',result['population_ids']!=list(range(24)))
    check('reported/no_new_histories',result['new_developmental_histories']!=0)
    for key,value in metadata.items():compare_structure(check,'reported/'+key,result[key],value)
    passed=all(row['passed'] for row in checks);numeric=all(row['passed'] for row in numerical)
    return dict(version='growing-local-formation-independent-audit-v1',passed=passed,numerical_pass=numeric,qualified=passed and numeric,
        checks=checks,numerical_checks=numerical,result_sha256=sha(root/'result.json'),elapsed_seconds=time.perf_counter()-started,
        limitations='No producer imports or new integrations. Saved events, geometry, spectra, Gaussian inputs, updates, windows, ligand amounts and all reported decisions reconstructed; unsaved all-step maxima remain producer records. One abstract periodic1D material ring, no new zygote histories or3D mechanics.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root');args=parser.parse_args()
    outcome=audit(args.root)
    (Path(args.root)/'independent_audit.json').write_text(json.dumps(outcome,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(passed=outcome['passed'],numerical_pass=outcome['numerical_pass'],qualified=outcome['qualified'],checks=len(outcome['checks']),numerical_checks=len(outcome['numerical_checks']),failed=[row for row in outcome['checks']+outcome['numerical_checks'] if not row['passed']])))
    raise SystemExit(0 if outcome['qualified'] else 1)
