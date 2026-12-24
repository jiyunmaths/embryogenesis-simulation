"""Independent physics and saved-data audit for fresh identity preparations.

No producer RHS, classifier, new trajectory integration, or fitted kinetics is
used here. Fresh chemical preparations are not independent zygote histories.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import time

import numpy as np
from scipy.optimize import linear_sum_assignment


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()


def bounds(p):
    return np.array([(p['vsg1']+p['vsg2'])/p['kdg'],
                     (p['vsn1']+p['vsn2'])/p['kdn'],
                     (p['vsfr1']+p['vsfr2'])/p['kdfr'],1.])


def bands(GN,B):
    gn=np.asarray(GN)/np.asarray(B)[:2];g,n=gn[...,0],gn[...,1]
    return np.where((n>=.8)&(g<=.1),0,np.where((g>=.8)&(n<=.1),1,
                    np.where((g>=.25)&(n>=.25),2,3)))


def regulator_fluxes(cfg,x,S):
    p=cfg['parameters'];G,N,R,E=np.moveaxis(np.asarray(x),-1,0)
    h=lambda value,k,power:value**power/(k**power+value**power)
    prod=np.stack([
        (p['vsg1']*h(E,p['Kag1'],p['r'])+p['vsg2']*h(G,p['Kag2'],p['s']))/(1+(N/p['Kig'])**p['q']),
        (p['vsn1']/(1+(E/p['Kin1'])**p['u'])+p['vsn2']*h(N,p['Kan'],p['v']))/(1+(G/p['Kin2'])**p['w']),
        p['vsfr1']/(1+N/p['Kifr'])+p['vsfr2']*h(G,p['Kafr'],1),
        p['va']*R*np.asarray(S)/(p['Kd']+np.asarray(S))*(1-E)/(p['Ka']+1-E),
    ],axis=-1)
    loss=np.stack([p['kdg']*G,p['kdn']*N,p['kdfr']*R,p['vin']*E/(p['Ki']+E)],axis=-1)
    return prod,loss


def ligand_source(cfg,N):
    p=cfg['ligand_parameters'];u=np.asarray(N)**p['z']
    return p['basal']+p['vsf']*u/(p['Kaf']**p['z']+u)


def garden_rates(cfg,y,signal,V):
    """15n=x4n,F_n,GNquad2n,GNRP3n,GNRD3n,FP_n,FD_n.

    Physical ligand evolves in isolated compartments. It neither controls the
    supplied receptor signal nor exchanges with an implicit bath/neighbour.
    """
    y=np.asarray(y);V=np.asarray(V);n=len(V);shape=y.shape[:-1]
    x=y[...,:4*n].reshape(shape+(n,4));F=y[...,4*n:5*n]
    prod,loss=regulator_fluxes(cfg,x,signal);q=ligand_source(cfg,x[...,1]);decay=cfg['ligand_parameters']['kdf']*F
    return np.concatenate([(prod-loss).reshape(shape+(4*n,)),q-decay,
        x[...,:2].reshape(shape+(2*n,)),(prod[...,:3]*V[:,None]).reshape(shape+(3*n,)),
        (loss[...,:3]*V[:,None]).reshape(shape+(3*n,)),q*V,decay*V],axis=-1)


def birth_map(y,V,gene_origin,F_origin,fractions,divide=True):
    """Physical/counter mapping; no analysis-counter reset at birth."""
    y=np.asarray(y);V=np.asarray(V);gene_origin=np.asarray(gene_origin);F_origin=np.asarray(F_origin)
    n=len(V);f=np.asarray(fractions)
    if not divide:return y.copy(),V.copy(),gene_origin.copy(),F_origin.copy()
    if f.shape!=(2,) or not np.isfinite(f).all() or not(f>0).all() or abs(f.sum()-1)>1e-15:
        raise ValueError('Positive conservative daughter fractions required')
    x=np.repeat(y[:4*n].reshape(n,4),2,axis=0);x[:,:3]*=np.tile(.5/f,n)[:,None]
    F=np.repeat(y[4*n:5*n],2);I=np.repeat(y[5*n:7*n].reshape(n,2),2,axis=0)
    P=.5*np.repeat(y[7*n:10*n].reshape(n,3),2,axis=0)
    D=.5*np.repeat(y[10*n:13*n].reshape(n,3),2,axis=0)
    PF=np.repeat(y[13*n:14*n],2)*np.tile(f,n);DF=np.repeat(y[14*n:15*n],2)*np.tile(f,n)
    W=np.repeat(V,2)*np.tile(f,n);G0=.5*np.repeat(gene_origin,2,axis=0);Q0=np.repeat(F_origin,2)*np.tile(f,n)
    return np.r_[x.ravel(),F,I.ravel(),P.ravel(),D.ravel(),PF,DF],W,G0,Q0


def balance_residuals(y,V,G0,F0):
    y=np.asarray(y);V=np.asarray(V);n=len(V);shape=y.shape[:-1]
    x=y[...,:4*n].reshape(shape+(n,4));F=y[...,4*n:5*n]
    P=y[...,7*n:10*n].reshape(shape+(n,3));D=y[...,10*n:13*n].reshape(shape+(n,3))
    PF=y[...,13*n:14*n];DF=y[...,14*n:15*n]
    gr=V[:,None]*x[...,:3]-G0-P+D;fr=V*F-F0-PF+DF
    gs=np.maximum.reduce([np.broadcast_to(G0,P.shape),abs(P),abs(D),np.full(P.shape,1e-300)])
    fs=np.maximum.reduce([np.broadcast_to(F0,PF.shape),abs(PF),abs(DF),np.full(PF.shape,1e-300)])
    return gr,fr,gr/gs,fr/fs


def formation_step(cfg,x,F,dt,xi,noise_on):
    """Independent concentration EM step with the declared projected coordinates."""
    x=np.asarray(x);F=np.asarray(F);prod,loss=regulator_fluxes(cfg,x,F)
    new=x+dt*(prod-loss)
    if noise_on:new[...,:3]+=np.sqrt(dt*(prod[...,:3]+loss[...,:3])/cfg['omega'])*np.asarray(xi)
    raw=new.copy();new=np.maximum(new,0.);new[...,3]=np.minimum(new[...,3],1.)
    q=ligand_source(cfg,x[...,1]);source=q.sum(-1);oldQ=F.sum(-1)
    # Full shared finite-pool concentrations (all declared sources are uniform).
    newF=F+dt*(q.mean(-1,keepdims=True)-cfg['ligand_parameters']['kdf']*F)
    return new,newF,raw,dt*source,dt*cfg['ligand_parameters']['kdf']*oldQ


def fd_jacobian(fun,x,scales,step=1e-6):
    x=np.asarray(x);scales=np.asarray(scales)
    return np.column_stack([(fun(x+step*e)-fun(x-step*e))/(2*step*s)
                            for e,s in zip(np.diag(scales),scales)])


def eigen_error(a,b):
    a,b=np.asarray(a,dtype=complex),np.asarray(b,dtype=complex)
    if a.shape!=b.shape:return float('inf')
    i,j=linear_sum_assignment(abs(a[:,None]-b[None,:]));return float(abs(a[i]-b[j]).max(initial=0.))


def digest(*arrays):
    h=hashlib.sha256()
    for a in arrays:
        a=np.ascontiguousarray(a);h.update(str((a.shape,a.dtype.str)).encode());h.update(a.tobytes())
    return h.hexdigest()


def clean(value):
    if isinstance(value,np.ndarray):return clean(value.tolist())
    if isinstance(value,np.generic):return clean(value.item())
    if isinstance(value,dict):return {k:clean(v) for k,v in value.items()}
    if isinstance(value,(list,tuple)):return [clean(v) for v in value]
    if isinstance(value,float) and not np.isfinite(value):return None
    return value


def compare(check,name,actual,expected,atol=0.):
    if isinstance(expected,dict):
        check(name+'/keys',set(actual)!=set(expected))
        for k,v in expected.items():
            if k in actual:compare(check,name+'/'+str(k),actual[k],v,atol)
    elif isinstance(expected,(list,tuple)):
        check(name+'/length',len(actual)!=len(expected))
        for i,(a,b) in enumerate(zip(actual,expected)):compare(check,name+'/'+str(i),a,b,atol)
    elif isinstance(expected,(bool,int,str)) or expected is None:check(name,actual!=expected)
    else:check(name,abs(actual-expected),atol)


def formation_config(protocol):
    return {**protocol['formation'],**{k:protocol[k] for k in ['parameters','ligand_parameters','initial_cell']}}


def garden_config(protocol):
    return {**protocol['garden'],**{k:protocol[k] for k in ['parameters','ligand_parameters','common_signal']}}


def gaussian_receipts(cfg,data,check):
    """Reproduce only registered draws; no chemical trajectory is integrated."""
    marks=cfg['readout_times'];h=cfg['fine_step'];dt=2*h;n=cfg['cells']
    for bi,batch in enumerate(cfg['batches']):
        ids=np.asarray(batch['ids']);shape=(len(ids),n,3)
        rng=np.random.Generator(np.random.PCG64(batch['noise_seed']))
        bridge=np.random.Generator(np.random.PCG64(batch['bridge_seed']))
        cursor=0
        for ti,t in enumerate(marks):
            if t<=cfg['noise_stop']:
                target=round(t/dt);xi=zeta=None
                while cursor<target:
                    count=min(500,target-cursor)
                    xi=rng.standard_normal((count,)+shape)[-1]
                    zeta=bridge.standard_normal((count,)+shape)[-1];cursor+=count
                expected=np.stack([(xi-zeta)/np.sqrt(2),xi])
                check(f'formation/random/{bi}/{ti}/draws',float(abs(np.take(data['last_xi'][:,ti],ids,axis=1)-expected).max()))
                check(f'formation/random/{bi}/{ti}/bridge',float(abs(data['last_bridge'][ti,ids]-zeta).max()))
            else:
                check(f'formation/random/{bi}/{ti}/off_draws',float(abs(np.take(data['last_xi'][:,ti],ids,axis=1)).max()))
                check(f'formation/random/{bi}/{ti}/off_bridge',float(abs(data['last_bridge'][ti,ids]).max()))


def audit_formation(protocol,data,check):
    cfg=formation_config(protocol);lim=protocol['formation_limits'];B=bounds(cfg['parameters'])
    n,P,T=cfg['cells'],cfg['populations'],len(cfg['readout_times']);dt=np.array([cfg['fine_step'],2*cfg['fine_step']])
    times=np.arange(round(cfg['duration']/cfg['sample_interval'])+1)*cfg['sample_interval'];S=len(times)
    check('formation/times',not np.array_equal(data['times'],times));check('formation/dt',not np.array_equal(data['dt'],dt))
    check('formation/ids',not np.array_equal(data['ids'],np.arange(P)))
    check('formation/conditions',not np.array_equal(data['conditions'],cfg['conditions']))
    check('formation/state_shape',data['state'].shape!=(2,S,2,P,n,4))
    check('formation/F_shape',data['ligand'].shape!=(2,S,2,P,n))
    expected_x=np.broadcast_to(np.asarray(cfg['initial_cell']),(2,2,P,n,4));expected_F=np.full((2,2,P,n),cfg['initial_ligand'])
    check('formation/initial/x',not np.array_equal(data['state'][:,0],expected_x))
    check('formation/initial/F',not np.array_equal(data['ligand'][:,0],expected_F))
    for field in ['production','degradation','integral_GN','block_GN']:check('formation/initial/'+field,float(abs(data[field][:,0]).max()))
    for field in ['state','ligand','production','degradation','integral_GN','block_GN','window_GN','old_state','old_ligand','last_xi','last_bridge']:
        check('formation/finite/'+field,not np.isfinite(data[field]).all())
    x,F=data['state'],data['ligand'];Q=F.sum(-1);prod,loss=data['production'],data['degradation']
    origin=np.full((2,2,P),n*cfg['initial_ligand'])
    check('formation/origin',not np.array_equal(data['initial_total'],origin[0]))
    residual=Q-origin[:,None]-prod+loss
    denominator=np.maximum.reduce([np.broadcast_to(origin[:,None],Q.shape),abs(prod),abs(loss)])
    budget=float(abs(residual/denominator).max());check('formation/budget',budget,lim['relative_ligand_budget'])
    check('formation/reported_budget_bound',max(0.,budget-float(data['max_budget'].max())),1e-13)
    check('formation/reported_budget',float(data['max_budget'].max()),lim['relative_ligand_budget'])
    spread=float(np.ptp(F,axis=-1).max());check('formation/shared_F',spread,lim['shared_spread'])
    check('formation/reported_shared',float(data['max_shared'].max()),lim['shared_spread'])
    physical=max(0.,float(-x.min()),float((x[...,3]-1).max()),float(-F.min()))
    check('formation/physical',physical);check('formation/reported_physical',not np.asarray(data['all_physical']).all())
    for name in ['max_noiseoff_cell_spread','max_noiseoff_preparation_spread']:
        check('formation/'+name,float(data[name].max()),lim['shared_spread'])
    rootmotion=float(abs((x[:,:,1]-np.asarray(cfg['initial_cell']))/B).max())
    check('formation/noiseoff_root',rootmotion,lim['noiseoff_root_motion'])
    check('formation/reported_noiseoff_root',float(data['max_noiseoff_root_motion'].max()),lim['noiseoff_root_motion'])
    check('formation/noiseoff_sampled_cellspread',float(np.ptp(x[:,:,1],axis=-2).max()),lim['shared_spread'])
    check('formation/noiseoff_sampled_prepspread',float(np.ptp(x[:,:,1],axis=2).max()),lim['shared_spread'])
    steps=np.rint(cfg['duration']/dt).astype(int)
    check('formation/steps',not np.array_equal(data['steps'],steps))
    check('formation/cell_steps',not np.array_equal(data['cell_steps'],steps*n))
    check('formation/cell_time',not np.array_equal(data['cell_time'],np.full(2,n*cfg['duration'])))
    for name,source in [('final_state','state'),('final_ligand','ligand'),('final_production','production'),('final_degradation','degradation')]:
        check('formation/'+name,not np.array_equal(data[name],data[source][:,-1]))
    reconstructed=[]
    for ti,t in enumerate(cfg['readout_times']):
        end=round(t/cfg['sample_interval']);start=round((t-cfg['readout_window'])/cfg['sample_interval'])
        quad=(data['integral_GN'][:,end]-data['integral_GN'][:,start])/cfg['readout_window']
        block=data['block_GN'][:,start+1:end+1].mean(1)
        check(f'formation/windows/{ti}/quadrature',float(abs(quad-data['window_GN'][:,ti]).max()),lim['window_reconstruction'])
        check(f'formation/windows/{ti}/blocks',float(abs(block-data['window_GN'][:,ti]).max()),lim['window_reconstruction'])
        reconstructed.append(block)
        for ri in range(2):
            noise=t<=cfg['noise_stop'];check(f'formation/noise_clock/{ri}/{ti}',bool(data['last_noise_on'][ri,ti])!=noise)
            for condition in range(2):
                oldx,oldF=data['old_state'][ri,ti,condition],data['old_ligand'][ri,ti,condition]
                new,newF,raw,_,_=formation_step(cfg,oldx,oldF,dt[ri],data['last_xi'][ri,ti],noise and condition==0)
                check(f'formation/update/{ri}/{ti}/{condition}/x',float(abs(new-data['state'][ri,end,condition]).max()),lim['independent_sample_update'])
                check(f'formation/update/{ri}/{ti}/{condition}/F',float(abs(newF-data['ligand'][ri,end,condition]).max()),lim['independent_sample_update'])
    windows=np.stack(reconstructed,axis=1);codes=bands(windows,B)
    fraction=np.stack([(codes==code).mean(-1) for code in range(4)],axis=-1)
    # Distributional clock gates pool preparations/cells. Individual cell
    # choices remain saved and are not silently promoted to path convergence.
    check('formation/paired_band_fractions',float(abs(fraction[0].mean(2)-fraction[1].mean(2)).max()),lim['fine_coarse_band_fraction'])
    check('formation/paired_mean_GN',float(abs((windows[0].mean((2,3))-windows[1].mean((2,3)))/B[:2]).max()),lim['fine_coarse_mean_GN'])
    opposing=((codes==0).sum(-1)>=2)&((codes==1).sum(-1)>=2)
    retained=opposing.all(1)
    check('formation/retained_fraction_clock',float(abs(retained[0].mean(-1)-retained[1].mean(-1)).max()),lim['retained_fraction_step_difference'])
    check('formation/condition_decisions',int(np.count_nonzero((retained[0].sum(-1)>=6)!=(retained[1].sum(-1)>=6))),lim['condition_decision_disagreements'])
    for ri in range(2):
        hit_fraction=np.asarray(data['hits'][ri])/(n*steps[ri]);correction_rate=np.asarray(data['correction'][ri])/(B*n*cfg['duration'])
        check(f'formation/projection_hits/{ri}',float(hit_fraction.max()),lim['projection_hit_fraction'])
        check(f'formation/projection_rate/{ri}',float(correction_rate.max()),lim['normalized_projection_rate'])
        check(f'formation/noiseoff_projection/{ri}',float(np.asarray(data['hits'][ri,1]).max()))
    gaussian_receipts(cfg,data,check)
    return dict(window_GN=windows,codes=codes,fractions=fraction,budget=budget,shared_spread=spread,root_motion=rootmotion)


def garden_tasks(protocol):
    cfg=protocol['garden']
    noisy=[dict(kind='noisy',source_clock=ci,pi=pi,context=context,count=count,solver=solver,
        key=f'c{ci}-{pi:02d}-{context}-{count}-{solver}')
        for ci in range(2) for pi in range(cfg['populations']) for context in cfg['contexts']
        for count in cfg['counts'] for solver in cfg['solvers']]
    naive=[dict(kind='naive',source_clock=0,pi=0,context=context,count=count,solver=solver,
        key=f'naive-{context}-{count}-{solver}')
        for context in cfg['contexts'] for count in cfg['counts'] for solver in cfg['solvers']]
    return noisy+naive


def garden_source(protocol,initial,task):
    n=protocol['garden']['cells'];V=np.ones(n)
    if task['kind']=='naive':
        x=np.broadcast_to(np.asarray(protocol['initial_cell']),(n,4)).copy()
        F=np.full(n,protocol['formation']['initial_ligand'])
    else:
        x=np.asarray(initial['x'][task['source_clock'],task['pi']]).copy()
        F=np.asarray(initial['F'][task['source_clock'],task['pi']]).copy()
    y=np.r_[x.ravel(),F,np.zeros(10*n)]
    meta=dict(capacities=V,ancestor=np.arange(n),path=np.full(n,'',dtype='U2'),
        parent_index=np.full(n,-1,int),generation=np.zeros(n,int),GNR_origin=V[:,None]*x[:,:3],F_origin=V*F)
    return y,meta


def lineage_birth(cfg,y,meta,divide):
    z,V,G0,F0=birth_map(y,meta['capacities'],meta['GNR_origin'],meta['F_origin'],cfg['division_fractions'],divide)
    if not divide:return z,{k:np.asarray(v).copy() for k,v in meta.items()}
    n=len(meta['capacities'])
    return z,dict(capacities=V,ancestor=np.repeat(meta['ancestor'],2),
        path=np.asarray([str(old)+str(child) for old in meta['path'] for child in range(2)],dtype='U2'),
        parent_index=np.repeat(np.arange(n),2),generation=np.repeat(meta['generation'],2)+1,GNR_origin=G0,F_origin=F0)


def garden_upper(cfg,y,V):
    n=len(V);x=y[:4*n].reshape(n,4);upper=np.maximum(x,bounds(cfg['parameters']));upper[:,3]=1.
    Fmax=np.maximum(y[4*n:5*n],ligand_source(cfg,upper[:,1])/cfg['ligand_parameters']['kdf'])
    return np.r_[upper.ravel(),Fmax]


def collect_garden(protocol,initial,formation,root,check):
    cfg=garden_config(protocol);lim=protocol['garden_limits'];B=bounds(cfg['parameters']);root=Path(root)
    maxima={key:0. for key in ['initial','rhs','window','event_map','event_conservation','physical_box',
        'gene_budget','ligand_budget','full_history_ligand','prefix','solver_path','solver_window']}
    collected={};prefixes={};comparison={};records=[]
    for task in garden_tasks(protocol):
        key=task['key'];label='garden/'+key+'/';y,meta=garden_source(protocol,initial,task)
        source_x=y[:4*cfg['cells']].reshape(cfg['cells'],4);source_F=y[4*cfg['cells']:5*cfg['cells']]
        if task['kind']=='noisy':
            ci,pi=task['source_clock'],task['pi'];Q0=cfg['cells']*protocol['formation']['initial_ligand']
            oldP=formation['final_production'][ci,0,pi];oldD=formation['final_degradation'][ci,0,pi]
        else:Q0=float(source_F.sum());oldP=oldD=0.
        phase_data=[]
        with np.load(root/'cases'/(key+'.npz'),allow_pickle=False) as data:
            for name,expected in [('source_GNRE',source_x),('source_F',source_F),('source_capacities',meta['capacities']),('readout_times',np.asarray(cfg['readout_times']))]:
                check(label+'source/'+name,not np.array_equal(data[name],expected))
            for phase,(start,end) in enumerate(zip(cfg['segments'][:-1],cfg['segments'][1:])):
                if phase:
                    previous=phase_data[-1];birth=task['count']=='divided' and start in cfg['division_times']
                    z,postmeta=lineage_birth(cfg,y,meta,birth);bi=phase-1;prefix=f'boundary{bi}_'
                    check(label+prefix+'time',float(abs(data[prefix+'time']-start)))
                    check(label+prefix+'before',not np.array_equal(data[prefix+'state_before'],y))
                    err=float(not np.array_equal(data[prefix+'state_after'],z));check(label+prefix+'after',err);maxima['event_map']=max(maxima['event_map'],err)
                    kind='division' if birth else 'input_restore' if start==cfg['input_restore'] else 'identity'
                    check(label+prefix+'kind',str(data[prefix+'kind'])!=kind)
                    for field,value in meta.items():check(label+prefix+field+'_before',not np.array_equal(data[prefix+field+'_before'],value))
                    for field,value in postmeta.items():check(label+prefix+field+'_after',not np.array_equal(data[prefix+field+'_after'],value))
                    prevS=cfg['garden_signals'][task['context']] if cfg['segments'][phase-1]<cfg['input_restore'] else cfg['common_signal']
                    nextS=cfg['garden_signals'][task['context']] if start<cfg['input_restore'] else cfg['common_signal']
                    check(label+prefix+'signal_before',float(abs(data[prefix+'signal_before']-prevS).max()))
                    check(label+prefix+'signal_after',float(abs(data[prefix+'signal_after']-nextS).max()))
                    if birth:
                        nold=len(meta['capacities']);xold=y[:4*nold].reshape(nold,4);xnew=z[:8*nold].reshape(nold,2,4)
                        W=postmeta['capacities'].reshape(nold,2)
                        ga=(xnew[:,:,:3]*W[:,:,None]).sum(1)-meta['capacities'][:,None]*xold[:,:3]
                        fa=(z[8*nold:10*nold].reshape(nold,2)*W).sum(1)-meta['capacities']*y[4*nold:5*nold]
                        for mother in range(nold):
                            check(label+prefix+f'conservation/{mother}',max(float(abs(ga[mother]).max()),abs(float(fa[mother]))),lim['event_conservation'])
                        conservation=max(float(abs(ga).max()),float(abs(fa).max()),abs(float(postmeta['capacities'].sum()-meta['capacities'].sum())))
                        maxima['event_conservation']=max(maxima['event_conservation'],conservation)
                    y,meta=z,postmeta
                prefix=f'phase{phase}_';V=meta['capacities'];n=len(V)
                S=cfg['garden_signals'][task['context']] if start<cfg['input_restore'] else cfg['common_signal']
                state=data[prefix+'state'];times=data[prefix+'times'];internal=data[prefix+'internal_state'];it=data[prefix+'internal_times']
                expected_times=np.arange(round(start/cfg['sample_interval']),round(end/cfg['sample_interval'])+1)*cfg['sample_interval']
                check(label+prefix+'times',not np.array_equal(times,expected_times))
                check(label+prefix+'shape',state.shape!=(len(times),15*n) or internal.shape!=(len(it),15*n))
                check(label+prefix+'internal_clock',it[0]!=start or it[-1]!=end or not(np.diff(it)>0).all())
                for field in ['state','internal_state','rhs','signal','physical_upper']:check(label+prefix+'finite/'+field,not np.isfinite(data[prefix+field]).all())
                for field,value in meta.items():check(label+prefix+'meta/'+field,not np.array_equal(data[prefix+field],value))
                for field,value in [('sampled',state[0]),('internal',internal[0]),('saved',data[prefix+'initial'])]:
                    error=float(not np.array_equal(value,y));check(label+prefix+'initial/'+field,error);maxima['initial']=max(maxima['initial'],error)
                check(label+prefix+'endpoint',not np.array_equal(state[-1],internal[-1]))
                check(label+prefix+'signal',float(abs(data[prefix+'signal']-S).max()))
                rates=garden_rates(cfg,state,S,V);err=float(abs(rates-data[prefix+'rhs']).max());check(label+prefix+'rhs',err,lim['independent_rhs']);maxima['rhs']=max(maxima['rhs'],err)
                upper=garden_upper(cfg,y,V);check(label+prefix+'upper',float(abs(upper-data[prefix+'physical_upper']).max()),1e-12)
                for description,values in [('sampled',state),('accepted',internal)]:
                    normalized=values[:,:5*n]/upper;violation=max(0.,float(-normalized.min()),float((normalized-1).max()))
                    check(label+prefix+description+'/physical',violation,lim['physical_box']);maxima['physical_box']=max(maxima['physical_box'],violation)
                    _,_,gr,fr=balance_residuals(values,V,meta['GNR_origin'],meta['F_origin'])
                    ge,fe=float(abs(gr).max()),float(abs(fr).max())
                    check(label+prefix+description+'/gene_budget',ge,lim['relative_gene_budget']);check(label+prefix+description+'/ligand_budget',fe,lim['relative_ligand_budget'])
                    maxima['gene_budget']=max(maxima['gene_budget'],ge);maxima['ligand_budget']=max(maxima['ligand_budget'],fe)
                    Q=values[:,4*n:5*n]@V;newP=values[:,13*n:14*n].sum(-1);newD=values[:,14*n:15*n].sum(-1)
                    residual=Q-Q0-oldP+oldD-newP+newD
                    denom=np.maximum.reduce([np.full(len(values),Q0),abs(oldP+newP),abs(oldD+newD)])
                    err=float(abs(residual/denom).max());check(label+prefix+description+'/formation_plus_garden_ligand',err,lim['relative_ligand_budget']);maxima['full_history_ligand']=max(maxima['full_history_ligand'],err)
                    check(label+prefix+description+'/nonnegative_counters',max(0.,float(-values[:,5*n:].min())),lim['physical_box'])
                    check(label+prefix+description+'/monotone_counters',max(0.,float(-np.diff(values[:,5*n:],axis=0).min())),lim['physical_box'])
                phase_data.append(dict(state=state.copy(),times=times.copy(),internal_times=it.copy(),internal_state=internal.copy(),meta={k:np.asarray(v).copy() for k,v in meta.items()},signal=S))
                y=state[-1].copy()
            readouts=[]
            for wi,t in enumerate(cfg['readout_times']):
                phase=int(np.searchsorted(cfg['segments'][1:],t,side='left'));part=phase_data[phase];values=part['state'];n=len(part['meta']['capacities'])
                hi=round((t-part['times'][0])/cfg['sample_interval']);lo=round((t-cfg['readout_window']-part['times'][0])/cfg['sample_interval'])
                GN=((values[hi,5*n:7*n]-values[lo,5*n:7*n])/cfg['readout_window']).reshape(n,2)
                prefix=f'w{wi}_';check(label+prefix+'clock',float(abs(data[prefix+'time']-t)))
                check(label+prefix+'phase',int(data[prefix+'phase_index'])!=phase)
                err=float(abs(data[prefix+'GN']-GN).max());check(label+prefix+'window',err,lim['independent_window']);maxima['window']=max(maxima['window'],err)
                for field,expected in [('GNRE',values[hi,:4*n].reshape(n,4)),('F',values[hi,4*n:5*n]),('state',values[hi]),('signal',np.full(n,part['signal']))]:
                    check(label+prefix+field,not np.array_equal(data[prefix+field],expected))
                for field,expected in part['meta'].items():check(label+prefix+'meta/'+field,not np.array_equal(data[prefix+field],expected))
                readouts.append(dict(GN=GN,GNRE=values[hi,:4*n].reshape(n,4),F=values[hi,4*n:5*n],state=values[hi].copy(),signal=part['signal'],**part['meta']))
            collected[key]=dict(task=task,windows=readouts,final_state=y,final_meta=meta)
            pk=(task['kind'],task['source_clock'],task['pi'],task['context'],task['solver'])
            sig=digest(phase_data[0]['times'],phase_data[0]['state'],phase_data[0]['internal_times'],phase_data[0]['internal_state'])
            if task['count']=='undivided':prefixes[pk]=sig
            else:
                err=float(prefixes[pk]!=sig);check(label+'count_prefix',err);maxima['prefix']=max(maxima['prefix'],err)
            pk=(task['kind'],task['source_clock'],task['pi'],task['context'],task['count'])
            if task['solver']=='BDF':comparison[pk]=[(part['state'][:,:5*len(part['meta']['capacities'])].copy()) for part in phase_data]
            else:
                previous=comparison.pop(pk)
                for phase,(old,part) in enumerate(zip(previous,phase_data)):
                    n=len(part['meta']['capacities']);scales=np.r_[np.tile(B,n),np.full(n,cfg['common_signal'])]
                    err=float(abs((part['state'][:,:5*n]-old)/scales).max());check(label+f'path/{phase}',err,lim['solver_path']);maxima['solver_path']=max(maxima['solver_path'],err)
                paired=dict(task);paired['solver']='BDF';other=key.removesuffix('-Radau')+'-BDF'
                for wi,now in enumerate(readouts):
                    old=collected[other]['windows'][wi]['GN'];err=float(abs((now['GN']-old)/B[:2]).max())
                    check(label+f'window_pair/{wi}',err,lim['solver_window']);maxima['solver_window']=max(maxima['solver_window'],err)
            records.append(dict(key=key,sha256=sha(root/'cases'/(key+'.npz'))))
    return collected,maxima,records


def formation_observations(protocol,data):
    f=protocol['formation'];B=bounds(protocol['parameters']);W=np.asarray(data['window_GN'])
    code=bands(W,B);count=np.stack([(code==k).sum(-1) for k in range(4)],-1)
    opposite=(count[...,0]>=2)&(count[...,1]>=2);retained=np.logical_and.reduce(opposite,axis=1)
    nearly=opposite&((count[...,0]+count[...,1])>=12)
    stable=np.full((2,f['populations'],f['cells']),-1,int)
    for ci in range(2):
        for pi in range(f['populations']):
            for ai in range(f['cells']):
                values=code[ci,:,0,pi,ai]
                if values[0] in (0,1) and np.all(values==values[0]):stable[ci,pi,ai]=values[0]
    rows=[]
    for ci in range(2):
        for condition,name in enumerate(f['conditions']):
            ids=np.flatnonzero(retained[ci,condition])
            rows.append(dict(source_clock=ci,source_dt=float(data['dt'][ci]),condition=name,
                all_preparations=f['populations'],retained_opposing_count=len(ids),retained_ids=ids,
                opposing_counts=opposite[ci,:,condition].sum(-1),nearly_resolved_counts=nearly[ci,:,condition].sum(-1),
                pooled_band_fractions=count[ci,:,condition].mean(1)/f['cells'],
                mean_normalized_GN=(W[ci,:,condition]/B[:2]).mean((1,2)),evidence_floor_met=len(ids)>=6))
    disagreements=[]
    for wi,co,pi,ai in np.argwhere(code[0]!=code[1]):
        disagreements.append(dict(window=float(f['readout_times'][wi]),condition=f['conditions'][co],
            preparation=int(pi),ancestor=int(ai),fine_code=int(code[0,wi,co,pi,ai]),coarse_code=int(code[1,wi,co,pi,ai])))
    return dict(rows=rows,codes=code,counts=count,opposing=opposite,retained_opposing=retained,
        nearly_resolved=nearly,stable_codes=stable,individual_source_band_mismatches=disagreements,
        primary_noise_on_retained_both=retained[:,0].all(0),late_opposing_formation=(~opposite[:,0,0])&opposite[:,-1,0],
        interpretation='All24 new chemical preparations included; not zygote histories. Cell profiles and source-clock alternatives remain explicit; pooled readout qualification does not imply exact cell selection.')


def expected_initial(protocol,formation,observations):
    f=protocol['formation'];n=f['cells'];P=f['populations']
    return dict(x=np.asarray(formation['state'])[:,-1,0].copy(),F=np.asarray(formation['ligand'])[:,-1,0].copy(),
        capacities=np.ones(n),ids=np.arange(P),source_dt=np.asarray(formation['dt']).copy(),
        source_windows=np.asarray(formation['window_GN'])[:,:,0].copy(),source_codes=observations['codes'][:,:,0].copy(),
        stable_codes=observations['stable_codes'].copy(),formation_opposing=observations['retained_opposing'][:,0].copy(),
        production=np.asarray(formation['production'])[:,-1,0].copy(),degradation=np.asarray(formation['degradation'])[:,-1,0].copy(),
        initial_total=np.full(P,n*protocol['common_signal']))


FAMILY_FLAGS=['band_retention','regenerated_retention','inheritance','return_to_common','root_match','effective_displacement']


def observe_families(protocol,source_codes,case,undivided,common,precheck):
    """All descendants must pass. Source band membership never changes physics."""
    B=bounds(protocol['parameters']);limits=protocol['garden_limits'];m=protocol['formation']['cells']
    source_codes=np.asarray(source_codes);eligible=np.isin(source_codes,[0,1])
    flags={name:np.zeros(m,bool) for name in FAMILY_FLAGS}
    states=case['windows'];mothers=undivided['windows'];shams=common['windows']
    codes=[bands(w['GN'],B) for w in states]
    n=len(states[3]['capacities']);P=states[3]['state'][7*n:10*n].reshape(n,3)
    displacement=(states[1]['GN']-shams[1]['GN'])/B[:2]
    result=dict(eligible=eligible,source_codes=source_codes,**flags,
        min_marker_production_ratio=[None]*m,max_mother_GN_RMS=np.zeros(m),max_return_GNRE=np.zeros(m),
        max_root_distance=[None]*m,min_displacement=np.zeros(m),family_response=np.zeros((m,2)))
    for a in range(m):
        selection=[w['ancestor']==a for w in states]
        first=selection[1];last=selection[3];V=states[1]['capacities'][first]
        result['family_response'][a]=(displacement[first]*V[:,None]).sum(0)/V.sum()
        result['min_displacement'][a]=abs(displacement[first]).max(-1).min()
        mother_dist=[];common_dist=[]
        for wi in [2,3]:
            parent=mothers[wi]['GN'][mothers[wi]['ancestor']==a]
            if len(parent)!=1:raise ValueError('Every source ancestor must have one undivided reference')
            dx=(states[wi]['GN'][selection[wi]]-parent[0])/B[:2]
            mother_dist.extend(np.sqrt((dx*dx).mean(-1)))
            common_dist.extend(abs((states[wi]['GNRE'][selection[wi]]-shams[wi]['GNRE'][selection[wi]])/B).max(-1))
        result['max_mother_GN_RMS'][a]=max(mother_dist);result['max_return_GNRE'][a]=max(common_dist)
        if not eligible[a]:continue
        code=int(source_codes[a]);marker=1-code
        ratio=P[last,marker]/states[3]['GNR_origin'][last,marker]
        result['min_marker_production_ratio'][a]=float(ratio.min())
        retained=all((codes[wi][selection[wi]]==code).all() for wi in [1,2,3])
        regenerated=retained and ratio.min()>=limits['new_production_ratio']
        parent_stable=all((bands(mothers[wi]['GN'],B)[mothers[wi]['ancestor']==a]==code).all() for wi in [1,2,3])
        sham_stable=all((bands(shams[wi]['GN'],B)[shams[wi]['ancestor']==a]==code).all() for wi in [1,2,3])
        reference=np.asarray(precheck['root_certificates']['common/'+('N' if code==0 else 'G')]['state'])
        root_error=float(abs((states[3]['GNRE'][last]-reference)/B).max())
        result['max_root_distance'][a]=root_error
        flags['band_retention'][a]=retained;flags['regenerated_retention'][a]=regenerated
        flags['inheritance'][a]=regenerated and parent_stable and max(mother_dist)<=limits['division_GN_distance']
        flags['return_to_common'][a]=regenerated and sham_stable and max(common_dist)<=limits['return_distance']
        flags['root_match'][a]=root_error<=limits['root_match']
        flags['effective_displacement'][a]=result['min_displacement'][a]>=limits['response_floor']
    result['same_input_profile_response_contrast']=None
    if np.any(source_codes==0) and np.any(source_codes==1):
        response=result['family_response'];result['same_input_profile_response_contrast']=float(abs(response[source_codes==0].mean(0)-response[source_codes==1].mean(0)).max())
    result['bands_by_window']=codes
    result['all_cell_band_counts']=[[(row==k).sum() for k in range(4)] for row in codes]
    return result


def garden_observations(protocol,initial,collected,precheck):
    """Reconstruct the unconditional conjunction, including every failed origin."""
    g=protocol['garden'];P=g['populations'];records={};controls={};instruction={}
    for solver in g['solvers']:
        passed=[]
        for context in g['contexts']:
            for count in g['counts']:
                key=f'naive-{context}-{count}-{solver}';w=collected[key]['windows'];codes=[bands(x['GN'],bounds(protocol['parameters'])) for x in w]
                expected={'low':0,'high':1,'common':2}[context];actual=bool(np.all(codes[1]==expected))
                controls[key]=dict(solver=solver,context=context,count=count,exposure_end_codes=codes[1],
                    expected_code=expected,expected_profile_observed=actual,end_GN=w[3]['GN'],exposure_GN=w[1]['GN'],bands_by_window=codes)
                if count=='undivided' and context!='common':passed.append(actual)
        instruction[solver]=all(passed)
    strong=np.zeros((2,len(g['solvers']),P),bool);rows=[]
    for ci in range(2):
      for mi,solver in enumerate(g['solvers']):
        for pi in range(P):
            source=np.asarray(initial['stable_codes'][ci,pi]);eligible=np.isin(source,[0,1])
            ok=bool(initial['formation_opposing'][ci,pi] and (source==0).sum()>=2 and (source==1).sum()>=2 and instruction[solver])
            for context in g['contexts']:
              for count in g['counts']:
                key=f'c{ci}-{pi:02d}-{context}-{count}-{solver}'
                observation=observe_families(protocol,source,collected[key],collected[f'c{ci}-{pi:02d}-{context}-undivided-{solver}'],
                    collected[f'c{ci}-{pi:02d}-common-{count}-{solver}'],precheck)
                records[key]=dict(source_clock=ci,preparation=pi,solver=solver,context=context,count=count,**observation)
                for flag in ['regenerated_retention','inheritance','root_match']:ok=ok and bool(np.all(observation[flag][eligible]))
                if context!='common':
                    ok=ok and bool(np.all(observation['return_to_common'][eligible]))
                    adverse=source==(1 if context=='low' else 0)
                    ok=ok and bool(np.all(observation['effective_displacement'][adverse]))
            strong[ci,mi,pi]=ok
        for context in g['contexts']:
          for count in g['counts']:
            group=[records[f'c{ci}-{pi:02d}-{context}-{count}-{solver}'] for pi in range(P)]
            row=dict(source_clock=ci,source_dt=float(initial['source_dt'][ci]),solver=solver,context=context,count=count,
                all_preparations=P,all_source_ancestors=P*g['cells'])
            for code,profile in [(0,'N'),(1,'G')]:
                row[profile+'_stable_source_origins']=sum(np.count_nonzero(r['source_codes']==code) for r in group)
                for flag in FAMILY_FLAGS:row[profile+'_'+flag+'_count']=sum(np.count_nonzero(r[flag][r['source_codes']==code]) for r in group)
            row['same_input_profile_response_contrasts']=[r['same_input_profile_response_contrast'] for r in group];rows.append(row)
    robust=strong.all(0);robust_rows=[]
    for mi,solver in enumerate(g['solvers']):
        ids=np.flatnonzero(robust[mi]);robust_rows.append(dict(solver=solver,all_preparations=P,
            strongest_both_source_count=len(ids),strongest_both_source_ids=ids,evidence_floor_met=len(ids)>=6))
    solver_mismatches=[]
    for ci in range(2):
      for pi in range(P):
       for context in g['contexts']:
        for count in g['counts']:
         a=records[f'c{ci}-{pi:02d}-{context}-{count}-BDF'];b=records[f'c{ci}-{pi:02d}-{context}-{count}-Radau']
         for flag in FAMILY_FLAGS:
            bad=np.flatnonzero(a[flag]!=b[flag])
            if len(bad):solver_mismatches.append(dict(source_clock=ci,preparation=pi,context=context,count=count,flag=flag,ancestors=bad.tolist()))
         for wi in range(4):
            bad=np.flatnonzero(a['bands_by_window'][wi]!=b['bands_by_window'][wi])
            if len(bad):solver_mismatches.append(dict(source_clock=ci,preparation=pi,context=context,count=count,flag=f'bands_window{wi}',descendants=bad.tolist()))
    for context in g['contexts']:
      for count in g['counts']:
        a=controls[f'naive-{context}-{count}-BDF'];b=controls[f'naive-{context}-{count}-Radau']
        for wi in range(4):
            if not np.array_equal(a['bands_by_window'][wi],b['bands_by_window'][wi]):solver_mismatches.append(dict(naive=True,context=context,count=count,flag=f'bands_window{wi}'))
    if not np.array_equal(strong[:,0],strong[:,1]):solver_mismatches.append(dict(flag='strongest_criterion'))
    source_mismatches=[];source_family=[]
    for mi,solver in enumerate(g['solvers']):
        bad=np.flatnonzero(strong[0,mi]!=strong[1,mi])
        if len(bad):source_mismatches.append(dict(solver=solver,preparations=bad.tolist()))
        for pi in range(P):
          for context in g['contexts']:
            for count in g['counts']:
                a=records[f'c0-{pi:02d}-{context}-{count}-{solver}'];b=records[f'c1-{pi:02d}-{context}-{count}-{solver}']
                for flag in ['source_codes',*FAMILY_FLAGS]:
                    bad=np.flatnonzero(a[flag]!=b[flag])
                    if len(bad):source_family.append(dict(solver=solver,preparation=pi,context=context,count=count,flag=flag,ancestors=bad.tolist()))
    return dict(readouts=records,naive_controls=controls,naive_instruction=instruction,rows=rows,strong_flags=strong,robust_flags=robust,
        robust_rows=robust_rows,solver_decision_mismatches=solver_mismatches,solver_decision_disagreements=len(solver_mismatches),
        source_strong_mismatches=source_mismatches,source_family_mismatches=source_family,
        replication='24 new sixteen-progenitor chemical preparations. All cells followed; no preselected target. Inputs, source clocks, cells, descendants, arms and solvers are nested, not independent histories.',
        interpretation='A positive conjunction supports autonomy of regenerated regulatory state choice within the declared permissive receptor-input environments. It does not establish closed-cell self-sufficiency, biological lineage function, complete tissue resolution, physical movement or zygote development.')


def audit_references(protocol,precheck,check):
    """Hash qualified parents and independently certify saved roots; never solve."""
    checked={};saved={}
    for name,spec in protocol['references'].items():
        location=Path(spec['root']);count=0
        for relative,pin in spec['hashes'].items():check('reference/'+name+'/'+relative,sha(location/relative)!=pin);count+=1
        result=json.loads((location/'result.json').read_text());audit=json.loads((location/'independent_audit.json').read_text())
        check('reference/'+name+'/qualified',not(result['complete'] and result['numerical_pass'] and audit.get('qualified',audit.get('passed',False))))
        if 'manifest.json' in spec['hashes']:
            manifest=json.loads((location/'manifest.json').read_text())
            for relative,pin in manifest['files'].items():
                pin=pin['sha256'] if isinstance(pin,dict) else pin
                check('reference_manifest/'+name+'/'+relative,sha(location/relative)!=pin);count+=1
        saved[name]=(location,result);checked[name]=count
    old=json.loads((saved['progenitor'][0]/'registration.json').read_text())
    for name in ['parameters','ligand_parameters','initial_cell']:check('unchanged/'+name,protocol[name]!=old[name])
    check('unchanged/common_signal',protocol['common_signal']!=old['initial_ligand'])
    oldseeds={int(batch[key]) for batch in old['batches'] for key in batch if key.endswith('seed')}
    seeds=[int(batch[key]) for batch in protocol['formation']['batches'] for key in ['noise_seed','bridge_seed']]
    check('new_cohort/seeds',len(seeds)!=len(set(seeds)) or bool(set(seeds)&oldseeds))
    check('new_cohort/ids',sorted(i for b in protocol['formation']['batches'] for i in b['ids'])!=list(range(protocol['formation']['populations'])))
    roots={'common/C':np.asarray(protocol['initial_cell'])}
    for profile in ['G','N']:
        with np.load(saved['intrinsic_memory'][0]/f'cases/c0-00-{profile}-common-native-Radau.npz',allow_pickle=False) as data:
            check('root_source/common/'+profile,not bool(data['root_qualified']));roots['common/'+profile]=data['root_state'][:4].copy()
    catalog=json.loads((saved['state_map'][0]/'single_cell.json').read_text())
    for context in ['low','high']:
        matching=[r for r in catalog if abs(r['signal']-protocol['garden']['garden_signals'][context])<1e-12]
        check('root_source/'+context+'/signal',len(matching)!=1)
        if len(matching)!=1:continue
        for profile,code in [('G',1),('N',0)]:
            choices=[r for r in matching[0]['roots'] if r['band']==code and r['stability']=='stable']
            check('root_source/'+context+'/'+profile,len(choices)!=1)
            if len(choices)==1:roots[context+'/'+profile]=np.asarray(choices[0]['state'])
    certificates=precheck['root_certificates'];check('roots/coverage',set(certificates)!=set(roots) or len(roots)!=7)
    B=bounds(protocol['parameters']);cfg=garden_config(protocol);maxima=dict(rhs=0.,jacobian=0.,residual=0.,max_real=-np.inf)
    for name,x in roots.items():
        certificate=certificates[name];context,profile=name.split('/');S=protocol['garden']['garden_signals'][context]
        check('root/'+name+'/source',not np.array_equal(np.asarray(certificate['state']),x))
        f=lambda z:np.subtract(*regulator_fluxes(cfg,z,S))
        rhs=f(x);J=fd_jacobian(f,x,B);analytic=np.asarray(certificate['jacobian'])
        # A complex-step derivative supplies a second independent derivative;
        # finite differences directly challenge the saved producer Jacobian.
        Jc=np.column_stack([f(x.astype(complex)+1e-20j*np.eye(4)[i]).imag/1e-20 for i in range(4)])
        residual=float(abs(rhs/B).max());jacerr=float(abs((J-analytic)*B[None,:]/B[:,None]).max())
        check('root/'+name+'/rhs',float(abs(rhs-np.asarray(certificate['rhs'])).max()),protocol['garden_limits']['independent_rhs'])
        check('root/'+name+'/Jacobian',jacerr,protocol['garden_limits']['independent_jacobian'])
        check('root/'+name+'/complex_jacobian',float(abs((Jc-analytic)*B[None,:]/B[:,None]).max()),1e-10)
        eig=np.linalg.eigvals(Jc);saved_eig=np.asarray(certificate['eigenvalues']);saved_eig=saved_eig[:,0]+1j*saved_eig[:,1]
        check('root/'+name+'/eigenspectrum',eigen_error(eig,saved_eig),1e-9)
        maxreal=float(eig.real.max());check('root/'+name+'/stability',maxreal,protocol['garden_limits']['root_stability'])
        check('root/'+name+'/residual',residual,protocol['garden_limits']['root_residual'])
        check('root/'+name+'/physical',max(0.,float((-x/B).max()),float((x/B-1).max())),1e-12)
        check('root/'+name+'/band',int(bands(x[:2],B))!={'G':1,'N':0,'C':2}[profile])
        check('root/'+name+'/reported_maxreal',abs(certificate['max_real']-maxreal),1e-9)
        check('root/'+name+'/reported_residual',abs(certificate['residual']-residual),1e-12)
        check('root/'+name+'/reported_GN',float(abs(np.asarray(certificate['normalized_GN'])-x[:2]/B[:2]).max()),1e-12)
        maxima['rhs']=max(maxima['rhs'],float(abs(rhs-np.asarray(certificate['rhs'])).max()));maxima['jacobian']=max(maxima['jacobian'],jacerr)
        maxima['residual']=max(maxima['residual'],residual);maxima['max_real']=max(maxima['max_real'],maxreal)
    check('precheck/passed',not precheck['passed']);check('precheck/new_integrations',precheck['new_trajectory_integrations']!=0 or precheck['new_root_searches']!=0)
    check('precheck/source_hashes',precheck['source_hashes']!={name:spec['hashes'] for name,spec in protocol['references'].items()})
    for name,record in precheck['expected_adverse_root_displacements'].items():
        profile,context=name.split('/');delta=(roots[context+'/'+profile][:2]-roots['common/'+profile][:2])/B[:2]
        check('precheck/displacement/'+name,float(abs(delta-np.asarray(record['delta_GN'])).max()),1e-12)
        check('precheck/displacement_max/'+name,abs(float(abs(delta).max())-record['max_abs']),1e-12)
    return checked,maxima


def audit(root):
    started=time.perf_counter();root=Path(root);read=lambda name:json.loads((root/name).read_text())
    protocol=read('registration.json');result=read('result.json');precheck=read('precheck.json');checks=[]
    def check(name,value,limit=0.):
        value=float(value);limit=float(limit)
        checks.append(dict(name=name,value=value,limit=limit,passed=bool(np.isfinite(value) and value<=limit)))
    with np.load(root/'formation.npz',allow_pickle=False) as data:formation=dict(data)
    formation_start=len(checks);fphysics=audit_formation(protocol,formation,check);formation_checks=checks[formation_start:]
    stage_audit=read('formation-independent-audit.json')
    check('formation_audit/qualified',not stage_audit['qualified'] or not stage_audit['complete'])
    check('formation_audit/source',stage_audit['formation_sha256']!=sha(root/'formation.npz'))
    check('formation_audit/new_integrations',stage_audit['new_integrations']!=0)
    compare(check,'formation_audit/checks',stage_audit['checks'],formation_checks,1e-12)
    check('reported/formation_independent_count',result['formation_independent_check_count']!=len(formation_checks))
    fobs=formation_observations(protocol,formation)
    compare(check,'reported/formation/classification',result['formation']['classification'],clean(fobs),1e-12)
    check('reported/formation/complete',not result['formation']['complete'])
    check('reported/formation/numerical',not result['formation']['numerical_pass'])
    expected=expected_initial(protocol,formation,fobs)
    with np.load(root/'initial.npz',allow_pickle=False) as data:
        initial=dict(data);check('initial/fields',set(initial)!=set(expected))
        for name,value in expected.items():check('initial/'+name,not np.array_equal(initial[name],value))
    with np.load(root/'naive_initial.npz',allow_pickle=False) as data:
        n=protocol['garden']['cells'];naive=dict(x=np.broadcast_to(np.asarray(protocol['initial_cell']),(1,1,n,4)),F=np.full((1,1,n),protocol['common_signal']),capacities=np.ones(n))
        check('naive/fields',set(data.files)!=set(naive))
        for name,value in naive.items():check('naive/'+name,not np.array_equal(data[name],value))
    parent_counts,root_maxima=audit_references(protocol,precheck,check)
    check('precheck/protocol',precheck['protocol_sha256']!=sha(root/'registration.json'))
    sources=read('sources.json');repo=Path(__file__).resolve().parents[2]
    check('precheck/generator',precheck['generator_sha256']!=sha(repo/'benchmarks/stage_response/fresh_identity_precheck.py'))
    expected_sources={
        'embryo/fresh_identity_formation.py','embryo/identity_common_garden.py',
        'benchmarks/stage_response/fresh_identity.py','benchmarks/stage_response/fresh_identity_readouts.py',
        'benchmarks/stage_response/fresh_identity_audit.py','benchmarks/stage_response/fresh_identity_precheck.py',
        'benchmarks/stage_response/fresh_identity_plot.py','tests/test_fresh_identity_formation.py',
        'tests/test_identity_common_garden.py','tests/test_fresh_identity_audit.py',
        'tests/test_fresh_identity_readouts.py','tests/test_fresh_identity_runner.py',
        'docs/fresh_identity_protocol.json','docs/fresh_identity.md','docs/fresh_identity_precheck.json',
        'embryo/noise_formation.py','embryo/tristable.py','embryo/progenitor_formation.py',
        'embryo/formation_feedback_control.py','embryo/identity_state_map.py',
        'benchmarks/stage_response/source_snapshot.py'}
    check('sources/coverage',set(sources)!=expected_sources)
    for name,pin in sources.items():
        check('sources/current/'+name,sha(repo/name)!=pin);check('sources/saved/'+name,sha(root/'source'/name)!=pin)
    for name,pin in result['artifact_hashes'].items():check('artifact/'+name,sha(root/name)!=pin)
    planned=garden_tasks(protocol);expected_keys={task['key'] for task in planned}
    launch=read('launch.json')
    check('launch/protocol',launch['protocol_sha256']!=sha(root/'registration.json'))
    launch_tasks=[{**{k:v for k,v in task.items() if k!='kind'},'naive':task['kind']=='naive'} for task in planned]
    compare(check,'launch/tasks',launch['tasks'],launch_tasks)
    check('bounded/path_count',len(planned)!=protocol['maximum_case_paths'])
    check('bounded/segments',4*len(planned)!=protocol['maximum_garden_segments'])
    check('case_files/coverage',{p.stem for p in (root/'cases').glob('*.npz')}!=expected_keys)
    records={r['key']:r for r in result['cases']};check('case_records/coverage',set(records)!=expected_keys or len(records)!=len(result['cases']))
    for task in planned:
        record=records.get(task['key'])
        if record is None:continue
        for name,value in task.items():
            if name=='kind':name,value='naive',value=='naive'
            check('case_record/'+task['key']+'/'+name,record.get(name)!=value)
        check('case_record/'+task['key']+'/success',not record['success'])
        check('case_record/'+task['key']+'/hash',record['sha256']!=sha(root/'cases'/(task['key']+'.npz')))
        check('case_record/'+task['key']+'/segments',len(record['segments'])!=4 or any(not(v['success'] and v['reached_end']) for v in record['segments']))
    collected,maxima,case_records=collect_garden(protocol,initial,formation,root,check)
    observations=garden_observations(protocol,initial,collected,precheck)
    for name,value in observations.items():compare(check,'reported/'+name,result[name],clean(value),1e-10)
    check('reported/complete',not result['complete']);check('reported/version',result['version']!=protocol['version'])
    check('reported/protocol',result['protocol_sha256']!=sha(root/'registration.json'))
    for name,value in [('trajectory_count',len(planned)),('segments',4*len(planned)),('solver_segments',4*len(planned)),
            ('new_chemical_preparations',protocol['formation']['populations']),('new_developmental_histories',0)]:check('reported/'+name,result[name]!=value)
    numerical=[]
    def gate(name,value,limit):numerical.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(np.isfinite(value) and value<=limit)))
    gate('formation_failed_checks',sum(not c['passed'] for c in formation_checks),0.)
    lim=protocol['garden_limits']
    for name,limit in [('initial',0.),('rhs',lim['independent_rhs']),('window',lim['independent_window']),('event_map',0.),
        ('event_conservation',lim['event_conservation']),('physical_box',lim['physical_box']),('gene_budget',lim['relative_gene_budget']),
        ('ligand_budget',lim['relative_ligand_budget']),('full_history_ligand',lim['relative_ligand_budget']),('prefix',0.),
        ('solver_path',lim['solver_path']),('solver_window',lim['solver_window'])]:gate(name,maxima[name],limit)
    gate('root_rhs',root_maxima['rhs'],lim['independent_rhs']);gate('root_jacobian',root_maxima['jacobian'],lim['independent_jacobian'])
    gate('root_residual',root_maxima['residual'],lim['root_residual']);gate('root_stability',root_maxima['max_real'],lim['root_stability'])
    gate('solver_decision_disagreements',observations['solver_decision_disagreements'],lim['solver_decision_disagreements'])
    numerical_pass=all(c['passed'] for c in numerical)
    check('reported/numerical_pass',bool(result['numerical_pass'])!=numerical_pass)
    check('reported/checks',not all(c['passed'] for c in result['checks']))
    for name in ['checks','numerical_checks','formation_checks','garden_checks']:
        for ci,c in enumerate(result[name]):
            check('reported/check_truth/'+name+'/'+str(ci),bool(c['passed'])!=bool(np.isfinite(c['value']) and c['value']<=c['limit']))
    passed=all(c['passed'] for c in checks)
    return clean(dict(version='fresh-identity-independent-audit-v1',passed=passed,numerical_pass=numerical_pass,qualified=passed and numerical_pass,
        checks=checks,numerical_checks=numerical,maxima=maxima,root_maxima=root_maxima,rows=observations['rows'],robust_rows=observations['robust_rows'],
        formation_rows=fobs['rows'],source_sensitive=dict(strong=observations['source_strong_mismatches'],families=observations['source_family_mismatches']),
        solver_disagreements=observations['solver_decision_mismatches'],archive_files_checked=parent_counts,
        registration_sha256=sha(root/'registration.json'),result_sha256=sha(root/'result.json'),elapsed_seconds=time.perf_counter()-started,
        new_integrations=0,new_root_searches=0,
        limitations=protocol['scope']))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root');args=parser.parse_args()
    result=audit(args.root)
    (Path(args.root)/'independent_audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(qualified=result['qualified'],checks=len(result['checks']),numerical_checks=len(result['numerical_checks']),
        failures=[v for v in result['checks']+result['numerical_checks'] if not v['passed']])))
    raise SystemExit(0 if result['qualified'] else 1)
