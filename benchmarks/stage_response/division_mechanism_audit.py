"""Independent audit of the bounded noise-strength/transport control factorial.

Uses only frozen independent rational-equation/readout primitives, never the
new producer or model. No study integrations are performed by this reader.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import time

import numpy as np

from benchmarks.stage_response.growing_local_formation_audit import (
    band_codes,bounds,compare_structure,paired,ring_geometry,rotate_daughter_noise,
    source,terms,augmented_rates,uniform_spectrum,classification,
)

ARMS=['geo_capacity','geo_fixed','parent_capacity','parent_fixed']


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def transport_matrices(cells=16,fractions=(.45,.55),diffusivity=.0825):
    """Independent physical ring and conservative quotient-preserving control."""
    f=np.asarray(fractions,dtype=float);n=int(cells)
    if n<3 or f.shape!=(2,) or np.any(f<=0) or abs(f.sum()-1)>1e-15:
        raise ValueError('Positive conservative daughter fractions required')
    V=np.tile(f,n);physical=ring_geometry(V,diffusivity)
    mother=ring_geometry(np.ones(n),diffusivity)
    G=np.zeros((2*n,2*n))
    for i in range(n):
        j=(i+1)%n
        for a in range(2):
            for b in range(2):
                conductance=f[a]*f[b]*diffusivity
                G[2*i+a,2*j+b]+=conductance;G[2*j+b,2*i+a]+=conductance
    sister=diffusivity/(.5*f.sum())
    for i in range(n):G[2*i,2*i+1]+=sister;G[2*i+1,2*i]+=sister
    K=np.diag(G.sum(-1))-G;L=-K/V[:,None]
    P=np.repeat(np.eye(n),2,axis=0);R=P.T*V[None,:]
    return dict(volumes=V,geometric_conductance=physical['conductance'],
        geometric_K=physical['stiffness'],geometric_L=physical['delta'],
        parent_conductance=G,parent_K=K,parent_L=L,
        mother_K=mother['stiffness'],mother_L=mother['delta'],copy=P,average=R,sister_conductance=sister)


def concentration_step(cfg,x,F,V,L,dt,xi,noise_on,noise_law):
    """EM update with physical capacities fixed in both noise interventions."""
    if noise_law not in ['capacity','fixed','unit']:raise ValueError('Unknown noise law')
    production,loss,dE=terms(cfg['parameters'],x,F);new=np.empty_like(x)
    inverse=1/(cfg['omega']*V) if noise_law=='capacity' else np.full(len(V),1/cfg['omega'])
    for j in range(3):
        new[...,j]=x[...,j]+dt*(production[j]-loss[j])
        if noise_on:new[...,j]+=np.sqrt(dt*(production[j]+loss[j])*inverse)*xi[...,j]
    new[...,3]=x[...,3]+dt*dE
    raw=new.copy();new=np.maximum(new,0.);new[...,3]=np.minimum(new[...,3],1.)
    q=source(cfg['ligand_parameters'],x[...,1]);flow=np.asarray(F)@np.asarray(L).T
    ligand=F+dt*(q-cfg['ligand_parameters']['kdf']*F+flow)
    return new,ligand,abs(new-raw)


def factorial_contrasts(retained):
    """All24 preparations remain paired; no cell/family pseudo-replication."""
    r={arm:np.asarray(retained[arm],dtype=float) for arm in ARMS}
    differences={
        'geo_capacity_minus_fixed':r['geo_capacity']-r['geo_fixed'],
        'parent_capacity_minus_fixed':r['parent_capacity']-r['parent_fixed'],
        'capacity_geo_minus_parent':r['geo_capacity']-r['parent_capacity'],
        'fixed_geo_minus_parent':r['geo_fixed']-r['parent_fixed'],
        'noise_by_transport_interaction':(r['geo_capacity']-r['geo_fixed'])-(r['parent_capacity']-r['parent_fixed'])}
    return {name:[paired(v[ri]) for ri in range(2)] for name,v in differences.items()}


def reconstruct_science(cfg,initial,data,baseline):
    """Read the reused fourth condition and new three without changing units."""
    package=dict(pre_window_GN=initial['pre_window_GN'],event_before_state=initial['x'],ids=data['ids'])
    for arm in cfg['arms']:
        package[arm+'_window_GN']=baseline['divided_window_GN'] if arm=='geo_capacity' else data['window_GN'][:,:,cfg['new_arms'].index(arm)]
    core={arm:classification(cfg,package,arm) for arm in cfg['arms']}
    rows=[];mismatches=dict(cell_bands=[],retained_preparations=[],capacity_opposing=[],prewindow_bands=[])
    B=bounds(cfg['parameters']);pre=band_codes(initial['pre_window_GN'],B)
    instant=band_codes(initial['x'][...,:2],B)
    for arm,c in core.items():
        steps=[]
        for ri in range(2):
            steps.append(dict(retained_count=int(c['retained_capacity'][ri].sum()),retained_fraction=float(c['retained_capacity'][ri].mean()),
                capacity_opposing_counts=c['capacity_opposing'][ri].sum(-1).tolist(),raw_opposing_counts=c['raw_opposing'][ri].sum(-1).tolist(),family_opposing_counts=c['family_opposing'][ri].sum(-1).tolist(),
                capacity_band_fractions=c['capacity_fractions'][ri].mean(-2).tolist(),cell_band_fractions=c['unweighted_fractions'][ri].mean(-2).tolist(),
                weighted_mean_GN=c['weighted_mean_GN'][ri].mean(-2).tolist(),unweighted_mean_GN=c['unweighted_mean_GN'][ri].mean(-2).tolist(),
                preexisting_count=int(c['preexisting'][ri].sum()),instant_preexisting_count=int(c['instant_preexisting'][ri].sum()),
                maintenance_count=int(c['maintenance'][ri].sum()),maintenance_eligible=int(c['preexisting'][ri].sum()),
                new_formation_count=int(c['new_formation'][ri].sum()),new_formation_eligible=int((~c['preexisting'][ri]).sum()),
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
    return dict(readouts={arm:{key:value.tolist() for key,value in c.items()} for arm,c in core.items()},rows=rows,
        contrasts=factorial_contrasts({arm:c['retained_capacity'] for arm,c in core.items()}),mismatches=mismatches,
        prewindow_codes=pre.tolist(),instant_event_codes=instant.tolist())

ARRAY_STATS=['hits','correction','upper_hits','weighted_hits','weighted_correction','noise_hits','noise_correction','noise_weighted_hits','noise_weighted_correction']
SCALAR_STATS=['steps','cell_steps','cell_time','capacity_steps','noise_cell_steps','noise_cell_time','noise_capacity_steps','max_budget','max_shared','max_transport','all_physical']
CLASS_STATS=['class_hits','class_correction','class_noise_hits','class_noise_correction']
CLASS_META=['class_capacities','class_counts','class_cell_steps','class_cell_time','class_noise_cell_steps','class_noise_cell_time']


def restore_reconstruction(baseline,origin):
    result=dict(x=baseline['event_before_state'],F=baseline['event_before_F'],integral_GN=baseline['event_before_integral_GN'],
        production=baseline['event_before_P'],degradation=baseline['event_before_D'],initial_total=origin['initial_total'],
        pre_window_GN=baseline['pre_window_GN'],ids=baseline['ids'],dt=baseline['dt'])
    result.update({field:baseline['prefix_'+field] for field in ARRAY_STATS+SCALAR_STATS+CLASS_STATS+CLASS_META})
    return result


def validate_saved_arrays(cfg,initial,data,baseline,check):
    N=cfg['cells'];P=cfg['populations'];A=len(cfg['new_arms']);B=bounds(cfg['parameters']);lim=cfg['limits']
    event,end,stop,sample=cfg['division_time'],cfg['duration'],cfg['noise_stop'],cfg['sample_interval']
    dt=np.array([cfg['fine_step'],cfg['fine_step']*cfg['coarse_factor']]);T=len(cfg['readout_times']);S=round((end-event)/sample)
    operators=transport_matrices(N,cfg['daughter_fractions'],cfg['diffusivity']);V=operators['volumes']
    check('arrays/times',not np.array_equal(data['times'],event+np.arange(1,S+1)*sample))
    check('arrays/timesteps',not np.array_equal(data['dt'],dt))
    check('arrays/capacities',not np.array_equal(data['capacities'],V))
    check('arrays/families',not np.array_equal(data['family'],np.repeat(np.arange(N),2)))
    for field,expected in [('state',np.repeat(initial['x'],2,axis=2)),('F',np.repeat(initial['F'],2,axis=2)),('integral_GN',np.repeat(initial['integral_GN'],2,axis=2)),('P',initial['production']),('D',initial['degradation'])]:
        shape=(2,A)+expected.shape[1:];expected=np.broadcast_to(expected[:,None],shape)
        check('restore/event_after_'+field,not np.array_equal(data['event_after_'+field],expected))
    for raw,initial_field in [('state','x'),('F','F'),('integral_GN','integral_GN')]:
        after=data['event_after_'+raw]
        for mother in range(N):
            children=after[:,:,:,2*mother:2*mother+2]
            weights=np.asarray(cfg['daughter_fractions'])
            if raw!='F':weights=weights[:,None]
            amount=(children*weights).sum(3)
            check('restore/amount/'+raw+'/'+str(mother),abs(amount-initial[initial_field][:,None,:,mother]).max(),lim['event_conservation'])
    for field,tail in [('state',(2*N,4)),('ligand',(2*N,)),('block_GN',(2*N,2)),('integral_GN',(2*N,2)),('production',()),('degradation',())]:
        check('arrays/'+field+'/shape',data[field].shape!=(2,S,A,P)+tail)
    x,F=data['state'],data['ligand']
    check('arrays/sampled_physical',not(np.isfinite(x).all() and np.isfinite(F).all() and(x>=0).all() and(F>=0).all() and(x[...,3]<=1).all()))
    Q=np.sum(F*V,axis=-1);production,degradation=data['production'],data['degradation']
    scale=np.maximum.reduce([np.broadcast_to(initial['initial_total'],Q.shape),abs(production),abs(degradation)])
    check('arrays/ligand_budget',(abs(Q-initial['initial_total']-production+degradation)/scale).max(),lim['relative_ligand_budget'])
    start=np.repeat(initial['integral_GN'],2,axis=2)[:,None,None]
    integral=data['integral_GN'];from_integral=np.diff(np.concatenate([np.broadcast_to(start,(2,1,A,P,2*N,2)),integral],axis=1),axis=1)/sample
    check('arrays/block_from_integral',abs((from_integral-data['block_GN'])/B[:2]).max(),lim['integral_window_reconstruction'])
    for ai,arm in enumerate(cfg['new_arms']):
        setting=cfg['arm_settings'][arm];L=operators['geometric_L'] if setting['transport']=='geometric' else operators['parent_L']
        flow=F[:,:,ai]@L.T
        check('transport/sampled_conservation/'+arm,abs(np.sum(flow*V,axis=-1)).max(),lim['transport_sum'])
        for ri,h in enumerate(dt):
            for ti,t in enumerate(cfg['readout_times']):
                index=round((t-event)/sample)-1
                actual,ligand,_=concentration_step(cfg,data['old_state'][ri,ti,ai],data['old_ligand'][ri,ti,ai],V,L,h,data['last_xi'][ri,ti],t<=stop,setting['noise'])
                check(f'update/{arm}/{ri}/{ti}/state',abs(actual-x[ri,index,ai]).max(),lim['independent_sample_update'])
                check(f'update/{arm}/{ri}/{ti}/ligand',abs(ligand-F[ri,index,ai]).max(),lim['independent_sample_update'])
        for ti,t in enumerate(cfg['readout_times']):
            left=round((t-cfg['readout_window']-event)/sample);right=round((t-event)/sample)
            window=data['block_GN'][:,left:right,ai].mean(1)
            check(f'window/{arm}/{ti}',abs((window-data['window_GN'][:,ti,ai])/B[:2]).max(),lim['window_reconstruction'])
            integrated=(integral[:,right-1,ai]-integral[:,left-1,ai])/cfg['readout_window']
            check(f'integral_window/{arm}/{ti}',abs((integrated-data['window_GN'][:,ti,ai])/B[:2]).max(),lim['integral_window_reconstruction'])
    # The advanced maternal streams and unadvanced branch streams must match
    # the complete qualified baseline, independent of the new chemical paths.
    for name in ['coarse_xi','temporal_bridge','branch_xi','branch_temporal_bridge','last_noise_on']:
        check('paired_rng/'+name,not np.array_equal(data[name],baseline[name]))
    check('paired_rng/last_xi',not np.array_equal(data['last_xi'],baseline['divided_last_xi']))
    check('paired_rng/resume_coarse',not np.array_equal(data['resume_coarse_xi'],baseline['event_coarse_xi']))
    check('paired_rng/resume_temporal',not np.array_equal(data['resume_temporal_bridge'],baseline['event_temporal_bridge']))
    for batch in cfg['batches']:
        ids=batch['ids'];shape=(len(ids),N,3)
        streams=[np.random.Generator(np.random.PCG64(batch[key])) for key in ['noise_seed','bridge_seed','branch_seed','branch_bridge_seed']]
        cursor=0;saved={};first_raw=None
        for t in [event,stop]:
            goal=round(t/dt[1]);last=[]
            while cursor<goal:
                count=min(1024,goal-cursor);draws=[r.standard_normal((count,)+shape) for r in streams[:2]]
                if t>event:draws.extend(r.standard_normal((count,)+shape) for r in streams[2:])
                if t>event and first_raw is None:first_raw=[v[0] for v in draws]
                cursor+=count;last=[v[-1] for v in draws]
            saved[t]=last
        xi,zeta,eta,bridge=first_raw
        first_expected=np.stack([rotate_daughter_noise((xi+zeta)/np.sqrt(2),(eta+bridge)/np.sqrt(2)),rotate_daughter_noise(xi,eta)])
        check('rng/first_used/'+str(ids[0]),not np.array_equal(np.take(data['first_xi'],ids,axis=1),first_expected))
        check('rng/resume/'+str(ids[0])+'/coarse',not np.array_equal(data['resume_coarse_xi'][ids],saved[event][0]))
        check('rng/resume/'+str(ids[0])+'/temporal',not np.array_equal(data['resume_temporal_bridge'][ids],saved[event][1]))
        for ti,t in enumerate(cfg['readout_times']):
            raw=saved[stop] if t<=stop else [np.zeros(shape) for _ in range(4)]
            for name,value in zip(['coarse_xi','temporal_bridge','branch_xi','branch_temporal_bridge'],raw):check(f'rng/{ids[0]}/{ti}/{name}',not np.array_equal(data[name][ti,ids],value))
            xi,zeta,eta,bridge=raw;expected=rotate_daughter_noise(np.stack([(xi-zeta)/np.sqrt(2),xi]),np.stack([(eta-bridge)/np.sqrt(2),eta]))
            check(f'rng/{ids[0]}/{ti}/used',not np.array_equal(np.take(data['last_xi'][:,ti],ids,axis=1),expected))
    for ri,h in enumerate(dt):
        for ai,arm in enumerate(cfg['new_arms']):
            setting=cfg['arm_settings'][arm];L=operators['geometric_L'] if setting['transport']=='geometric' else operators['parent_L']
            start_x=data['event_after_state'][ri,ai];start_F=data['event_after_F'][ri,ai]
            next_x,next_F,_=concentration_step(cfg,start_x,start_F,V,L,h,data['first_xi'][ri],True,setting['noise'])
            check(f'first_update/{arm}/{ri}/state',abs(next_x-data['first_state'][ri,ai]).max(),lim['independent_sample_update'])
            check(f'first_update/{arm}/{ri}/ligand',abs(next_F-data['first_ligand'][ri,ai]).max(),lim['independent_sample_update'])
            expectedP=data['event_after_P'][ri,ai]+h*np.sum(source(cfg['ligand_parameters'],start_x[...,1])*V,axis=-1)
            expectedD=data['event_after_D'][ri,ai]+h*cfg['ligand_parameters']['kdf']*np.sum(start_F*V,axis=-1)
            check(f'first_update/{arm}/{ri}/production',abs(expectedP-data['first_production'][ri,ai]).max(),lim['independent_sample_update'])
            check(f'first_update/{arm}/{ri}/degradation',abs(expectedD-data['first_degradation'][ri,ai]).max(),lim['independent_sample_update'])
    full_celltime=N*event+2*N*(end-event);noise_celltime=N*event+2*N*(stop-event)
    for name,value in dict(steps=end/dt,cell_steps=full_celltime/dt,cell_time=np.full(2,full_celltime),capacity_steps=N*end/dt,
            noise_cell_steps=noise_celltime/dt,noise_cell_time=np.full(2,noise_celltime),noise_capacity_steps=N*stop/dt).items():
        check('opportunities/'+name,abs(data[name]-np.broadcast_to(value[:,None],(2,A))).max(),1e-8)
    classes=np.asarray(cfg['daughter_fractions']);count=np.full(2,N)
    for name,value in dict(class_capacities=np.broadcast_to(classes,(2,2)),class_counts=np.broadcast_to(count,(2,2)),
            class_cell_steps=(end-event)*count/dt[:,None],class_cell_time=np.broadcast_to((end-event)*count,(2,2)),
            class_noise_cell_steps=(stop-event)*count/dt[:,None],class_noise_cell_time=np.broadcast_to((stop-event)*count,(2,2))).items():
        check('classes/'+name,abs(data[name]-value).max(),1e-8)
    for ai,arm in enumerate(cfg['new_arms']):
        for raw,cl in [('hits','class_hits'),('correction','class_correction'),('noise_hits','class_noise_hits'),('noise_correction','class_noise_correction')]:
            post=data[raw][:,ai]-initial[raw];reconstructed=data[cl][:,ai].sum(-2)
            err=abs(reconstructed-post)/np.maximum(1.,abs(post))
            check('classes/'+arm+'/'+raw,err.max(),0. if 'hits' in raw else lim['projection_accounting_relative'])
        for raw,cl in [('weighted_hits','class_hits'),('weighted_correction','class_correction'),('noise_weighted_hits','class_noise_hits'),('noise_weighted_correction','class_noise_correction')]:
            post=data[raw][:,ai]-initial[raw];reconstructed=np.sum(data[cl][:,ai]*classes[None,None,:,None],axis=-2)
            check('classes/'+arm+'/'+raw,(abs(post-reconstructed)/np.maximum(1.,abs(post))).max(),lim['projection_accounting_relative'])


def geometry_reconstruction(cfg):
    o=transport_matrices(cfg['cells'],cfg['daughter_fractions'],cfg['diffusivity']);V=o['volumes'];n=len(V)
    g=ring_geometry(V,cfg['diffusivity']);dt=[cfg['fine_step'],cfg['fine_step']*cfg['coarse_factor']]
    eigen=lambda K:-np.linalg.eigvalsh(K/np.sqrt(V[:,None]*V[None,:]))[::-1]
    geometric=dict(widths=V.tolist(),centers=g['centers'].tolist(),face_distances=g['distances'].tolist(),
        edge_conductances=g['conductance'][np.arange(n),(np.arange(n)+1)%n].tolist(),
        K=o['geometric_K'].tolist(),laplacian=o['geometric_L'].tolist(),length=float(V.sum()),area=1.,
        transport_eigenvalues=eigen(o['geometric_K']).tolist(),
        cfl=[float(np.max(h*(cfg['ligand_parameters']['kdf']+np.diag(o['geometric_K'])/V))) for h in dt])
    K=o['parent_K'];loss=np.diag(K)/V
    parent=dict(widths=V.tolist(),conductance=o['parent_conductance'].tolist(),K=K.tolist(),laplacian=o['parent_L'].tolist(),
        copy_lift=o['copy'].tolist(),family_average=o['average'].tolist(),parent_laplacian=o['mother_L'].tolist(),
        intramother_conductance=o['sister_conductance'],parent_face_conductance=cfg['diffusivity'],
        sibling_decay_rate=2*cfg['diffusivity']+o['sister_conductance']/np.prod(cfg['daughter_fractions']),
        loss_rate=loss.tolist(),transport_eigenvalues=eigen(K).tolist(),
        scope='Algebraic mother-rate control; no inferred contact geometry.',
        cfl=[float(np.max(h*(cfg['ligand_parameters']['kdf']+loss))) for h in dt])
    return dict(geometric=geometric,parent_rate=parent)


def lift_reference(y,cells):
    """Independent augmented copy including quadratures and inherited budgets."""
    y=np.asarray(y);N=cells
    return np.concatenate([np.repeat(y[...,:4*N].reshape(y.shape[:-1]+(N,4)),2,axis=-2).reshape(y.shape[:-1]+(8*N,)),
        np.repeat(y[...,4*N:5*N],2,axis=-1),
        np.repeat(y[...,5*N:7*N].reshape(y.shape[:-1]+(N,2)),2,axis=-2).reshape(y.shape[:-1]+(4*N,)),y[...,-2:]],axis=-1)


def reference_reconstruction(cfg,raw):
    rows=[];index=[]
    for row in raw:
        if row['population_id'] not in cfg['references']['population_ids'] or row['method'] not in cfg['references']['methods']:continue
        transport='geometric' if row['arm']=='divided' else 'parent_rate';lift=transport=='parent_rate';value=dict(row,transport=transport)
        if lift:
            for key in ['post_state','post_internal_state','event_after']:value[key]=lift_reference(row[key],cfg['cells']).tolist()
        rows.append(value)
        index.append(dict(transport=transport,population_id=row['population_id'],method=row['method'],source_arm=row['arm'],lifted=lift,
            source_sha256=cfg['source']['hashes']['references.json'],row_sha256=hashlib.sha256(json.dumps(row,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()))
    return rows,index


def reference_errors(cfg,data,det_source,det,old_det,refs,gate):
    N=cfg['cells'];B=bounds(cfg['parameters']);V=np.tile(cfg['daughter_fractions'],N);lim=cfg['limits']
    duration,event=cfg['duration'],cfg['division_time'];lookup={};path=np.zeros(2);windows=np.zeros(2);solver=0.;count=0
    for row in refs:
        key=(row['population_id'],row['transport'],row['method']);gate('reference_success/'+str(key),not row['success'])
        y=np.asarray(row['post_state']);pi=row['population_id'];valid=y.shape==(len(data['times'])+1,14*N+2) and np.isfinite(y).all() and np.array_equal(row['post_times'],np.r_[event,data['times']])
        gate('reference_content/'+str(key),not valid)
        if not row['success'] or not valid:continue
        gate('reference_duplicate/'+str(key),key in lookup);lookup[key]=y
        gate('reference_start/'+str(key),abs(y[0]-np.asarray(row['event_after'])).max(),lim['reference_remap'])
        for stage in ['prefix','post']:
            internal=np.asarray(row[stage+'_internal_state']);n=(internal.shape[-1]-2)//7;volumes=np.ones(N) if stage=='prefix' else V
            origin=det_source['initial_total'][pi];production,degradation=internal[:,-2],internal[:,-1]
            scale=np.maximum.reduce([np.full(len(internal),origin),abs(production),abs(degradation)])
            residual=abs((internal[:,4*n:5*n]*volumes).sum(-1)-origin-production+degradation)/scale
            gate('reference_budget/'+str(key)+'/'+stage,residual.max(),lim['relative_ligand_budget'])
        for ai,arm in enumerate(cfg['new_arms']):
            if cfg['arm_settings'][arm]['transport']!=row['transport']:continue
            count+=1
            for ri in range(2):
                actual=np.concatenate([det['state'][ri,:,ai,pi].reshape(len(data['times']),8*N),det['ligand'][ri,:,ai,pi]],axis=-1)
                path[ri]=max(path[ri],float(abs((actual-y[1:,:10*N])/np.r_[np.tile(B,2*N),np.full(2*N,cfg['initial_ligand'])]).max()))
            for ti,t in enumerate(cfg['readout_times']):
                left=round((t-cfg['readout_window']-event)/cfg['sample_interval']);right=round((t-event)/cfg['sample_interval'])
                window=((y[right,10*N:14*N]-y[left,10*N:14*N])/cfg['readout_window']).reshape(2*N,2)
                for ri in range(2):windows[ri]=max(windows[ri],float(abs((det['window_GN'][ri,ti,ai,pi]-window)/B[:2]).max()))
    expected={(pi,tr,method) for pi in cfg['references']['population_ids'] for tr in ['geometric','parent_rate'] for method in cfg['references']['methods']}
    gate('reference_coverage',set(lookup)!=expected);gate('reference_comparison_count',count!=12)
    for pi in cfg['references']['population_ids']:
        for tr in ['geometric','parent_rate']:
            a,b=lookup.get((pi,tr,'BDF')),lookup.get((pi,tr,'Radau'))
            if a is not None and b is not None:solver=max(solver,float(abs((a[:,:14*N]-b[:,:14*N])/np.r_[np.tile(B,2*N),np.full(2*N,cfg['initial_ligand']),np.tile(B[:2],2*N)*duration]).max()))
    lift=np.zeros((2,len(cfg['new_arms'])))
    for ai,arm in enumerate(cfg['new_arms']):
        for ri in range(2):
            for field,norm in [('state',B),('ligand',cfg['initial_ligand']),('integral_GN',B[:2]*duration)]:
                expected=old_det['divided_'+field][ri] if cfg['arm_settings'][arm]['transport']=='geometric' else np.repeat(old_det['undivided_'+field][ri],2,axis=2)
                lift[ri,ai]=max(lift[ri,ai],float(abs((det[field][ri,:,ai]-expected)/norm).max()))
            gate('deterministic_lift/'+arm+'/'+str(ri),lift[ri,ai],lim['exact_lift'])
        gate('deterministic_physical/'+arm,not det['all_physical'][:,ai].all())
        gate('deterministic_projection/'+arm,abs(det['correction'][:,ai]).max())
        gate('deterministic_budget/'+arm,det['max_budget'][:,ai].max(),lim['relative_ligand_budget'])
    gate('reference_paths',path.max(),lim['reference_endpoint']);gate('reference_windows',windows.max(),lim['reference_endpoint'])
    gate('reference_solver_difference',solver,lim['reference_solver_difference'])
    return dict(reference_unique_source_count=len(refs),reference_comparison_count=count,reference_path_error_by_step=path.tolist(),reference_window_error_by_step=windows.tolist(),reference_solver_difference=solver,deterministic_lift_error=lift.tolist())


def numerical_reconstruction(cfg,source,data,det_source,det,baseline,old_det,refs,geometry):
    checks=[];lim=cfg['limits'];B=bounds(cfg['parameters']);N=cfg['cells'];event=cfg['division_time'];duration=cfg['duration'];V=np.tile(cfg['daughter_fractions'],N)
    def gate(name,value,limit=0.):checks.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(np.isfinite(value) and value<=limit)))
    for field,key in [('state','x'),('F','F'),('integral_GN','integral_GN')]:
        expected=np.repeat(source[key],2,axis=2)
        gate('restore/'+field,not np.array_equal(data['event_after_'+field],np.broadcast_to(expected[:,None],data['event_after_'+field].shape)),lim['restore'])
    for field,key in [('P','production'),('D','degradation')]:
        gate('restore/'+field,not np.array_equal(data['event_after_'+field],np.broadcast_to(source[key][:,None],data['event_after_'+field].shape)),lim['restore'])
    parent=geometry['parent_rate'];L=np.asarray(parent['laplacian']);P=np.asarray(parent['copy_lift']);R=np.asarray(parent['family_average']);Lp=np.asarray(parent['parent_laplacian'])
    gate('operator/RP',abs(R@P-np.eye(N)).max(),lim['operator_identity'])
    gate('operator/LP',abs(L@P-P@Lp).max(),lim['operator_identity'])
    gate('operator/RL',abs(R@L-Lp@R).max(),lim['operator_identity'])
    for name,g in geometry.items():
        K=np.asarray(g['K']);L=np.asarray(g['laplacian'])
        gate('operator/'+name+'/symmetric',abs(K-K.T).max(),lim['geometry_symmetry'])
        gate('operator/'+name+'/constant',abs(L.sum(-1)).max(),lim['geometry_nullspace'])
        gate('operator/'+name+'/conservative',abs(V@L).max(),lim['geometry_nullspace'])
        gate('operator/'+name+'/positive_K',max(0.,-float(np.linalg.eigvalsh(K).min())),lim['geometry_negative_eigenvalue'])
        gate('operator/'+name+'/cfl',max(g['cfl']),lim['local_cfl'])
    result=reconstruct_science(cfg,source,data,baseline);projection={}
    for ai,arm in enumerate(cfg['new_arms']):
        c=result['readouts'][arm];gate(arm+'/physical',not data['all_physical'][:,ai].all())
        for field,key in [('max_budget','relative_ligand_budget'),('max_transport','transport_sum')]:gate(arm+'/'+field,data[field][:,ai].max(),lim[key])
        cell_time=N*event+2*N*(duration-event);noise_time=N*event+2*N*(cfg['noise_stop']-event)
        for field,expected in [('cell_time',np.full(2,cell_time)),('cell_steps',cell_time/data['dt']),('noise_cell_time',np.full(2,noise_time)),('noise_cell_steps',noise_time/data['dt']),('capacity_steps',N*duration/data['dt']),('noise_capacity_steps',N*cfg['noise_stop']/data['dt'])]:
            gate(arm+'/opportunities/'+field,abs(data[field][:,ai]-expected).max(),lim['event_conservation'])
        hit=data['hits'][:,ai]/data['cell_steps'][:,ai,None,None];rate=data['correction'][:,ai]/data['cell_time'][:,ai,None,None]/B
        gate(arm+'/projection_hit_fraction',hit.max(),lim['projection_hit_fraction']);gate(arm+'/normalized_projection_rate',rate.max(),lim['normalized_projection_rate'])
        projection[arm]=dict(max_hit_fraction=float(hit.max()),max_normalized_rate=float(rate.max()))
        for field in ['capacity_fractions','unweighted_fractions','weighted_mean_GN','unweighted_mean_GN']:
            a=np.asarray(c[field]).mean(2);gate(arm+'/timestep/'+field,abs(a[0]-a[1]).max(),lim['fine_coarse_mean_GN'] if 'mean_GN' in field else lim['fine_coarse_band_fraction'])
        retained=np.asarray(c['retained_capacity']);gate(arm+'/timestep/retained',abs(retained[0].mean()-retained[1].mean()),lim['retained_fraction_step_difference'])
        for field in ['hits','correction','noise_hits','noise_correction']:
            post=data[field][:,ai]-source[field];class_total=data['class_'+field][:,ai].sum(-2)
            gate(arm+'/class_accounting/'+field,(abs(post-class_total)/np.maximum(1.,abs(post))).max(),0. if 'hits' in field else lim['projection_accounting_relative'])
        origin=source['initial_total'];Q=(data['ligand'][:,:,ai]*V).sum(-1);production,degradation=data['production'][:,:,ai],data['degradation'][:,:,ai]
        scale=np.maximum.reduce([np.broadcast_to(origin,Q.shape),abs(production),abs(degradation)])
        gate(arm+'/sampled_budget',(abs(Q-origin-production+degradation)/scale).max(),lim['relative_ligand_budget'])
        integral=data['integral_GN'][:,:,ai];start=np.repeat(source['integral_GN'],2,axis=2)[:,None]
        block=np.diff(np.concatenate([start,integral],axis=1),axis=1)/cfg['sample_interval']
        gate(arm+'/integral_blocks',abs((block-data['block_GN'][:,:,ai])/B[:2]).max(),lim['integral_window_reconstruction'])
        for ti,t in enumerate(cfg['readout_times']):
            left=round((t-cfg['readout_window']-event)/cfg['sample_interval']);right=round((t-event)/cfg['sample_interval'])
            window=data['block_GN'][:,left:right,ai].mean(1)
            gate(arm+'/window/'+str(t),abs((window-data['window_GN'][:,ti,ai])/B[:2]).max(),lim['window_reconstruction'])
            fromI=(integral[:,right-1]-integral[:,left-1])/cfg['readout_window']
            gate(arm+'/integral_window/'+str(t),abs((fromI-data['window_GN'][:,ti,ai])/B[:2]).max(),lim['integral_window_reconstruction'])
    for name,c in result['contrasts'].items():gate('decision/'+name,c[0]['resolved']!=c[1]['resolved'],lim['paired_decision_disagreements'])
    meta=reference_errors(cfg,data,det_source,det,old_det,refs,gate);meta['projection']=projection
    return checks,meta


def validate_operator_preflight(cfg,receipt,check):
    o=transport_matrices(cfg['cells'],cfg['daughter_fractions'],cfg['diffusivity']);N=cfg['cells'];P,R=o['copy'],o['average'];L=o['parent_L'];Lp=o['mother_L'];V=o['volumes']
    eta=2*cfg['diffusivity']+o['sister_conductance']/np.prod(cfg['daughter_fractions'])
    checks=dict(average_after_copy=abs(R@P-np.eye(N)).max(),copied_parent_flow=abs(L@P-P@Lp).max(),
        family_average_flow=abs(R@L-Lp@R).max(),modal_decomposition=abs(L-(P@Lp@R-eta*(np.eye(2*N)-P@R))).max(),
        conservative_mass=abs(V@L).max(),stiffness_symmetry=abs(o['parent_K']-o['parent_K'].T).max(),constant_nullspace=abs(L.sum(-1)).max())
    mother_decay=np.linalg.eigvalsh(o['mother_K']);child_decay=np.linalg.eigvalsh(o['parent_K']/np.sqrt(V[:,None]*V[None,:]))
    checks['transport_spectrum']=abs(child_decay-np.sort(np.r_[mother_decay,np.full(N,eta)])).max()
    compare_structure(check,'operator_preflight/identities',receipt['identities'],{key:float(value) for key,value in checks.items()},1e-12)
    check('operator_preflight/passed',not receipt['passed'])
    check('operator_preflight/eta',abs(receipt['parent_rate_sibling_decay']-eta),1e-12)
    compare_structure(check,'operator_preflight/noise_variance',receipt['family_noise_variance_at_copied_reaction_rates'],
        dict(capacity_scaled=1.,unit_capacity=float(np.sum(np.asarray(cfg['daughter_fractions'])**2))))
    for name,K,delta in [('geometric',o['geometric_K'],o['geometric_L']),('parent_rate',o['parent_K'],o['parent_L'])]:
        record=receipt['spectra'][name];spectrum=uniform_spectrum(cfg,dict(volumes=V,delta=delta));decay=np.linalg.eigvalsh(K/np.sqrt(V[:,None]*V[None,:]))
        check('operator_preflight/'+name+'/physical_modes',record['physical_modes']!=10*N)
        check('operator_preflight/'+name+'/growth',abs(record['maximum_real_growth']-spectrum['spectral_max']),1e-10)
        check('operator_preflight/'+name+'/growing_modes',record['unstable_modes']!=np.count_nonzero(spectrum['eigenvalues'].real>0))
        check('operator_preflight/'+name+'/decay',abs(np.asarray(record['transport_decay_eigenvalues'])-decay).max(),1e-12)
        J=spectrum['jacobian'];n=2*N;modal=[]
        for value in decay[::-1]:
            block=np.zeros((5,5));block[:4,:4]=J[:4,:4];block[:4,4]=J[:4,4*n];block[4,:4]=J[4*n,:4];block[4,4]=-cfg['ligand_parameters']['kdf']-value
            modal.append(float(np.linalg.eigvals(block).real.max()))
        check('operator_preflight/'+name+'/modal_growth',abs(np.asarray(record['modal_growth_rates'])-modal).max(),1e-10)
        cfl=2*cfg['fine_step']*np.max(cfg['ligand_parameters']['kdf']+np.diag(K)/V)
        check('operator_preflight/'+name+'/cfl',abs(receipt['coarse_cfl'][name]-cfl),1e-12)


def audit(root):
    started=time.perf_counter();root=Path(root);read=lambda name:json.loads((root/name).read_text())
    cfg,result=read('registration.json'),read('result.json');checks=[]
    def check(name,value,limit=0.):checks.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(np.isfinite(value) and value<=limit)))
    check('registration_hash',sha(root/'registration.json')!=result['protocol_sha256'])
    oldroot=Path(cfg['source']['root'])
    for name,pin in cfg['source']['hashes'].items():check('source/'+name,sha(oldroot/name)!=pin)
    for name,pin in result['artifact_hashes'].items():check('artifact/'+name,sha(root/name)!=pin)
    repo=Path(__file__).resolve().parents[2];sources=read('sources.json')
    for name in ['benchmarks/stage_response/division_mechanism_audit.py','benchmarks/stage_response/growing_local_formation_audit.py','embryo/division_mechanism.py','embryo/division_transport_control.py','docs/division_mechanism_protocol.json','docs/division_mechanism_operator_preflight.json']:
        check('snapshot/required/'+name,name not in sources)
    for name,pin in sources.items():
        relative=Path(name)
        if relative.is_absolute():relative=relative.relative_to(repo)
        check('snapshot/'+str(relative),sha(root/'source'/relative)!=pin);check('live/'+str(relative),sha(repo/relative)!=pin)
    oldcfg=json.loads((oldroot/'registration.json').read_text());oldresult=json.loads((oldroot/'result.json').read_text())
    qualified=bool(oldresult['numerical_pass'] and json.loads((oldroot/'independent_audit.json').read_text())['qualified'])
    check('qualified_source',not qualified);check('verified_source',not json.loads((oldroot/'verification.json').read_text())['passed'])
    for key in ['parameters','ligand_parameters','cells','populations','initial_cell','initial_ligand','omega','fine_step','coarse_factor','readout_times','duration','noise_stop','sample_interval','readout_window','division_time','daughter_fractions','batches','diffusivity']:
        check('unchanged/'+key,cfg[key]!=oldcfg[key])
    check('bounded_arms',cfg['arms']!=ARMS or cfg['new_arms']!=ARMS[1:] or cfg['populations']!=24 or cfg['cells']!=16)
    expected_settings=dict(geo_capacity=dict(transport='geometric',noise='capacity'),geo_fixed=dict(transport='geometric',noise='unit'),parent_capacity=dict(transport='parent_rate',noise='capacity'),parent_fixed=dict(transport='parent_rate',noise='unit'))
    check('bounded_settings',cfg['arm_settings']!=expected_settings)
    initial=dict(np.load(root/'initial.npz',allow_pickle=False));data=dict(np.load(root/'arrays.npz',allow_pickle=False))
    baseline=dict(np.load(oldroot/'arrays.npz',allow_pickle=False));origin=dict(np.load(oldroot/'initial.npz',allow_pickle=False))
    expected_initial=restore_reconstruction(baseline,origin)
    check('initial/keyset',set(initial)!=set(expected_initial))
    for key,value in expected_initial.items():check('initial/'+key,not np.array_equal(initial[key],value))
    check('population_ids',not np.array_equal(data['ids'],np.arange(24)))
    geometry=geometry_reconstruction(cfg);compare_structure(check,'geometry',read('geometry.json'),geometry)
    check('operator_preflight/source_copy',sha(root/'operator_preflight.json')!=sources['docs/division_mechanism_operator_preflight.json'])
    receipt=read('operator_preflight.json')
    for path,pin in receipt['input_hashes'].items():
        sourcepath=Path(path) if Path(path).is_absolute() else repo/path
        check('operator_preflight/input/'+path,sha(sourcepath)!=pin)
    validate_operator_preflight(cfg,receipt,check)
    validate_saved_arrays(cfg,initial,data,baseline,check)
    science=reconstruct_science(cfg,initial,data,baseline)
    for key,value in science.items():compare_structure(check,'reported/'+key,result[key],value)
    raw=json.loads((oldroot/'references.json').read_text());refs,index=reference_reconstruction(cfg,raw)
    check('reference/source_hash',sha(oldroot/'references.json')!=cfg['references']['source_sha256'])
    check('reference/registered_coverage',cfg['references']['count']!=8 or cfg['references']['population_ids']!=[0,1] or cfg['references']['methods']!=['BDF','Radau'])
    compare_structure(check,'reference/index',read('reference_index.json'),index)
    # The full reused/lifted source records remain independently reproducible.
    # Their immutable source hash plus exact derived records avoids new solves.
    actual_refs=read('references.json')
    check('reference/unique_source_count',len(actual_refs)!=8)
    for i,(actual,expected) in enumerate(zip(actual_refs,refs)):
        check('reference/derived_record/'+str(i),actual!=expected)
    detsource=dict(np.load(root/'deterministic_initial.npz',allow_pickle=False));det=dict(np.load(root/'deterministic.npz',allow_pickle=False))
    olddet=dict(np.load(oldroot/'deterministic.npz',allow_pickle=False));oldorigin=dict(np.load(oldroot/'deterministic_initial.npz',allow_pickle=False))
    expected_det=restore_reconstruction(olddet,oldorigin)
    check('deterministic/initial_keyset',set(detsource)!=set(expected_det))
    for key,value in expected_det.items():check('deterministic/initial/'+key,not np.array_equal(detsource[key],value))
    for field in ['last_xi','first_xi','last_noise_on','coarse_xi','temporal_bridge','branch_xi','branch_temporal_bridge','resume_coarse_xi','resume_temporal_bridge']:
        check('deterministic/no_randomness/'+field,np.count_nonzero(det[field]))
    # Test the full nonlinear augmented lift, not merely ligand graph modes.
    operators=transport_matrices(cfg['cells'],cfg['daughter_fractions'],cfg['diffusivity']);N=cfg['cells']
    for row in raw:
        if row['arm']!='undivided':continue
        states=np.asarray(row['post_state'])[[0,len(row['post_state'])//2,-1]]
        for k,y in enumerate(states):
            parent_rhs=augmented_rates(cfg,y,np.ones(N),operators['mother_L'])
            child_rhs=augmented_rates(cfg,lift_reference(y,N),operators['volumes'],operators['parent_L'])
            check(f'reference/augmented_lift/{row["population_id"]}/{row["method"]}/{k}',abs(child_rhs-lift_reference(parent_rhs,N)).max(),cfg['limits']['operator_identity'])
    numerical,metadata=numerical_reconstruction(cfg,initial,data,detsource,det,baseline,olddet,refs,geometry)
    numerical.append(dict(name='qualified_source',value=float(not qualified),limit=0.,passed=qualified))
    named={row['name']:row for row in result['checks']};independent={row['name']:row for row in numerical}
    check('reported/unique_numerical_names',len(named)!=len(result['checks']))
    check('reported/numerical_names',set(named)!=set(independent))
    for name,value in independent.items():
        if name in named:compare_structure(check,'reported/gate/'+name,named[name],value)
    for key,value in metadata.items():compare_structure(check,'reported/'+key,result[key],value)
    check('reported/complete',not result['complete']);check('reported/version',result['version']!=cfg['version'])
    check('reported/numerical_pass',result['numerical_pass']!=all(row['passed'] for row in numerical))
    check('producer_qualified',not result['numerical_pass'])
    check('reported/populations',result['population_ids']!=list(range(24)));check('reported/no_new_histories',result['new_developmental_histories']!=0)
    passed=all(row['passed'] for row in checks);numeric=all(row['passed'] for row in numerical)
    return dict(version='division-mechanism-independent-audit-v1',passed=passed,numerical_pass=numeric,qualified=passed and numeric,
        checks=checks,numerical_checks=numerical,result_sha256=sha(root/'result.json'),elapsed_seconds=time.perf_counter()-started,
        limitations='No producer imports or new integrations; the frozen independent rational equations/readout primitives are reused. Same24 chemical preparations and fixed bounded factorial. Unsaved all-step maxima remain producer records; aggregate qualification does not establish exact stochastic cell selection.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root');args=parser.parse_args();outcome=audit(args.root)
    (Path(args.root)/'independent_audit.json').write_text(json.dumps(outcome,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(passed=outcome['passed'],numerical_pass=outcome['numerical_pass'],qualified=outcome['qualified'],checks=len(outcome['checks']),numerical_checks=len(outcome['numerical_checks']),failed=[row for row in outcome['checks']+outcome['numerical_checks'] if not row['passed']])))
    raise SystemExit(0 if outcome['qualified'] else 1)
