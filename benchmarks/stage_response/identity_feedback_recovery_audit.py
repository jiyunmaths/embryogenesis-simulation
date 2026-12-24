"""Independent saved-data audit of input-history and neighbor recovery tests.

Only mathematical primitives from the previous frozen independent audit are
reused. No new producer, model implementation, classifier or observation code
is imported. This audit performs no trajectory integration or root search.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import time

import numpy as np

from benchmarks.stage_response.communication_identity_audit import (
    CheckBook,sha,clean,compare,bounds,bands,regulator_fluxes,ligand_source,
    load_npz,compartment_geometry,balances,physical_upper,formation_readouts,
    gaussian_receipts,check_shared_anchor,check_reported_gates,reference_qualified,
    audit_homogeneous)


def cluster_effect(a,b,pair_ids):
    """All receiver outcomes, with uncertainty units at disjoint pair level."""
    a,b = np.asarray(a,bool),np.asarray(b,bool); ids = np.asarray(pair_ids)
    if a.ndim != 1 or a.shape != b.shape or ids.shape != a.shape or len(a) < 4:
        raise ValueError('Matched receivers and at least two independent pairs required')
    if not np.array_equal(ids,np.arange(len(a))//2):
        raise ValueError('Original disjoint pair clusters required')
    delta = a.astype(float)-b
    pairs = np.array([delta[ids == p].mean() for p in np.unique(ids)])
    mean = float(delta.mean()); se = float(pairs.std(ddof=1)/np.sqrt(len(pairs)))
    resolved = bool(abs(mean) >= .25 and abs(mean) > 2*se)
    return dict(receiver_differences=delta,pair_mean_differences=pairs,
                paired_mean=mean,pair_cluster_SE=se,resolved=resolved,
                direction=int(np.sign(mean)),decision=int(np.sign(mean)) if resolved else 0,
                receivers=len(a),pair_clusters=len(pairs))


def replay_step(cfg,x,F,S,dt,xi,noise_on):
    """Independent EM law; perceived S and physical shared F are separate."""
    x,F,S = np.asarray(x),np.asarray(F),np.asarray(S)
    prod,loss = regulator_fluxes(cfg,x,S)
    new = x+dt*(prod-loss)
    if noise_on:
        new[...,:3] += np.sqrt(dt*(prod[...,:3]+loss[...,:3])/cfg['omega'])*xi
    new = np.maximum(new,0.);new[...,3] = np.minimum(new[...,3],1.)
    q = ligand_source(cfg,x[...,1])
    next_F = F+dt*(q.mean(-1,keepdims=True)-cfg['ligand_parameters']['kdf']*F)
    return new,next_F


def reordered_geometry(cfg,meta,maintained):
    V = np.asarray(meta['capacities']); n = len(V)
    order = (np.concatenate([np.flatnonzero(meta['ancestor'] == a) for a in cfg['permutation']])
             if maintained else np.arange(n))
    if not np.array_equal(np.sort(order),np.arange(n)):
        raise ValueError('The permutation must retain every actual descendant')
    geometry = compartment_geometry(V[order],cfg['diffusivity'])
    K,L = np.zeros((n,n)),np.zeros((n,n))
    K[np.ix_(order,order)] = geometry['K'];L[np.ix_(order,order)] = geometry['laplacian']
    geometry.update(order=order,K=K,laplacian=L,kind='ring')
    return geometry


def recovery_rates(cfg,y,V,K):
    y,V = np.asarray(y),np.asarray(V); n = len(V); shape = y.shape[:-1]
    x = y[...,:4*n].reshape(shape+(n,4)); F = y[...,4*n:5*n]
    prod,loss = regulator_fluxes(cfg,x,F)
    q = ligand_source(cfg,x[...,1]); decay = cfg['ligand_parameters']['kdf']*F
    exchange = -F@np.asarray(K).T
    return np.concatenate([(prod-loss).reshape(shape+(4*n,)),q-decay+exchange/V,
        x[...,:2].reshape(shape+(2*n,)),(prod[...,:3]*V[:,None]).reshape(shape+(3*n,)),
        (loss[...,:3]*V[:,None]).reshape(shape+(3*n,)),q*V,decay*V,exchange],axis=-1)


META = ['capacities','ancestor','path','parent_index','generation','GNR_origin','F_origin']
EXTRA = ['recovery_parent_index','recovery_GNR_origin','recovery_P_origin']


def checkpoint(source):
    y = source['phase2_state'][-1].copy()
    meta = {name:source['phase2_'+name].copy() for name in META}
    n = len(meta['capacities'])
    meta.update(recovery_parent_index=np.arange(n),
                recovery_GNR_origin=meta['capacities'][:,None]*y[:4*n].reshape(n,4)[:,:3],
                recovery_P_origin=y[7*n:10*n].reshape(n,3).copy())
    return y,meta


def birth_map(cfg,y,meta):
    """Independent conservative 32-to64 mapping of every physical/counter field."""
    n = len(meta['capacities']); f = np.asarray(cfg['division_fractions']); a = np.asarray(cfg['amount_fractions'])
    x = np.repeat(y[:4*n].reshape(n,4),2,axis=0);x[:,:3] *= np.tile(a/f,n)[:,None]
    chunks = [x.ravel(),np.repeat(y[4*n:5*n],2),
              np.repeat(y[5*n:7*n].reshape(n,2),2,axis=0).ravel()]
    for lo,hi in [(7,10),(10,13)]:
        chunks.append((np.repeat(y[lo*n:hi*n].reshape(n,3),2,axis=0)*np.tile(a,n)[:,None]).ravel())
    for lo,hi in [(13,14),(14,15),(15,16)]:
        chunks.append(np.repeat(y[lo*n:hi*n],2)*np.tile(f,n))
    child = dict(capacities=np.repeat(meta['capacities'],2)*np.tile(f,n),
                 ancestor=np.repeat(meta['ancestor'],2),parent_index=np.repeat(np.arange(n),2),
                 generation=np.repeat(meta['generation'],2)+1,
                 path=np.array([str(old)+str(j) for old in meta['path'] for j in range(2)],dtype='U2'),
                 GNR_origin=np.repeat(meta['GNR_origin'],2,axis=0)*np.tile(a,n)[:,None],
                 F_origin=np.repeat(meta['F_origin'],2)*np.tile(f,n),
                 recovery_parent_index=np.repeat(meta['recovery_parent_index'],2),
                 recovery_GNR_origin=np.repeat(meta['recovery_GNR_origin'],2,axis=0)*np.tile(a,n)[:,None],
                 recovery_P_origin=np.repeat(meta['recovery_P_origin'],2,axis=0)*np.tile(a,n)[:,None])
    return np.concatenate(chunks),child


def audit_history_role(cfg,data,donor,role,check,lim):
    label = 'history_replay/'+role; n,P = cfg['cells'],cfg['populations']
    t = np.arange(round(cfg['duration']/cfg['sample_interval'])+1)*cfg['sample_interval']
    dt = np.array([cfg['fine_step'],2*cfg['fine_step']]); B = bounds(cfg['parameters'])
    x,F = data['state'],data['ligand']; x0 = np.asarray(cfg['initial_cell']); F0 = cfg['initial_ligand']
    for field,expected in [('times',t),('dt',dt),('ids',np.arange(P)),('capacities',np.ones(n)),
                           ('conditions',np.asarray(cfg['conditions'])),('pair_ids',np.arange(P)//2),
                           ('permutation',np.arange(P)^1),
                           ('donor_ids',np.arange(P)^1 if role == 'cross_replay' else np.arange(P))]:
        check(label+'/'+field,not np.array_equal(data[field],expected))
    check(label+'/role',str(data['role']) != role or str(data['context']) != role)
    check(label+'/shape',x.shape != (2,len(t),2,P,n,4) or F.shape != x.shape[:-1])
    check(label+'/initial/x',not np.array_equal(x[:,0],np.broadcast_to(x0,x[:,0].shape)))
    check(label+'/initial/F',not np.array_equal(F[:,0],np.full_like(F[:,0],F0)))
    for field,value in data.items():
        if np.issubdtype(np.asarray(value).dtype,np.number): check(label+'/finite/'+field,not np.isfinite(value).all())
    check(label+'/physical',max(0.,float(-x.min()),float((x[...,3]-1).max()),float(-F.min())))
    check(label+'/reported_physical',not data['all_physical'].all())
    counters = ['gene_production','gene_degradation','gene_noise','gene_projection',
                'cell_ligand_production','cell_ligand_degradation','cell_transport','integral_GN','block_GN']
    for field in counters: check(label+'/initial/'+field,float(abs(data[field][:,0]).max()))
    Pg,Dg,N,C = [data[field] for field in ['gene_production','gene_degradation','gene_noise','gene_projection']]
    scale = np.maximum.reduce([np.broadcast_to(x0[:3],Pg.shape),abs(Pg),abs(Dg)])
    check(label+'/gene_budget',float(abs((x[...,:3]-x0[:3]-Pg+Dg-N-C[...,:3])/scale).max()),lim['relative_gene_budget'])
    PF,DF,T = [data[field] for field in ['cell_ligand_production','cell_ligand_degradation','cell_transport']]
    scale = np.maximum.reduce([np.full(PF.shape,F0),abs(PF),abs(DF)])
    check(label+'/cell_ligand_budget',float(abs((F-F0-PF+DF-T)/scale).max()),lim['relative_cell_ligand_budget'])
    check(label+'/signed_exchange_sum',float(abs(T.sum(-1)).max()),lim['transport_sum'])
    for field,value in [('production',PF.sum(-1)),('degradation',DF.sum(-1))]:
        check(label+'/'+field+'/sum',float(abs(data[field]-value).max()))
    totalP,totalD = PF.sum(-1),DF.sum(-1)
    scale = np.maximum.reduce([np.full(totalP.shape,n*F0),abs(totalP),abs(totalD)])
    check(label+'/global_ligand_budget',float(abs((F.sum(-1)-n*F0-totalP+totalD)/scale).max()),lim['relative_ligand_budget'])
    for field in ['gene_production','gene_degradation','cell_ligand_production','cell_ligand_degradation']:
        check(label+'/positive/'+field,max(0.,float(-data[field].min())))
        check(label+'/monotone/'+field,max(0.,float(-np.diff(data[field],axis=1).min())))
    for field,limit in [('max_gene_budget',lim['relative_gene_budget']),('max_cell_ligand_budget',lim['relative_cell_ligand_budget']),
                        ('max_transport_sum',lim['transport_sum']),('max_noiseoff_root_motion',lim['noiseoff_root_motion'])]:
        check(label+'/all_steps/'+field,float(np.asarray(data[field]).max()),limit)
    check(label+'/shared_physical_F',float(np.ptp(F,axis=-1).max()),lim['shared_spread'])
    check(label+'/noiseoff_root',float(abs((x[:,:,1]-x0)/B).max()),lim['noiseoff_root_motion'])
    check(label+'/noiseoff_noise',float(abs(N[:,:,1]).max()))
    check(label+'/noiseoff_projection',float(abs(C[:,:,1]).max()))
    check(label+'/noiseoff_cellspread',float(np.ptp(x[:,:,1],axis=-2).max()),lim['shared_spread'])
    check(label+'/noiseoff_prepspread',float(np.ptp(x[:,:,1],axis=2).max()),lim['shared_spread'])
    source_ids = np.arange(P)^1 if role == 'cross_replay' else np.arange(P)
    expected_signal = np.take(donor['sample_old_ligand'],source_ids,axis=3)
    check(label+'/donor_signal',float(abs(data['sample_old_signal']-expected_signal).max()),lim['donor_signal_mapping'])
    for j,timepoint in enumerate(t[1:],1):
        on = timepoint <= cfg['noise_stop']
        check(label+f'/noise_clock/{j}',not np.array_equal(data['sample_noise_on'][:,j],np.full(2,on)))
        for ri in range(2):
          for ci in range(2):
            expected_x,expected_F = replay_step(cfg,data['sample_old_state'][ri,j,ci],
                data['sample_old_ligand'][ri,j,ci],data['sample_old_signal'][ri,j,ci],
                dt[ri],data['sample_last_xi'][ri,j],on and ci == 0)
            check(label+f'/step/{j}/{ri}/{ci}/x',float(abs(expected_x-x[ri,j,ci]).max()),lim['independent_sample_update'])
            check(label+f'/step/{j}/{ri}/{ci}/F',float(abs(expected_F-F[ri,j,ci]).max()),lim['independent_sample_update'])
    gaussian_receipts(cfg,data,check,label)
    for wi,timepoint in enumerate(cfg['readout_times']):
        hi = round(timepoint/cfg['sample_interval']); lo = round((timepoint-cfg['readout_window'])/cfg['sample_interval'])
        W = data['block_GN'][:,lo+1:hi+1].mean(1)
        Q = (data['integral_GN'][:,hi]-data['integral_GN'][:,lo])/cfg['readout_window']
        check(label+f'/window/{wi}/block',float(abs(W-data['window_GN'][:,wi]).max()),lim['window_reconstruction'])
        check(label+f'/window/{wi}/quadrature',float(abs(Q-data['window_GN'][:,wi]).max()),lim['window_reconstruction'])
        for field,original in [('old_state','sample_old_state'),('old_ligand','sample_old_ligand'),('old_signal','sample_old_signal'),
                               ('last_xi','sample_last_xi'),('last_noise_on','sample_noise_on')]:
            check(label+f'/alias/{wi}/'+field,not np.array_equal(data[field][:,wi],data[original][:,hi]))
        check(label+f'/alias/{wi}/bridge',not np.array_equal(data['last_bridge'][wi],data['sample_last_bridge'][hi]))
    steps = np.rint(cfg['duration']/dt).astype(int)
    check(label+'/steps',not np.array_equal(data['steps'],steps))
    check(label+'/cellsteps',not np.array_equal(data['cell_steps'],steps*n))
    check(label+'/celltime',not np.array_equal(data['cell_time'],np.full(2,n*cfg['duration'])))
    for field,original in [('final_state','state'),('final_ligand','ligand'),('final_production','production'),('final_degradation','degradation')]:
        check(label+'/'+field,not np.array_equal(data[field],data[original][:,-1]))
    for ri in range(2):
        check(label+f'/projection_hits/{ri}',float((data['hits'][ri]/(steps[ri]*n)).max()),lim['projection_hit_fraction'])
        check(label+f'/projection_rate/{ri}',float((data['correction'][ri]/(n*cfg['duration']*B)).max()),lim['normalized_projection_rate'])
    obs = formation_readouts(cfg,data); count = obs['counts']; W = data['window_GN']
    check(label+'/paired_fraction',float(abs(count[0].mean(2)-count[1].mean(2)).max()/n),lim['fine_coarse_band_fraction'])
    check(label+'/paired_meanGN',float(abs((W[0]/B[:2]).mean((-3,-2))-(W[1]/B[:2]).mean((-3,-2))).max()),lim['fine_coarse_mean_GN'])
    retained = obs['retained']
    check(label+'/paired_retention',float(abs(retained[0].mean(-1)-retained[1].mean(-1)).max()),lim['retained_fraction_step_difference'])
    check(label+'/paired_condition_decision',int(np.count_nonzero((retained[0].sum(-1)>=6) != (retained[1].sum(-1)>=6))),lim['condition_decision_disagreements'])
    return obs


def history_observations(cfg,data):
    observations = {role:formation_readouts(cfg,value) for role,value in data.items()}
    effects,robust = [],[]; disagreements = 0
    for first,second in [('cross_replay','donor_closed_shared'),('cross_replay','common')]:
        clocks,decisions = [],[]
        for ci in range(2):
            a,b = observations[first]['retained'][ci,0],observations[second]['retained'][ci,0]
            effect = cluster_effect(a,b,cfg['pair_ids']); decision = effect['decision'];decisions.append(decision)
            clocks.append(dict(source_clock=ci,receivers=len(a),independent_pair_clusters=len(a)//2,
                first_success_ids=np.flatnonzero(a).tolist(),second_success_ids=np.flatnonzero(b).tolist(),
                receiver_differences=effect['receiver_differences'],pair_mean_differences=effect['pair_mean_differences'],
                paired_mean=effect['paired_mean'],pair_cluster_standard_error=effect['pair_cluster_SE'],
                resolved=effect['resolved'],direction=decision,
                only_first=int((a & ~b).sum()),only_second=int((~a & b).sum()),both=int((a & b).sum()),neither=int((~a & ~b).sum())))
        disagreements += int(decisions[0] != decisions[1])
        effects.append(dict(first=first,second=second,first_condition='noise_on',second_condition='noise_on',
                            clocks=clocks,resolved_both_clocks=bool(decisions[0] != 0 and decisions[0] == decisions[1]),
                            direction=decisions[0] if decisions[0] == decisions[1] else None))
    for role,obs in observations.items():
      for ci,condition in enumerate(cfg['conditions']):
        flag = obs['retained_both_clocks'][ci]
        robust.append(dict(role=role,condition=condition,receivers=cfg['populations'],independent_pair_clusters=cfg['populations']//2,
            retained_both_clocks_count=int(flag.sum()),retained_both_clocks_ids=np.flatnonzero(flag).tolist()))
    return dict(observations=observations,robust_rows=robust,effects=effects,
        paired_effect_decision_disagreements=disagreements,pair_effect_decision_disagreements=disagreements,
        interpretation='All24 receivers remain in descriptive counts, but paired effect SE uses12 independent donor-recipient pairs. Source clocks and two directions within a pair are nested alternatives. Self replay is validation, not replication; replay receptors are externally driven by a different closed preparation, not closed recipient populations. Unresolved contrasts are not equivalence.')


def prefix_observations(cfg,stable,challenged,native):
    V = native['phase1_capacities']; n = len(V)
    start,end = cfg['prechallenge_window']; t = native['phase1_times']
    hi,lo = int(np.flatnonzero(t == end)[0]),int(np.flatnonzero(t == start)[0])
    W75 = ((native['phase1_state'][hi,5*n:7*n]-native['phase1_state'][lo,5*n:7*n])/(end-start)).reshape(n,2)
    B = bounds(cfg['parameters']); c75 = bands(W75,B)
    cn = bands(native['w1_GN'],B); cc = bands(challenged['w1_GN'],B)
    displacement = np.sqrt(np.mean(((challenged['w1_GN']-native['w1_GN'])/B[:2])**2,axis=-1))
    result = dict(source_codes=np.asarray(stable),native65_75_codes=c75,
                  native100_codes=cn,challenged100_codes=cc)
    m = len(stable); a = native['w1_ancestor']; stable_mask = np.isin(stable,[0,1])
    before,sham,eff,anyloss,allloss = [np.zeros(m,bool) for _ in range(5)]
    mind = np.zeros(m)
    for i in range(m):
        idx = a == i
        before[i] = bool((c75[idx] == stable[i]).all()) if stable_mask[i] else False
        sham[i] = bool((cn[idx] == stable[i]).all()) if stable_mask[i] else False
        eff[i] = bool((displacement[idx] >= cfg['limits']['response_floor']).all()) if stable_mask[i] else False
        anyloss[i] = bool((cc[idx] != stable[i]).any()) if stable_mask[i] else False
        allloss[i] = bool((cc[idx] != stable[i]).all()) if stable_mask[i] else False
        mind[i] = displacement[idx].min()
    result.update(stable_origin=stable_mask,prechallenge_native_original=before,native100_original=sham,
                  effective_challenge=eff,loss_any=anyloss,loss_all=allloss,
                  minimum_GN_RMS_displacement=mind,eligible=stable_mask & before & sham & eff & anyloss,
                  eligible_all_loss=stable_mask & before & sham & eff & allloss)
    return result


def recovery_tasks(cfg):
    return [dict(source_clock=ci,pi=pi,context=context,solver=solver,
                 key=f'c{ci}-{pi:02d}-{context}-{solver}')
            for ci in range(2) for pi in range(cfg['populations'])
            for context in cfg['contexts'] for solver in cfg['solvers']]


def audit_recovery_case(cfg,initial,source,native,task,data,check,lim,parent_suffix=None):
    label = 'recovery/'+task['key']; context = task['context']; ci,pi = task['source_clock'],task['pi']
    y,meta = checkpoint(source); oldn = len(meta['capacities']); expected_context = 'local' if context.startswith('native_') else 'rewired'
    before_maintained = expected_context == 'rewired'; maintained = context.startswith('maintain_')
    do_birth = context in ['restore_birth','maintain_birth','native_birth']; B = bounds(cfg['parameters'])
    for field,value in [('checkpoint_state',y),('checkpoint_accepted_state',source['phase2_internal_state'][-1]),
                        ('checkpoint_GN100',source['w1_GN']),('source_GNRE',source['source_GNRE']),
                        ('source_F',source['source_F']),('source_capacities',source['source_capacities']),
                        ('readout_times',np.asarray(cfg['readout_times']))]:
        check(label+'/source/'+field,not np.array_equal(data[field],value))
    check(label+'/source_context',str(data['checkpoint_source_context']) != expected_context)
    check(label+'/context',str(data['context']) != context)
    check(label+'/parent_checkpoint_accepted',not np.array_equal(y,source['phase2_internal_state'][-1]) or not np.array_equal(y,source['w1_state']))
    for field,value in meta.items(): check(label+'/checkpoint/'+field,not np.array_equal(data['checkpoint_'+field],value))
    stable = initial['stable_codes'][ci,pi]
    prefix = prefix_observations(cfg,stable,source if expected_context == 'rewired' else native,native)
    nt = native['phase1_times']; nn = len(native['phase1_capacities']); aa,bb = cfg['prechallenge_window']
    pp = native['phase1_state']; W75 = ((pp[np.flatnonzero(nt == bb)[0],5*nn:7*nn]-pp[np.flatnonzero(nt == aa)[0],5*nn:7*nn])/(bb-aa)).reshape(nn,2)
    check(label+'/prechallenge_GN75',float(abs(data['prechallenge_GN75']-W75).max()),lim['independent_window'])
    w0 = dict(GN=source['w1_GN'],GNRE=source['w1_GNRE'],F=source['w1_F'],state=y.copy(),
              signal=source['w1_signal'],**{k:v.copy() for k,v in meta.items()})
    for field,value in [('time',100.),('phase_index',2),*w0.items()]:
        check(label+'/w0_'+field,not np.array_equal(data['w0_'+field],value))
    parts = []; jacobian_probes = []
    for phase,(start,end) in enumerate(zip(cfg['segments'][:-1],cfg['segments'][1:]),3):
        before = y.copy(); before_meta = {k:v.copy() for k,v in meta.items()}
        before_geo = reordered_geometry(cfg,before_meta,before_maintained if phase == 3 else maintained)
        birth = phase == 4 and do_birth
        if birth: y,meta = birth_map(cfg,y,meta)
        geo = reordered_geometry(cfg,meta,maintained); V = meta['capacities']; n = len(V); pre = f'phase{phase}_'; boundary = f'boundary{phase-1}_'
        kind = ('division' if birth else 'restore_native_graph' if phase == 3 and context.startswith('restore_')
                else 'maintain_rewired_graph' if phase == 3 and maintained else 'identity')
        for field,value in [('time',start),('state_before',before),('state_after',y),('kind',kind)]:
            check(label+'/'+boundary+field,not np.array_equal(data[boundary+field],value))
        for side,state,md,g in [('before',before,before_meta,before_geo),('after',y,meta,geo)]:
            nn = len(md['capacities']); flow = -g['K']@state[4*nn:5*nn]/md['capacities']
            check(label+'/'+boundary+'signal_'+side,float(abs(data[boundary+'signal_'+side]-state[4*nn:5*nn]).max()),lim['independent_rhs'])
            check(label+'/'+boundary+'flow_'+side,float(abs(data[boundary+'flow_'+side]-flow).max()),lim['independent_rhs'])
            for field,value in md.items(): check(label+'/'+boundary+field+'_'+side,not np.array_equal(data[boundary+field+'_'+side],value))
        if birth:
            nn = len(before_meta['capacities']); ww = V.reshape(nn,2)
            xold = before[:4*nn].reshape(nn,4); xnew = y[:4*n].reshape(nn,2,4)
            error = max(float(abs((ww[:,:,None]*xnew[:,:,:3]).sum(1)-before_meta['capacities'][:,None]*xold[:,:3]).max()),
                        float(abs((ww*y[4*n:5*n].reshape(nn,2)).sum(1)-before_meta['capacities']*before[4*nn:5*nn]).max()),
                        abs(float(V.sum()-before_meta['capacities'].sum())))
            check(label+'/'+boundary+'amount_conservation',error,lim['event_conservation'])
        values,times = data[pre+'state'],data[pre+'times']; inside,it = data[pre+'internal_state'],data[pre+'internal_times']
        expected_times = np.arange(round(start/cfg['sample_interval']),round(end/cfg['sample_interval'])+1)*cfg['sample_interval']
        check(label+'/'+pre+'times',not np.array_equal(times,expected_times))
        check(label+'/'+pre+'shape',values.shape != (len(times),16*n) or inside.shape != (len(it),16*n))
        check(label+'/'+pre+'clock',not(np.isfinite(it).all() and it[0] == start and it[-1] == end and (np.diff(it)>0).all()))
        for field in ['state','internal_state','rhs','signal','flow','transport_rate','physical_upper']:
            check(label+'/'+pre+'finite/'+field,not np.isfinite(data[pre+field]).all())
        for field,value in meta.items(): check(label+'/'+pre+'meta/'+field,not np.array_equal(data[pre+field],value))
        for field,value in [('sampled',values[0]),('accepted',inside[0]),('initial',data[pre+'initial'])]:
            check(label+'/'+pre+'initial/'+field,not np.array_equal(value,y))
        check(label+'/'+pre+'endpoints',not np.array_equal(values[-1],inside[-1]))
        expected = recovery_rates(cfg,values,V,geo['K']); flow = expected[:,15*n:16*n]/V
        for field,value in [('rhs',expected),('signal',values[:,4*n:5*n]),('flow',flow),('transport_rate',V*flow)]:
            check(label+'/'+pre+field,float(abs(data[pre+field]-value).max()),lim['independent_rhs'])
        for field,value in geo.items():
            actual = data[pre+'geometry_'+field]
            if field == 'kind': check(label+'/'+pre+'geometry/'+field,str(actual) != value)
            else: check(label+'/'+pre+'geometry/'+field,float(abs(actual-value).max()),lim['transport_spectrum'])
        upper = physical_upper(cfg,y,V)
        check(label+'/'+pre+'upper',float(abs(data[pre+'physical_upper']-upper).max()),1e-12)
        for descriptor,z in [('sampled',values),('accepted',inside)]:
            check(label+'/'+pre+descriptor+'/physical',max(0.,float(-(z[:,:5*n]/upper).min()),float((z[:,:5*n]/upper-1).max())),lim['physical_box'])
            gb,fb = balances(z,V,meta['GNR_origin'],meta['F_origin'])
            check(label+'/'+pre+descriptor+'/gene_budget',float(abs(gb).max()),lim['relative_gene_budget'])
            check(label+'/'+pre+descriptor+'/ligand_budget',float(abs(fb).max()),lim['relative_ligand_budget'])
            check(label+'/'+pre+descriptor+'/exchange_zero_sum',float(abs(z[:,15*n:16*n].sum(-1)).max()),lim['transport_conservation'])
            check(label+'/'+pre+descriptor+'/positive_counters',max(0.,float(-z[:,5*n:15*n].min())),lim['physical_box'])
            check(label+'/'+pre+descriptor+'/monotone_counters',max(0.,float(-np.diff(z[:,5*n:15*n],axis=0).min())),lim['physical_box'])
            if all(k in initial for k in ['initial_total','production','degradation']):
                Q0 = initial['initial_total'][pi]; PP = initial['production'][ci,pi]+z[:,13*n:14*n].sum(-1)
                DD = initial['degradation'][ci,pi]+z[:,14*n:15*n].sum(-1)
                scale = np.maximum.reduce([np.full(len(z),Q0),abs(PP),abs(DD)])
                check(label+'/'+pre+descriptor+'/full_ligand_history',float(abs((z[:,4*n:5*n]@V-Q0-PP+DD)/scale).max()),lim['relative_ligand_budget'])
        probe = ci == 0 and pi == 0
        check(label+'/'+pre+'probe_flag',bool(data[pre+'jacobian_probe_present']) != probe)
        if probe:
            scales = np.r_[np.tile(B,n),np.full(n,cfg['common_signal'])];eps = 1e-6
            d = np.zeros((5*n,16*n));d[np.arange(5*n),np.arange(5*n)] = eps*scales
            finite = ((recovery_rates(cfg,y+d,V,geo['K'])[:,:5*n]-recovery_rates(cfg,y-d,V,geo['K'])[:,:5*n])/(2*eps*scales[:,None])).T
            error = float(abs(finite-data[pre+'physical_jacobian']).max())
            check(label+'/'+pre+'jacobian',error,lim['independent_jacobian']);jacobian_probes.append(error)
        if parent_suffix is not None:
            scales = np.r_[np.tile(B,n),np.full(n,cfg['common_signal'])]
            check(label+'/'+pre+'old_suffix_replay',float(abs((values[:,:5*n]-parent_suffix[pre+'state'][:,:5*n])/scales).max()),lim['parent_path'])
            check(label+'/'+pre+'old_full_state',float(abs((values-parent_suffix[pre+'state'])/np.maximum(1.,abs(parent_suffix[pre+'state']))).max()),lim['reference_replay'])
        parts.append(dict(state=values.copy(),times=times.copy(),meta={k:v.copy() for k,v in meta.items()}))
        y = values[-1].copy()
    windows = [w0]
    part = parts[-1]; n = len(part['meta']['capacities'])
    for wi,timepoint in enumerate(cfg['readout_times'][1:],1):
        hi = round((timepoint-part['times'][0])/cfg['sample_interval']); lo = round((timepoint-cfg['readout_window']-part['times'][0])/cfg['sample_interval'])
        z = part['state']; W = ((z[hi,5*n:7*n]-z[lo,5*n:7*n])/cfg['readout_window']).reshape(n,2)
        row = dict(GN=W,GNRE=z[hi,:4*n].reshape(n,4),F=z[hi,4*n:5*n],state=z[hi].copy(),signal=z[hi,4*n:5*n],**part['meta'])
        for field,value in [('time',timepoint),('phase_index',4),*row.items()]:
            if field == 'GN':check(label+f'/w{wi}_'+field,float(abs(data[f'w{wi}_'+field]-value).max()),lim['independent_window'])
            else:check(label+f'/w{wi}_'+field,not np.array_equal(data[f'w{wi}_'+field],value))
        if parent_suffix is not None:
            check(label+f'/w{wi}_old_replay',float(abs((W-parent_suffix[f'w{wi+1}_GN'])/B[:2]).max()),lim['parent_window'])
        windows.append(row)
    return dict(task=task,windows=windows,prefix=prefix,phase3_initial=parts[0]['state'][0],
                phase4_initial=parts[-1]['state'][0],phase4_meta=parts[-1]['meta'],final_state=y,jacobian_errors=jacobian_probes)


RECOVERY_CONTEXTS = ['restore_birth','restore_no_birth','maintain_birth','maintain_no_birth','native_birth','native_no_birth']
RETURN_FLAGS = ['own_band_late','native_sham_late','proximity','return_to_native','regeneration100',
    'regeneration125','regenerated_return','eligible_band_recovery','eligible_return',
    'eligible_regenerated_return','late_sham_failure','retained_through_challenge']


def recovery_effects(flags,risk,solvers,P):
    """Matched preparation contrasts; conditional risk is fixed in the prefix."""
    weights = [('restore_birth-maintain_birth',[1,0,-1,0,0,0]),
        ('restore_no_birth-maintain_no_birth',[0,1,0,-1,0,0]),
        ('restore_birth-restore_no_birth',[1,-1,0,0,0,0]),
        ('maintain_birth-maintain_no_birth',[0,0,1,-1,0,0]),
        ('restoration_x_birth',[1,-1,-1,1,0,0])]
    rows,robust,bad = [],[],[]
    for scope in ['prefix_risk_primary','all24_secondary']:
      for label,w in weights:
        group = []
        for ci in range(2):
          for si,solver in enumerate(solvers):
            mask = np.asarray(risk[ci,si],bool) if scope == 'prefix_risk_primary' else np.ones(P,bool)
            delta = np.einsum('c,cp->p',np.asarray(w),np.asarray(flags[ci,si],float))[mask]
            enough = len(delta) >= 2
            mean = float(delta.mean()) if enough else None
            se = float(np.std(delta,ddof=1)/np.sqrt(len(delta))) if enough else None
            resolved = bool(enough and abs(mean) >= .25 and abs(mean) > 2*se)
            direction = int(np.sign(mean)) if enough else None
            row = dict(contrast=label,analysis=scope,source_clock=ci,solver=solver,all_preparations=P,
                effect_units=len(delta),effect_preparation_ids=np.flatnonzero(mask),estimable=enough,
                paired_differences=delta,paired_mean=mean,paired_SE=se,resolved=resolved,
                direction=direction,decision=direction if resolved else (0 if enough else None))
            rows.append(row);group.append(row)
        agreement = all((r['direction'],r['decision']) == (group[0]['direction'],group[0]['decision']) for r in group)
        if not agreement:bad.append(scope+'/'+label)
        robust.append(dict(contrast=label,analysis=scope,source_solver_agreement=agreement,
            resolved=bool(agreement and all(r['resolved'] for r in group)),
            direction=group[0]['direction'] if agreement else None,all_preparations=P))
    return dict(paired_effects=rows,robust_paired_effects=robust,
        paired_effect_decision_disagreements=len(bad),paired_effect_mismatches=bad)


def family_return(cfg,code,ancestor,case,sham):
    """Original-band return, native-sham proximity and newly synthesized amounts."""
    B = bounds(cfg['parameters']); windows = case['windows']; native = sham['windows']
    owncodes = [bands(w['GN'],B) for w in windows]
    shamcodes = [bands(w['GN'],B) for w in native]
    for w,s in zip(windows,native):
        if not (np.array_equal(w['ancestor'],s['ancestor']) and np.array_equal(w['path'],s['path'])):
            raise ValueError('Return requires physically matched descendant paths')
    ds = [np.sqrt(np.mean(((w['GNRE'][w['ancestor'] == ancestor]-s['GNRE'][s['ancestor'] == ancestor])/B)**2,-1))
          for w,s in zip(windows[1:],native[1:])]
    distance = float(np.concatenate(ds).max())
    result = dict.fromkeys(RETURN_FLAGS,False)
    if code not in [0,1]:return result,distance,None,None
    marker = 1-int(code); final = windows[-1]; take = final['ancestor'] == ancestor
    n = len(final['capacities']); y = case['final_state']; p = y[7*n:10*n].reshape(n,3)
    z = case['phase4_initial']; p125 = z[7*n:10*n].reshape(n,3)
    amount125 = case['phase4_meta']['capacities']*z[:4*n].reshape(n,4)[:,marker]
    r100 = float(((p-final['recovery_P_origin'])[take,marker]/final['recovery_GNR_origin'][take,marker]).min())
    r125 = float(((p-p125)[take,marker]/amount125[take]).min())
    own = all(np.all(c[w['ancestor'] == ancestor] == code) for c,w in zip(owncodes[1:],windows[1:]))
    nat = all(np.all(c[w['ancestor'] == ancestor] == code) for c,w in zip(shamcodes[1:],native[1:]))
    close = distance <= cfg['limits']['return_distance']; ret = own and nat and close
    g100,g125 = r100 >= cfg['limits']['new_production_ratio'],r125 >= cfg['limits']['new_production_ratio']
    result.update(own_band_late=own,native_sham_late=nat,proximity=close,return_to_native=ret,
        regeneration100=g100,regeneration125=g125,regenerated_return=ret and g100 and g125,
        retained_through_challenge=bool(np.all(owncodes[0][windows[0]['ancestor'] == ancestor] == code)))
    return result,distance,r100,r125


def recovery_observations(cfg,initial,collected,prefixes):
    P,n0,solvers = cfg['populations'],cfg['cells'],list(cfg['solvers']); B = bounds(cfg['parameters'])
    prep = {k:np.zeros((2,len(solvers),6,P),bool) for k in ['G','N','all']}
    risk = {k:np.zeros((2,len(solvers),P),bool) for k in ['G','N']}; records,rows = {},[]
    for ci in range(2):
      for si,solver in enumerate(solvers):
       for pi in range(P):
        source = initial['stable_codes'][ci,pi]; prefix = prefixes[f'c{ci}-{pi:02d}-{solver}']
        for label,code in [('N',0),('G',1)]:risk[label][ci,si,pi] = bool((prefix['eligible'] & (source == code)).any())
        for xi,ctx in enumerate(RECOVERY_CONTEXTS):
            key = f'c{ci}-{pi:02d}-{ctx}-{solver}'; case = collected[key]
            shamctx = 'native_no_birth' if ctx.endswith('_no_birth') else 'native_birth'
            sham = collected[f'c{ci}-{pi:02d}-{shamctx}-{solver}']
            flags = {f:np.zeros(n0,bool) for f in RETURN_FLAGS}; ds,r100,r125 = [],[],[]
            for a,code in enumerate(source):
                ff,dist,rr,ss = family_return(cfg,int(code),a,case,sham)
                eligible = bool(prefix['eligible'][a]); ff.update(
                    eligible_band_recovery=eligible and ff['own_band_late'],
                    eligible_return=eligible and ff['return_to_native'],
                    eligible_regenerated_return=eligible and ff['regenerated_return'],
                    late_sham_failure=eligible and not ff['native_sham_late'])
                for field,value in ff.items():flags[field][a] = value
                ds.append(dist);r100.append(rr);r125.append(ss)
            codes = [bands(w['GN'],B) for w in case['windows']]
            rec = dict(source_clock=ci,preparation=pi,solver=solver,context=ctx,source_codes=source,
                eligible=prefix['eligible'],eligible_all_loss=prefix['eligible_all_loss'],**flags,
                max_descendant_GNRE_RMS=np.asarray(ds),min_post100_production_ratio=r100,
                min_post125_production_ratio=r125,bands_by_window=codes,
                all_cell_band_counts=[[int((c == i).sum()) for i in range(4)] for c in codes])
            for label,code in [('N',0),('G',1),('all',None)]:
                take = prefix['eligible'] & (np.isin(source,[0,1]) if code is None else source == code)
                value = bool(take.any() and flags['regenerated_return'][take].all())
                prep[label][ci,si,xi,pi] = value;rec[label+'_risk_count'] = int(take.sum());rec[label+'_preparation_flag'] = value
            records[key] = rec
       for ctx in RECOVERY_CONTEXTS:
        group = [records[f'c{ci}-{pi:02d}-{ctx}-{solver}'] for pi in range(P)]
        row = dict(source_clock=ci,solver=solver,context=ctx,all_preparations=P)
        for label,code in [('N',0),('G',1)]:
            row[label+'_source_origins'] = sum(int((r['source_codes'] == code).sum()) for r in group)
            for field in ['eligible','eligible_all_loss',*RETURN_FLAGS]:
                row[label+'_'+field] = sum(int(r[field][r['source_codes'] == code].sum()) for r in group)
            row[label+'_risk_preparation_count'] = sum(r[label+'_risk_count'] > 0 for r in group)
            row[label+'_preparation_count'] = sum(r[label+'_preparation_flag'] for r in group)
        row['all_cell_counts_by_window'] = [np.asarray([r['all_cell_band_counts'][wi] for r in group]).sum(0) for wi in range(3)]
        rows.append(row)
    robust = [dict(context=ctx,profile=label,all_preparations=P,
        both_source_solver_count=int(prep[label][:,:,xi].all((0,1)).sum()),
        both_source_solver_ids=np.flatnonzero(prep[label][:,:,xi].all((0,1))).tolist())
        for xi,ctx in enumerate(RECOVERY_CONTEXTS) for label in ['G','N','all']]
    mismatches = []
    for ci in range(2):
      for pi in range(P):
       for ctx in RECOVERY_CONTEXTS:
        a,b = [records[f'c{ci}-{pi:02d}-{ctx}-{s}'] for s in solvers]
        for field in ['eligible','eligible_all_loss','own_band_late','return_to_native','regenerated_return','bands_by_window']:
            equal = (all(np.array_equal(x,y) for x,y in zip(a[field],b[field])) if field == 'bands_by_window' else np.array_equal(a[field],b[field]))
            if not equal:mismatches.append(dict(source_clock=ci,preparation=pi,context=ctx,field=field))
    return dict(records=records,prefix_records=prefixes,rows=rows,robust_rows=robust,preparation_flags=prep,
        risk_preparations=risk,solver_decision_disagreements=len(mismatches),solver_mismatches=mismatches,
        N_effect_status=dict(estimable=bool((risk['N'].sum(-1) >= 2).all()),prefix_risk_counts=risk['N'].sum(-1),
            paired_mean=None,paired_SE=None,reason='No estimable N risk contrast; no eligible N preparation is not evidence of no N effect.'),
        **recovery_effects(prep['G'],risk['G'],solvers,P))


def flat_config(protocol,stage):
    return dict(protocol[stage],**{k:protocol[k] for k in ['parameters','ligand_parameters','initial_cell','common_signal']},
                references=protocol['references'],limits=protocol[stage+'_limits'])


def check_merge(stage,cfg,role,actual,check):
    axes = {f:3 for f in ['state','ligand','window_GN','block_GN','integral_GN','production','degradation',
        'old_state','old_ligand','old_signal','sample_old_state','sample_old_ligand','sample_old_signal',
        'gene_production','gene_degradation','gene_noise','gene_projection','cell_ligand_production',
        'cell_ligand_degradation','cell_transport']}
    axes.update(last_xi=2,last_bridge=1,sample_last_xi=2,sample_last_bridge=1,hits=2,upper_hits=2,correction=2,
                initial_total=1,final_state=2,final_ligand=2,final_production=2,final_degradation=2,ids=0,donor_ids=0,pair_ids=0)
    offset = 0
    for bi,batch in enumerate(cfg['batches']):
        data = load_npz(Path(stage)/f'{role}-batch-{bi}.npz'); size = len(batch['ids'])
        check(f'history_replay/merge/{role}/{bi}/fields',set(data) != set(actual))
        check(f'history_replay/merge/{role}/{bi}/ids',not np.array_equal(data['ids'],batch['ids']))
        for f,z in data.items():
            if f in axes:
                idx = [slice(None)]*actual[f].ndim;idx[axes[f]] = slice(offset,offset+size)
                check(f'history_replay/merge/{role}/{bi}/'+f,not np.array_equal(actual[f][tuple(idx)],z))
            elif not (f.startswith('max_') or f == 'all_physical'):
                check(f'history_replay/merge/{role}/{bi}/'+f,not np.array_equal(actual[f],z))
        if bi == 0:extrema = {f:z.copy() for f,z in data.items() if f.startswith('max_') or f == 'all_physical'}
        else:
            for f,z in extrema.items():extrema[f] = np.logical_and(z,data[f]) if f == 'all_physical' else np.maximum(z,data[f])
        offset += size
    for f,z in extrema.items():check(f'history_replay/merge/{role}/'+f,not np.array_equal(actual[f],z))


def audit_history_stage(protocol,root,check):
    cfg = flat_config(protocol,'history_replay'); lim = cfg['limits']; stage = Path(root)/'history_replay'
    result = json.loads((stage/'result.json').read_text()); roles = cfg['roles']
    check('history_replay/batches/coverage',len(result['batches']) != len(cfg['batches']) or {r['batch'] for r in result['batches']} != set(range(len(cfg['batches']))))
    for row in result['batches']:
        bi = row['batch'];check(f'history_replay/batches/{bi}/ids',row['ids'] != cfg['batches'][bi]['ids'])
        check(f'history_replay/batches/{bi}/complete',not row['complete'] or row['time'] != cfg['duration'])
        expected = {f'{r}-batch-{bi}.npz' for r in roles}
        check(f'history_replay/batches/{bi}/files',set(row['files']) != expected)
        for name,pin in row['files'].items():check('history_replay/batches/hash/'+name,sha(stage/name) != pin)
    data = {r:load_npz(stage/(r+'.npz')) for r in roles}
    for r,value in data.items():
        check_merge(stage,cfg,r,value,check)
        audit_history_role(cfg,value,data['donor_closed_shared'],r,check,lim)
    donor = data['donor_closed_shared'];selfdata = data['self_replay']
    for f in donor:
        if f not in ['role','context','donor_ids']:
            check('history_replay/self_validation/'+f,not np.array_equal(donor[f],selfdata[f]))
    parent = Path(cfg['references']['fresh']['root'])/'formation.npz'
    common = Path(cfg['references']['communication']['root'])/'formation/common.npz'
    fresh = load_npz(parent); check_shared_anchor(cfg,donor,fresh,check,lim)
    refs = {s:load_npz(Path(cfg['references']['communication']['root'])/f'formation/reference-shared-{s}.npz') for s in ['BDF','Radau']}
    for r,z in data.items():audit_homogeneous(cfg,z,refs,'shared',check,lim)
    observed = dict(data,donor_closed_shared=fresh,common=load_npz(common))
    independent = history_observations(cfg,observed)
    for f,value in independent.items():compare(check,'history_replay/reported/'+f,result[f],clean(value),1e-10)
    for f in ['paired_effect_decision_disagreements','pair_effect_decision_disagreements']:
        check('history_replay/'+f,independent[f],lim[f])
    check('history_replay/receivers',result['receiver_preparations'] != cfg['populations'])
    check('history_replay/cluster_units',result['independent_pair_clusters'] != cfg['populations']//2)
    check('history_replay/new_preparations',result['new_independent_preparations'] != 0)
    check('history_replay/scientific_source/donor',result['scientific_sources']['donor'] != str(parent))
    check('history_replay/scientific_source/common',result['scientific_sources']['common'] != str(common))
    check('history_replay/anchors/hash',result['anchors_sha256'] != sha(stage/'anchors.json'))
    anchor = json.loads((stage/'anchors.json').read_text())
    check_reported_gates(check,'history_replay/anchor_report',anchor['checks'])
    check('history_replay/anchor/truth',bool(anchor['passed']) != all(r['passed'] for r in anchor['checks']))
    check('history_replay/anchor/complete',not anchor['complete'])
    check('history_replay/anchor/pass',not anchor['passed'])
    check_reported_gates(check,'history_replay/producer_gates',result['checks'])
    check('history_replay/producer_truth',bool(result['numerical_pass']) != all(r['passed'] for r in result['checks']))
    check('history_replay/producer_pass',not result['numerical_pass']);check('history_replay/complete',not result['complete'])
    return dict(complete=result['complete'],producer_pass=result['numerical_pass'],robust_rows=independent['robust_rows'],
        effects=independent['effects'],result_sha256=sha(stage/'result.json'),new_integrations=0,new_root_searches=0)


def audit_recovery_stage(protocol,root,check):
    cfg = flat_config(protocol,'recovery');lim = cfg['limits'];stage = Path(root)/'recovery'
    result = json.loads((stage/'result.json').read_text());parent = Path(cfg['references']['endogenous']['root'])
    initial = load_npz(stage/'initial.npz'); oldinitial = load_npz(parent/'initial.npz')
    check('recovery/initial/fields',set(initial) != set(oldinitial))
    for f,z in oldinitial.items():check('recovery/initial/'+f,not np.array_equal(initial[f],z))
    tasks = recovery_tasks(cfg);rows = {r['key']:r for r in result['cases']}
    check('recovery/case_coverage',len(rows) != len(result['cases']) or set(rows) != {t['key'] for t in tasks})
    check('recovery/file_coverage',{p.stem for p in (stage/'cases').glob('*.npz')} != {t['key'] for t in tasks})
    check('recovery/case_count',result['case_count'] != len(tasks));check('recovery/segment_count',result['segment_count'] != 2*len(tasks))
    collected,prefixes,paired = {},{},{}; B = bounds(cfg['parameters'])
    for ci in range(2):
      for pi in range(cfg['populations']):
       for solver in cfg['solvers']:
        old = {c:load_npz(parent/'cases'/f'c{ci}-{pi:02d}-{c}-divided-{solver}.npz') for c in ['local','rewired']}
        prekey = f'c{ci}-{pi:02d}-{solver}'
        prefixes[prekey] = prefix_observations(cfg,initial['stable_codes'][ci,pi],old['rewired'],old['local'])
        for context in cfg['contexts']:
            key = f'c{ci}-{pi:02d}-{context}-{solver}';task = dict(source_clock=ci,pi=pi,solver=solver,context=context,key=key)
            row = rows[key];path = stage/'cases'/(key+'.npz');data = load_npz(path)
            parentcontext = 'local' if context.startswith('native_') else 'rewired'
            sourcepath = parent/'cases'/f'c{ci}-{pi:02d}-{parentcontext}-divided-{solver}.npz'
            for f,v in task.items():check('recovery/record/'+key+'/'+f,row[f] != v)
            check('recovery/record/'+key+'/success',not row['success'])
            check('recovery/record/'+key+'/sha',row['sha256'] != sha(path))
            check('recovery/record/'+key+'/parentpath',row['parent_path'] != str(sourcepath))
            check('recovery/record/'+key+'/parentsha',row['parent_sha256'] != sha(sourcepath))
            check('recovery/record/'+key+'/segments',len(row['segments']) != 2)
            for i,r in enumerate(row['segments']):check('recovery/record/'+key+f'/segment/{i}',not(r['success'] and r['reached_end']))
            source = old[parentcontext]
            collected[key] = audit_recovery_case(cfg,initial,source,old['local'],task,data,check,lim,
                parent_suffix=source if context in ['restore_birth','native_birth'] else None)
            pairkey = ci,pi,context
            if solver == 'BDF':
                paired[pairkey] = {f'phase{p}_state':data[f'phase{p}_state'][:,:5*len(data[f'phase{p}_capacities'])].copy() for p in [3,4]}
                paired[pairkey].update({f'w{w}_GN':data[f'w{w}_GN'].copy() for w in [0,1,2]})
            else:
                other = paired.pop(pairkey)
                for p in [3,4]:
                    n = len(data[f'phase{p}_capacities']);scale = np.r_[np.tile(B,n),np.full(n,cfg['common_signal'])]
                    check('recovery/'+key+f'/phase{p}_solver_path',float(abs((data[f'phase{p}_state'][:,:5*n]-other[f'phase{p}_state'])/scale).max()),lim['solver_path'])
                for w in [0,1,2]:check('recovery/'+key+f'/w{w}_solver_window',float(abs((data[f'w{w}_GN']-other[f'w{w}_GN'])/B[:2]).max()),lim['solver_window'])
    check('recovery/solver_pairing_complete',bool(paired))
    independent = recovery_observations(cfg,initial,collected,prefixes)
    for f,value in independent.items():compare(check,'recovery/reported/'+f,result[f],clean(value),1e-10)
    for field in ['solver_decision_disagreements','paired_effect_decision_disagreements']:check('recovery/'+field,independent[field],lim[field])
    for ci in range(2):
      for si in range(len(cfg['solvers'])):
        check('recovery/fixed_G_risk',not np.array_equal(np.flatnonzero(independent['risk_preparations']['G'][ci,si]),cfg['prefix_eligible_G_preparations']))
        check('recovery/fixed_N_risk',not np.array_equal(np.flatnonzero(independent['risk_preparations']['N'][ci,si]),cfg['prefix_eligible_N_preparations']))
        total = sum(int((p['eligible'] & (p['source_codes'] == 1)).sum()) for k,p in prefixes.items() if k.startswith(f'c{ci}-') and k.endswith('-'+list(cfg['solvers'])[si]))
        check('recovery/fixed_G_families',total != cfg['prefix_eligible_G_families'])
    gates = result['numerical']['checks'];check_reported_gates(check,'recovery/producer_gates',gates)
    truth = all(r['passed'] for r in gates)
    check('recovery/producer_truth',bool(result['numerical_pass']) != truth or bool(result['numerical']['passed']) != truth)
    check('recovery/producer_pass',not result['numerical_pass']);check('recovery/complete',not result['complete'])
    check('recovery/new_preparations',result['new_independent_preparations'] != 0)
    return dict(complete=result['complete'],producer_pass=result['numerical_pass'],robust_rows=independent['robust_rows'],
        robust_paired_effects=independent['robust_paired_effects'],rows=independent['rows'],
        risk_preparations=independent['risk_preparations'],N_effect_status=independent['N_effect_status'],
        result_sha256=sha(stage/'result.json'),new_integrations=0,new_root_searches=0)


def provenance(protocol,root,check):
    root = Path(root);repo = Path(__file__).resolve().parents[2]
    sources = json.loads((root/'sources.json').read_text());precheck = json.loads((root/'precheck.json').read_text())
    required = {'embryo/formation_history_replay.py','benchmarks/stage_response/formation_history_replay.py',
        'benchmarks/stage_response/formation_history_replay_readouts.py','tests/test_formation_history_replay.py',
        'tests/test_formation_history_replay_readouts.py','embryo/neighbor_recovery_factorial.py',
        'benchmarks/stage_response/neighbor_recovery_factorial.py','tests/test_neighbor_recovery_factorial.py',
        'tests/test_neighbor_recovery_factorial_runner.py','benchmarks/stage_response/identity_feedback_recovery_audit.py',
        'tests/test_identity_feedback_recovery_audit.py','benchmarks/stage_response/identity_feedback_recovery.py',
        'benchmarks/stage_response/identity_feedback_recovery_precheck.py','benchmarks/stage_response/identity_feedback_recovery_plot.py',
        'tests/test_identity_feedback_recovery.py','docs/identity_feedback_recovery_protocol.json','docs/identity_feedback_recovery.md',
        'embryo/communication_formation.py','benchmarks/stage_response/communication_formation.py',
        'benchmarks/stage_response/communication_formation_readouts.py','benchmarks/stage_response/communication_identity_audit.py',
        'benchmarks/stage_response/endogenous_identity.py','embryo/fresh_identity_formation.py','embryo/endogenous_identity.py',
        'embryo/identity_common_garden.py','embryo/noise_formation.py','embryo/progenitor_formation.py',
        'embryo/formation_feedback_control.py','embryo/growing_local_transport.py','embryo/tristable.py',
        'benchmarks/stage_response/source_snapshot.py','docs/identity_feedback_recovery_precheck.json'}
    check('provenance/source_coverage',set(sources) != required)
    for name,pin in sources.items():
        rel = Path(name)
        if rel.is_absolute() or '..' in rel.parts:raise ValueError('Invalid frozen relative path')
        check('provenance/current/'+name,sha(repo/rel) != pin)
        check('provenance/snapshot/'+name,sha(root/'source'/rel) != pin)
    check('provenance/registration',sha(root/'registration.json') != sources['docs/identity_feedback_recovery_protocol.json'])
    check('provenance/precheck/frozen',sha(root/'precheck.json') != sources['docs/identity_feedback_recovery_precheck.json'])
    check('provenance/precheck/registration',precheck['protocol_sha256'] != sha(root/'registration.json'))
    check('provenance/precheck/passed',not precheck['passed'])
    check('provenance/precheck/no_solves',precheck['new_integrations'] != 0 or precheck['new_root_searches'] != 0)
    check('provenance/precheck/source_coverage',set(precheck['scientific_source_hashes']) != required-{'docs/identity_feedback_recovery_precheck.json'})
    for name,pin in precheck['scientific_source_hashes'].items():check('provenance/precheck/source/'+name,sha(repo/name) != pin)
    check_reported_gates(check,'provenance/precheck/reported',precheck['checks'])
    compare(check,'provenance/precheck/reference_pins',precheck['reference_pins'],{k:v['hashes'] for k,v in protocol['references'].items()})
    counts,unique,priorcounts = {},{},{}
    expected = {'fresh':(661,662),'endogenous':(846,847),'communication':(514,515)}
    for label,ref in protocol['references'].items():
        base = Path(ref['root']); manifest = json.loads((base/'manifest.json').read_text())['files']
        files = {name:(pin['sha256'] if isinstance(pin,dict) else pin) for name,pin in manifest.items()}
        for name,pin in ref['hashes'].items():
            if name in files:check('provenance/'+label+'/pin_agreement/'+name,files[name] != pin)
            files[name] = pin
        counts[label],unique[label] = len(manifest),len(files)
        check('provenance/'+label+'/inventory_count',(counts[label],unique[label]) != expected[label])
        for name,pin in files.items():check('provenance/'+label+'/inventory/'+name,sha(base/name) != pin)
        oldresult = json.loads((base/'result.json').read_text());oldaudit = json.loads((base/'independent_audit.json').read_text())
        oldverification = json.loads((base/'verification.json').read_text())
        check('provenance/'+label+'/qualified',not reference_qualified(label,oldresult,oldaudit,oldverification))
        oldsources = json.loads((base/'sources.json').read_text());priorcounts[label] = len(oldsources)
        for name,pin in oldsources.items():check('provenance/'+label+'/live_frozen_source/'+name,sha(repo/name) != pin)
        for f,v in [('root',str(base)),('manifest_entries',counts[label]),('unique_files',unique[label]),('manifest_sha256',sha(base/'manifest.json'))]:
            check('provenance/precheck/inventory/'+label+'/'+f,precheck['parent_inventories'][label][f] != v)
    compare(check,'provenance/precheck/prior_source_counts',precheck['prior_frozen_source_counts'],priorcounts)
    for name,pin in precheck['inspected_prefix_files'].items():
        check('provenance/prefix_precheck/'+name,sha(Path(protocol['references']['endogenous']['root'])/name) != pin)
    expected_prefixes = {f'cases/c{ci}-{pi:02d}-{ctx}-divided-{s}.npz' for ci in range(2) for pi in range(24) for ctx in ['local','rewired'] for s in ['BDF','Radau']}
    check('provenance/prefix_precheck/coverage',set(precheck['inspected_prefix_files']) != expected_prefixes)
    fresh = json.loads((Path(protocol['references']['fresh']['root'])/'registration.json').read_text())
    endogenous = json.loads((Path(protocol['references']['endogenous']['root'])/'registration.json').read_text())
    for f in ['parameters','ligand_parameters','initial_cell','common_signal']:
        check('provenance/fixed/'+f,protocol[f] != fresh[f] or protocol[f] != endogenous[f])
    for f in ['cells','populations','conditions','omega','fine_step','coarse_factor','noise_stop','duration','sample_interval','readout_times','readout_window','initial_ligand','batches']:
        check('provenance/fixed/history/'+f,protocol['history_replay'][f] != fresh['formation'][f])
    for f in ['cells','populations','solvers','duration','division_times','division_fractions','amount_fractions','rewire_start','rewire_end','permutation','diffusivity']:
        check('provenance/fixed/recovery/'+f,protocol['recovery'][f] != endogenous[f])
    h,r = protocol['history_replay'],protocol['recovery']
    check('provenance/pair_swap',h['permutation'] != [i^1 for i in range(24)])
    check('provenance/pair_units',h['pair_ids'] != [i//2 for i in range(24)] or h['pair_clusters'] != 12)
    check('provenance/roles',h['roles'] != ['donor_closed_shared','self_replay','cross_replay'])
    check('provenance/recovery_contexts',r['contexts'] != RECOVERY_CONTEXTS)
    check('provenance/recovery_clocks',r['segments'] != [100.,125.,200.] or r['readout_times'] != [100.,150.,200.] or r['prechallenge_window'] != [65.,75.])
    check('provenance/primary_risk_units',r['primary_effect_units'] != 'prefix_eligible_preparations')
    check('provenance/resources',protocol['resources'] != dict(workers=4,threads_per_worker=1,address_space_per_worker_gib=8))
    environment = json.loads((root/'provenance.json').read_text())
    for f in ['new_chemical_preparations','new_developmental_histories']:check('provenance/no_new_replication/'+f,environment[f] != 0)
    check('provenance/environment/pairs',environment['formation_pair_clusters'] != 12)
    check('provenance/environment/preparations',environment['recovery_preparations'] != 24)
    return dict(source_count=len(sources),parent_manifest_counts=counts,parent_unique_file_counts=unique)


def audit(root):
    started = time.perf_counter();root = Path(root);book = CheckBook()
    protocol = json.loads((root/'registration.json').read_text());result = json.loads((root/'result.json').read_text())
    pins = provenance(protocol,root,book); stages = {}
    for name,function in [('history_replay',audit_history_stage),('recovery',audit_recovery_stage)]:
        before = len(book.failures)
        try:stages[name] = function(protocol,root,book)
        except (KeyError,ValueError,TypeError,IndexError,OSError,AssertionError) as error:
            book('stage/'+name+'/exception/'+type(error).__name__,1.)
            stages[name] = dict(complete=False,producer_pass=False,audit_error=str(error),new_integrations=0,new_root_searches=0)
        stages[name]['qualified'] = len(book.failures) == before
        row = result['stages'][name]
        book('reported/stage/'+name+'/complete',bool(row['complete']) != bool(stages[name]['complete']))
        book('reported/stage/'+name+'/numerical',bool(row['numerical_pass']) != bool(stages[name]['producer_pass']))
        if 'result_sha256' in row:book('reported/stage/'+name+'/hash',row['result_sha256'] != sha(root/name/'result.json'))
    book('reported/version',result['version'] != protocol['version'])
    book('reported/registration',result['registration_sha256'] != sha(root/'registration.json'))
    book('reported/source_count',result['source_count'] != pins['source_count'])
    book('reported/complete',bool(result['complete']) != all(s['complete'] for s in stages.values()))
    book('reported/numerical',bool(result['numerical_pass']) != all(s['producer_pass'] for s in stages.values()))
    for f in ['new_chemical_preparations','new_developmental_histories']:book('reported/'+f,result[f] != 0)
    receipt = book.receipt()
    return clean(dict(version='identity-feedback-recovery-independent-audit-v1',**receipt,
        qualified=receipt['passed'] and all(s['qualified'] for s in stages.values()),stages=stages,provenance=pins,
        registration_sha256=sha(root/'registration.json'),result_sha256=sha(root/'result.json'),
        new_integrations=0,new_root_searches=0,elapsed_seconds=time.perf_counter()-started,limitations=protocol['scope']))


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root');args=parser.parse_args()
    outcome=audit(args.root)
    destination=Path(args.root)/'independent_audit.json'
    destination.write_text(json.dumps(outcome,indent=2,allow_nan=False)+'\n')
    print(json.dumps({k:outcome[k] for k in ['qualified','check_count','failed_checks','elapsed_seconds']}))
