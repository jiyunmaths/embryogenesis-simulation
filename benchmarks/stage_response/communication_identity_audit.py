"""Independent saved-data audit for the communication/identity comparison.

This module imports no production model, classifier or readout.  It never
integrates a trajectory or searches for a root.  Finite differences evaluate
only the independently written instantaneous rates below.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import re
import time

import numpy as np


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8*1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def clean(value):
    if isinstance(value, np.ndarray): return clean(value.tolist())
    if isinstance(value, np.generic): return clean(value.item())
    if isinstance(value, dict): return {k: clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)): return [clean(v) for v in value]
    if isinstance(value, float) and not np.isfinite(value): return None
    return value


def compare(check, name, actual, expected, atol=0.):
    if isinstance(expected, dict):
        check(name+'/keys', not isinstance(actual, dict) or set(actual) != set(expected))
        if not isinstance(actual, dict): return
        for k, v in expected.items():
            if k in actual: compare(check, name+'/'+str(k), actual[k], v, atol)
    elif isinstance(expected, (list, tuple)):
        check(name+'/length', not isinstance(actual, (list, tuple)) or len(actual) != len(expected))
        if not isinstance(actual, (list, tuple)): return
        for i, (a, b) in enumerate(zip(actual, expected)):
            compare(check, name+'/'+str(i), a, b, atol)
    elif isinstance(expected, (bool, int, str)) or expected is None:
        check(name, actual != expected)
    else:
        check(name, abs(actual-expected), atol)


def bounds(p):
    return np.array([(p['vsg1']+p['vsg2'])/p['kdg'],
                     (p['vsn1']+p['vsn2'])/p['kdn'],
                     (p['vsfr1']+p['vsfr2'])/p['kdfr'], 1.])


def bands(GN, B):
    gn = np.asarray(GN)/np.asarray(B)[:2]
    g, n = gn[..., 0], gn[..., 1]
    return np.where((n >= .8) & (g <= .1), 0,
                    np.where((g >= .8) & (n <= .1), 1,
                             np.where((g >= .25) & (n >= .25), 2, 3)))


def regulator_fluxes(cfg, x, S):
    p = cfg['parameters']
    G, N, R, E = np.moveaxis(np.asarray(x), -1, 0)
    h = lambda value, k, power: value**power/(k**power+value**power)
    prod = np.stack([
        (p['vsg1']*h(E,p['Kag1'],p['r'])+p['vsg2']*h(G,p['Kag2'],p['s']))/(1+(N/p['Kig'])**p['q']),
        (p['vsn1']/(1+(E/p['Kin1'])**p['u'])+p['vsn2']*h(N,p['Kan'],p['v']))/(1+(G/p['Kin2'])**p['w']),
        p['vsfr1']/(1+N/p['Kifr'])+p['vsfr2']*h(G,p['Kafr'],1),
        p['va']*R*np.asarray(S)/(p['Kd']+np.asarray(S))*(1-E)/(p['Ka']+1-E),
    ], axis=-1)
    loss = np.stack([p['kdg']*G, p['kdn']*N, p['kdfr']*R,
                     p['vin']*E/(p['Ki']+E)], axis=-1)
    return prod, loss


def ligand_source(cfg, N):
    p = cfg['ligand_parameters']; u = np.asarray(N)**p['z']
    return p['basal']+p['vsf']*u/(p['Kaf']**p['z']+u)


def ring_K(n, conductance):
    """Independent edge assembly, including the three-cell case."""
    K = np.zeros((n,n))
    for i in range(n):
        j = (i+1) % n
        K[i,i] += conductance; K[j,j] += conductance
        K[i,j] -= conductance; K[j,i] -= conductance
    return K


def formation_step(cfg, x, F, dt, xi, noise_on, context):
    x, F = np.asarray(x), np.asarray(F)
    S = np.full_like(F,cfg['common_signal']) if context == 'common' else F
    prod, loss = regulator_fluxes(cfg,x,S)
    raw = x+dt*(prod-loss)
    noise = np.zeros_like(raw)
    if noise_on:
        noise[...,:3] = np.sqrt(dt*(prod[...,:3]+loss[...,:3])/cfg['omega'])*xi
        raw = raw+noise
    new = np.maximum(raw,0.); new[...,3] = np.minimum(new[...,3],1.)
    q = ligand_source(cfg,x[...,1]); decay = cfg['ligand_parameters']['kdf']*F
    if context == 'shared': exchange = q.mean(-1,keepdims=True)-q
    elif context == 'local': exchange = -F@ring_K(F.shape[-1],cfg['edge_conductance']).T
    elif context in ['autocrine','common']: exchange = np.zeros_like(F)
    else: raise ValueError('Unknown formation context')
    return dict(x=new,F=F+dt*(q-decay+exchange),raw=raw,noise=noise,
                projection=new-raw,production=dt*prod[...,:3],loss=dt*loss[...,:3],
                ligand_production=dt*q,ligand_loss=dt*decay,exchange=dt*exchange)


def formation_observations(cfg, data):
    W = np.asarray(data['window_GN']); code = bands(W,bounds(cfg['parameters']))
    count = np.stack([(code == k).sum(-1) for k in range(4)],axis=-1)
    opposing = (count[...,0] >= 2) & (count[...,1] >= 2)
    retained = opposing.all(1)
    stable = np.full(code.shape[:1]+code.shape[2:],-1,int)
    for k in [0,1]: stable[(code == k).all(1)] = k
    return dict(codes=code,counts=count,opposing=opposing,retained=retained,
                stable_codes=stable,normalized_means=(W/bounds(cfg['parameters'])[:2]).mean((-3,-2)))


def formation_readouts(cfg,data):
    obs = formation_observations(cfg,data); W = data['window_GN']; B = bounds(cfg['parameters'])
    code,count,opp,retained,stable = [obs[k] for k in ['codes','counts','opposing','retained','stable_codes']]
    nearly = opp & ((count[...,0]+count[...,1]) >= 12); rows = []
    for ri,dt in enumerate(data['dt']):
      for ci,condition in enumerate(cfg['conditions']):
        rows.append(dict(source_clock=ri,source_dt=float(dt),condition=condition,preparations=cfg['populations'],
            retained_opposing_count=int(retained[ri,ci].sum()),retained_ids=np.flatnonzero(retained[ri,ci]).tolist(),
            opposing_count_by_window=opp[ri,:,ci].sum(-1).tolist(),nearly_resolved_count_by_window=nearly[ri,:,ci].sum(-1).tolist(),
            pooled_band_fractions=(count[ri,:,ci].mean(1)/cfg['cells']).tolist(),
            mean_normalized_GN=(W[ri,:,ci]/B[:2]).mean((1,2)).tolist(),
            stable_profile_origins={label:int((stable[ri,ci] == k).sum()) for k,label in [(0,'N'),(1,'G')]},
            final_profile_counts={label:int(count[ri,-1,ci,:,k].sum()) for k,label in enumerate(['N','G','C','Other'])},
            evidence_floor_met=bool(retained[ri,ci].sum() >= 6)))
    mismatches = [dict(window=float(cfg['readout_times'][wi]),condition=cfg['conditions'][ci],
                       preparation=int(pi),cell=int(ai),fine_code=int(code[0,wi,ci,pi,ai]),coarse_code=int(code[1,wi,ci,pi,ai]))
                  for wi,ci,pi,ai in np.argwhere(code[0] != code[1])]
    return dict(rows=rows,codes=code,counts=count,opposing=opp,nearly_resolved=nearly,retained=retained,
        stable_codes=stable,retained_both_clocks=retained.all(0),individual_clock_mismatches=mismatches,
        maximum_individual_normalized_GN_clock_difference=float(abs((W[0]-W[1])/B[:2]).max()),
        interpretation='Same24 chemical preparations and raw Brownian streams reused; no new independent cohort or zygote histories. Aggregate timestep gates do not establish cellwise path convergence.')


def formation_paired(cfg,obs):
    rows,robust,effects = [],[],[]; contexts = cfg['contexts']
    for ai,a in enumerate(contexts):
      for b in contexts[ai+1:]:
       for ri in range(2):
        for ci,condition in enumerate(cfg['conditions']):
            ra,rb = obs[a]['retained'][ri,ci],obs[b]['retained'][ri,ci]
            na,nb = obs[a]['counts'][ri,-1,ci,:,0],obs[b]['counts'][ri,-1,ci,:,0]
            ga,gb = obs[a]['counts'][ri,-1,ci,:,1],obs[b]['counts'][ri,-1,ci,:,1]
            rows.append(dict(first=a,second=b,source_clock=ri,condition=condition,preparations=cfg['populations'],
                both_retained=int((ra & rb).sum()),only_first_retained=int((ra & ~rb).sum()),
                only_second_retained=int((~ra & rb).sum()),neither_retained=int((~ra & ~rb).sum()),
                paired_final_N_count_difference=(nb-na).tolist(),paired_final_G_count_difference=(gb-ga).tolist(),
                mean_second_minus_first_N_fraction=float((nb-na).mean()/cfg['cells']),
                mean_second_minus_first_G_fraction=float((gb-ga).mean()/cfg['cells']),
                cell_band_disagreements_by_window=np.count_nonzero(obs[a]['codes'][ri,:,ci] != obs[b]['codes'][ri,:,ci],axis=(-2,-1)).tolist()))
    for context in contexts:
      for ci,condition in enumerate(cfg['conditions']):
        flag = obs[context]['retained_both_clocks'][ci]
        robust.append(dict(context=context,condition=condition,preparations=cfg['populations'],
            retained_both_clocks_count=int(flag.sum()),retained_both_clocks_ids=np.flatnonzero(flag).tolist(),
            evidence_floor_met=bool(flag.sum() >= 6)))
    requests = [(a,b,0,0) for a,b in [('shared','common'),('shared','autocrine'),('shared','local'),('local','autocrine')]]
    requests += [(context,context,0,1) for context in contexts]; disagreements = 0
    for first,second,ca,cb in requests:
        clocks,decisions = [],[]
        for ri in range(2):
            a,b = obs[first]['retained'][ri,ca],obs[second]['retained'][ri,cb]
            delta = a.astype(float)-b; row = effect_row(a,b); decision = row['decision']; decisions.append(decision)
            clocks.append(dict(source_clock=ri,preparations=len(a),paired_differences=delta.tolist(),
                first_success_ids=row['intervention_ids'],second_success_ids=row['reference_ids'],
                paired_mean=row['paired_mean'],paired_standard_error=row['paired_SE'],resolved=row['resolved'],direction=decision,
                only_first=int((a & ~b).sum()),only_second=int((~a & b).sum()),both=int((a & b).sum()),neither=int((~a & ~b).sum())))
        disagreements += int(decisions[0] != decisions[1])
        effects.append(dict(first=first,second=second,first_condition=cfg['conditions'][ca],second_condition=cfg['conditions'][cb],
            clocks=clocks,resolved_both_clocks=bool(decisions[0] != 0 and decisions[0] == decisions[1]),
            direction=decisions[0] if decisions[0] == decisions[1] else None,
            interpretation='Unresolved contrasts are not equivalence; matched clocks are numerical alternatives, not additional preparations.'))
    return dict(paired_rows=rows,robust_rows=robust,prespecified_effects=effects,paired_effect_decision_disagreements=disagreements,
        claim_boundary='Constant supplied input removes intercellular reception feedback but leaves the assumed multistable intracellular circuit and the same intrinsic noise. Its formation is evidence that communication is unnecessary for that operational outcome in this preparation, not that communication has no effect.')


def gaussian_receipts(cfg,data,check,label):
    """Replay only the registered Gaussian streams, not chemical dynamics."""
    h = cfg['fine_step']; per = round(cfg['sample_interval']/(2*h))
    for bi,batch in enumerate(cfg['batches']):
        ids = np.asarray(batch['ids']); shape = (len(ids),cfg['cells'],3)
        rng = np.random.Generator(np.random.PCG64(batch['noise_seed']))
        bridge = np.random.Generator(np.random.PCG64(batch['bridge_seed']))
        for j,t in enumerate(data['times'][1:],1):
            noisy = max(0,min(per,round(cfg['noise_stop']/(2*h))-(j-1)*per))
            xi = np.zeros(shape); zeta = np.zeros(shape)
            if noisy:
                xi = rng.standard_normal((noisy,)+shape)[-1]
                zeta = bridge.standard_normal((noisy,)+shape)[-1]
            if noisy < per: xi = np.zeros(shape); zeta = np.zeros(shape)
            expected = np.stack([(xi-zeta)/np.sqrt(2),xi])
            actual = np.take(data['sample_last_xi'][:,j],ids,axis=1)
            check(f'{label}/random/{bi}/{j}/xi',float(abs(actual-expected).max()))
            check(f'{label}/random/{bi}/{j}/bridge',float(abs(data['sample_last_bridge'][j,ids]-zeta).max()))


def audit_formation(cfg,data,context,check,limits):
    """Reconstruct every saved update/window and all signed amount budgets."""
    label = 'formation/'+context; n = cfg['cells']; P = cfg['populations']
    dt = np.array([cfg['fine_step'],2*cfg['fine_step']])
    times = np.arange(round(cfg['duration']/cfg['sample_interval'])+1)*cfg['sample_interval']
    check(label+'/times',not np.array_equal(data['times'],times))
    check(label+'/dt',not np.array_equal(data['dt'],dt))
    check(label+'/context',str(data['context']) != context)
    check(label+'/ids',not np.array_equal(data['ids'],np.arange(P)))
    check(label+'/conditions',not np.array_equal(data['conditions'],cfg['conditions']))
    check(label+'/state_shape',data['state'].shape != (2,len(times),2,P,n,4))
    check(label+'/F_shape',data['ligand'].shape != (2,len(times),2,P,n))
    check(label+'/capacities',not np.array_equal(data['capacities'],np.ones(n)))
    x,F = data['state'],data['ligand']; B = bounds(cfg['parameters'])
    x0 = np.asarray(cfg['initial_cell']); F0 = cfg['initial_ligand']
    check(label+'/initial/x',not np.array_equal(x[:,0],np.broadcast_to(x0,x[:,0].shape)))
    check(label+'/initial/F',not np.array_equal(F[:,0],np.full_like(F[:,0],F0)))
    for field in ['gene_production','gene_degradation','gene_noise','gene_projection',
                  'cell_ligand_production','cell_ligand_degradation','cell_transport',
                  'integral_GN','block_GN']:
        check(label+'/initial/'+field,float(abs(data[field][:,0]).max()))
    for field,value in data.items():
        if np.issubdtype(np.asarray(value).dtype,np.number):
            check(label+'/finite/'+field,not np.isfinite(value).all())
    physical = max(0.,float(-x.min()),float((x[...,3]-1).max()),float(-F.min()))
    check(label+'/physical',physical)
    check(label+'/reported_physical',not np.asarray(data['all_physical']).all())
    for field,limit in [('max_gene_budget',limits['relative_gene_budget']),
                        ('max_cell_ligand_budget',limits['relative_cell_ligand_budget']),
                        ('max_transport_sum',limits['transport_sum']),
                        ('max_noiseoff_root_motion',limits['noiseoff_root_motion'])]:
        check(label+'/all_step_report/'+field,float(np.asarray(data[field]).max()),limit)
    Pg,Dg,Ng,Cg = [data[k] for k in ['gene_production','gene_degradation','gene_noise','gene_projection']]
    scale = np.maximum.reduce([np.broadcast_to(x0[:3],Pg.shape),abs(Pg),abs(Dg),np.full(Pg.shape,1e-300)])
    gb = float(abs((x[...,:3]-x0[:3]-Pg+Dg-Ng-Cg[...,:3])/scale).max())
    check(label+'/gene_budget',gb,limits['relative_gene_budget'])
    PF,DF,T = [data[k] for k in ['cell_ligand_production','cell_ligand_degradation','cell_transport']]
    scale = np.maximum.reduce([np.full(PF.shape,F0),abs(PF),abs(DF),np.full(PF.shape,1e-300)])
    fb = float(abs((F-F0-PF+DF-T)/scale).max())
    check(label+'/cell_ligand_budget',fb,limits['relative_cell_ligand_budget'])
    check(label+'/exchange_sum',float(abs(T.sum(-1)).max()),limits['transport_sum'])
    check(label+'/production_sum',float(abs(data['production']-PF.sum(-1)).max()))
    check(label+'/degradation_sum',float(abs(data['degradation']-DF.sum(-1)).max()))
    total,prod,loss = F.sum(-1),PF.sum(-1),DF.sum(-1)
    scale = np.maximum.reduce([np.full(prod.shape,n*F0),abs(prod),abs(loss)])
    check(label+'/global_ligand_budget',float(abs((total-n*F0-prod+loss)/scale).max()),limits['relative_ligand_budget'])
    for name in ['gene_production','gene_degradation','cell_ligand_production','cell_ligand_degradation']:
        check(label+'/positive/'+name,max(0.,float(-data[name].min())))
        check(label+'/monotone/'+name,max(0.,float(-np.diff(data[name],axis=1).min())))
    if context in ['autocrine','common']:
        check(label+'/zero_exchange',float(abs(T).max()))
    if context == 'shared':
        check(label+'/shared_ligand',float(np.ptp(F,axis=-1).max()),limits['shared_spread'])
    check(label+'/noiseoff_gene_noise',float(abs(Ng[:,:,1]).max()))
    check(label+'/noiseoff_projection',float(abs(Cg[:,:,1]).max()))
    check(label+'/noiseoff_root',float(abs((x[:,:,1]-x0)/B).max()),limits['noiseoff_root_motion'])
    check(label+'/noiseoff_cell_spread',float(np.ptp(x[:,:,1],axis=-2).max()),limits['shared_spread'])
    check(label+'/noiseoff_preparation_spread',float(np.ptp(x[:,:,1],axis=2).max()),limits['shared_spread'])
    for j,t in enumerate(times[1:],1):
        on = t <= cfg['noise_stop']
        check(label+f'/noise_clock/{j}',not np.array_equal(data['sample_noise_on'][:,j],np.full(2,on)))
        for ri in range(2):
            for condition in range(2):
                oldx,oldF = data['sample_old_state'][ri,j,condition],data['sample_old_ligand'][ri,j,condition]
                expected = formation_step(cfg,oldx,oldF,dt[ri],data['sample_last_xi'][ri,j],on and condition == 0,context)
                check(label+f'/update/{ri}/{j}/{condition}/x',float(abs(expected['x']-x[ri,j,condition]).max()),limits['independent_sample_update'])
                check(label+f'/update/{ri}/{j}/{condition}/F',float(abs(expected['F']-F[ri,j,condition]).max()),limits['independent_sample_update'])
    gaussian_receipts(cfg,data,check,label)
    for wi,t in enumerate(cfg['readout_times']):
        hi = round(t/cfg['sample_interval']); lo = round((t-cfg['readout_window'])/cfg['sample_interval'])
        expected = data['block_GN'][:,lo+1:hi+1].mean(1)
        quad = (data['integral_GN'][:,hi]-data['integral_GN'][:,lo])/cfg['readout_window']
        check(label+f'/window/{wi}/blocks',float(abs(expected-data['window_GN'][:,wi]).max()),limits['window_reconstruction'])
        check(label+f'/window/{wi}/quad',float(abs(quad-data['window_GN'][:,wi]).max()),limits['window_reconstruction'])
        for field,source in [('old_state','sample_old_state'),('old_ligand','sample_old_ligand'),('last_xi','sample_last_xi'),('last_noise_on','sample_noise_on')]:
            check(label+f'/aliases/{wi}/'+field,not np.array_equal(data[field][:,wi],data[source][:,hi]))
        check(label+f'/aliases/{wi}/bridge',not np.array_equal(data['last_bridge'][wi],data['sample_last_bridge'][hi]))
    steps = np.rint(cfg['duration']/dt).astype(int)
    check(label+'/steps',not np.array_equal(data['steps'],steps))
    check(label+'/cell_steps',not np.array_equal(data['cell_steps'],n*steps))
    check(label+'/cell_time',not np.array_equal(data['cell_time'],np.full(2,n*cfg['duration'])))
    for name,field in [('final_state','state'),('final_ligand','ligand'),('final_production','production'),('final_degradation','degradation')]:
        check(label+'/'+name,not np.array_equal(data[name],data[field][:,-1]))
    observations = formation_observations(cfg,data)
    frac = observations['counts']/n
    check(label+'/paired_band_fractions',float(abs(frac[0].mean(2)-frac[1].mean(2)).max()),limits['fine_coarse_band_fraction'])
    check(label+'/paired_mean_GN',float(abs(observations['normalized_means'][0]-observations['normalized_means'][1]).max()),limits['fine_coarse_mean_GN'])
    check(label+'/paired_retention',float(abs(observations['retained'][0].mean(-1)-observations['retained'][1].mean(-1)).max()),limits['retained_fraction_step_difference'])
    decisions = observations['retained'].sum(-1) >= 6
    check(label+'/paired_decision',int(np.count_nonzero(decisions[0] != decisions[1])),limits['condition_decision_disagreements'])
    for ri in range(2):
        check(label+f'/projection_hits/{ri}',float((data['hits'][ri]/(n*steps[ri])).max()),limits['projection_hit_fraction'])
        check(label+f'/projection_rate/{ri}',float((data['correction'][ri]/(B*n*cfg['duration'])).max()),limits['normalized_projection_rate'])
    return dict(observations=observations,gene_budget=gb,ligand_budget=fb)


def compartment_geometry(V,diffusivity):
    V = np.asarray(V); n = len(V)
    widths = V.copy(); distances = np.array([(V[i]+V[(i+1)%n])/2 for i in range(n)])
    g = diffusivity/distances; K = np.zeros((n,n))
    for i in range(n):
        j = (i+1)%n
        K[i,i] += g[i]; K[j,j] += g[i]
        K[i,j] -= g[i]; K[j,i] -= g[i]
    L = -K/V[:,None]
    return dict(order=np.arange(n),K=K,laplacian=L,widths=widths,
                centers=np.cumsum(V)-V/2,face_distances=distances,
                edge_conductances=g,length=float(V.sum()),area=1.,
                transport_eigenvalues=-np.linalg.eigvalsh(K/np.sqrt(V[:,None]*V[None,:]))[::-1])


def block_rates(cfg,y,V,S,context='local'):
    y,V = np.asarray(y),np.asarray(V); n = len(V); shape = y.shape[:-1]
    x = y[...,:4*n].reshape(shape+(n,4)); F = y[...,4*n:5*n]
    prod,loss = regulator_fluxes(cfg,x,S)
    q = ligand_source(cfg,x[...,1]); decay = cfg['ligand_parameters']['kdf']*F
    if context == 'shared': exchange = V*((q*V).sum(-1,keepdims=True)/V.sum()-q)
    elif context == 'local': exchange = -F@compartment_geometry(V,cfg['diffusivity'])['K'].T
    else: raise ValueError('Unknown endogenous physical context')
    return np.concatenate([(prod-loss).reshape(shape+(4*n,)),q-decay+exchange/V,
        x[...,:2].reshape(shape+(2*n,)),(prod[...,:3]*V[:,None]).reshape(shape+(3*n,)),
        (loss[...,:3]*V[:,None]).reshape(shape+(3*n,)),q*V,decay*V,exchange],axis=-1)


def causal_signal(cfg,donor,V,mode):
    V = np.asarray(V); n = len(V); F = np.asarray(donor)[...,4*n:5*n]
    if mode == 'local_mean_replay': return np.broadcast_to((F*V).sum(-1,keepdims=True)/V.sum(),F.shape)
    if mode == 'local_floor_replay': return np.maximum(F,cfg['signal_floor'])
    if mode in ['local_replay','shared_replay']: return F.copy()
    raise ValueError('Unknown causal reception mode')


def paired_rates(cfg,y,V,mode):
    n = len(V); y = np.asarray(y); donor,receiver = y[...,:16*n],y[...,16*n:]
    return np.concatenate([block_rates(cfg,donor,V,donor[...,4*n:5*n],
        'shared' if mode == 'shared_replay' else 'local'),
        block_rates(cfg,receiver,V,causal_signal(cfg,donor,V,mode),'local')],axis=-1)


def paired_physical_jacobian(cfg,joined,V,mode,epsilon=1e-6):
    """Central FD except for branch-preserving second-order floor probes.

    At equality the registered analytic convention uses the inactive (left)
    branch. These one-sided probes do not pretend the kink has a derivative.
    """
    n = len(V); joined = np.asarray(joined)
    scales = np.r_[np.tile(bounds(cfg['parameters']),n),np.full(n,cfg['common_signal'])]
    physical_scale = np.tile(scales,2)
    indices = np.r_[np.arange(5*n),16*n+np.arange(5*n)]
    eye = np.zeros((10*n,len(joined)))
    eye[np.arange(10*n),indices] = epsilon*physical_scale
    plus = paired_rates(cfg,joined+eye,V,mode)[:,indices]
    minus = paired_rates(cfg,joined-eye,V,mode)[:,indices]
    finite = ((plus-minus)/(2*epsilon*physical_scale[:,None])).T
    notes = []
    if mode == 'local_floor_replay':
        base = paired_rates(cfg,joined,V,mode)[indices]
        for i in range(n):
            column = 4*n+i; value = joined[column]; step = epsilon*physical_scale[column]
            distance = abs(value-cfg['signal_floor'])
            if distance <= step:
                side = 1. if value > cfg['signal_floor'] else -1.
                first = paired_rates(cfg,joined+side*eye[column],V,mode)[indices]
                second = paired_rates(cfg,joined+2*side*eye[column],V,mode)[indices]
                finite[:,column] = (-3*base+4*first-second)/(2*side*step)
                notes.append(dict(donor_cell=i,input=float(value),threshold=cfg['signal_floor'],
                                  distance=float(distance),step=float(step),
                                  side='right' if side > 0 else 'left',order=2,
                                  inactive_at_equality=bool(value == cfg['signal_floor'])))
    return finite,notes


def balances(y,V,G0,F0):
    y,V = np.asarray(y),np.asarray(V); n = len(V); shape = y.shape[:-1]
    x = y[...,:4*n].reshape(shape+(n,4)); F = y[...,4*n:5*n]
    P,D = [y[...,a*n:b*n].reshape(shape+(n,3)) for a,b in [(7,10),(10,13)]]
    PF,DF,T = [y[...,a*n:b*n] for a,b in [(13,14),(14,15),(15,16)]]
    gs = np.maximum.reduce([np.broadcast_to(G0,P.shape),abs(P),abs(D),np.full(P.shape,1e-300)])
    fs = np.maximum.reduce([np.broadcast_to(F0,PF.shape),abs(PF),abs(DF),abs(T),np.full(PF.shape,1e-300)])
    return (V[:,None]*x[...,:3]-G0-P+D)/gs,(V*F-F0-PF+DF-T)/fs


def physical_upper(cfg,y,V):
    n = len(V); x = np.asarray(y)[:4*n].reshape(n,4)
    upper = np.maximum(x,bounds(cfg['parameters'])); upper[:,3] = 1.
    Fmax = max(float(np.asarray(y)[4*n:5*n].max()),
               float(ligand_source(cfg,upper[:,1]).max()/cfg['ligand_parameters']['kdf']))
    return np.r_[upper.ravel(),np.full(n,Fmax)]


def causal_tasks(cfg):
    return [dict(source_clock=ci,pi=pi,context=mode,count='undivided',solver=solver,
                 key=f'c{ci}-{pi:02d}-{mode}-undivided-{solver}')
            for ci in range(2) for pi in range(cfg['populations'])
            for mode in cfg['mechanism_modes'] for solver in cfg['solvers']]


class CheckBook:
    """Evaluate all assertions; store aggregate maxima plus exact failures."""
    def __init__(self):
        self.groups = {}; self.failures = []; self.performed = 0

    def __call__(self,name,value,limit=0.):
        value,limit = float(value),float(limit)
        passed = bool(np.isfinite(value) and value <= limit)
        self.performed += 1
        group = re.sub(r'c[01]-\d{2}-','c*-*-',name)
        group = re.sub(r'(?<=phase)\d+','*',group)
        group = re.sub(r'(?<=boundary)\d+','*',group)
        group = re.sub(r'/\d+(?=/|$)','/*',group)
        key = (group,limit)
        if key not in self.groups:
            self.groups[key] = dict(name=group,value=value,limit=limit,passed=passed,
                                    performed_count=0,worst_location=name)
        row = self.groups[key]; row['performed_count'] += 1
        row['passed'] = row['passed'] and passed
        if not np.isfinite(value) or value > row['value']:
            row['value'],row['worst_location'] = value,name
        if not passed:
            self.failures.append(dict(name=name,value=value,limit=limit,passed=False))

    def receipt(self):
        return dict(checks=list(self.groups.values()),check_count=self.performed,
                    failed_checks=self.failures,passed=not self.failures)


def audit_causal_case(cfg,initial,task,data,check,limits,parent_root=None):
    """Audit both populations, every sample, accepted state and identity event."""
    key = task['key']; label = 'causal/'+key; n = cfg['cells']; ci,pi = task['source_clock'],task['pi']
    V = np.asarray(initial['capacities']); x = initial['x'][ci,pi]; F = initial['F'][ci,pi]
    expected_y = np.r_[x.ravel(),F,np.zeros(11*n)]; G0,F0 = V[:,None]*x[:,:3],V*F
    mode = task['context']; context = 'shared' if mode == 'shared_replay' else 'local'
    check(label+'/source/x',not np.array_equal(data['source_GNRE'],x))
    check(label+'/source/F',not np.array_equal(data['source_F'],F))
    check(label+'/source/V',not np.array_equal(data['source_capacities'],V))
    check(label+'/mode',str(data['mode']) != mode)
    check(label+'/donor_context',str(data['donor_context']) != context)
    check(label+'/readout_times',not np.array_equal(data['readout_times'],cfg['readout_times']))
    meta = dict(capacities=V,ancestor=np.arange(n),path=np.full(n,'',dtype='U2'),
                parent_index=np.full(n,-1,int),generation=np.zeros(n,int),GNR_origin=G0,F_origin=F0)
    previous = {'':expected_y.copy(),'donor_':expected_y.copy()}; parts = []; nonsmooth_probes = []
    scales = np.r_[np.tile(bounds(cfg['parameters']),n),np.full(n,cfg['common_signal'])]
    parent = None
    if parent_root is not None:
        pkey = f'c{ci}-{pi:02d}-{context}-undivided-{task["solver"]}'
        with np.load(Path(parent_root)/'cases'/(pkey+'.npz'),allow_pickle=False) as f: parent = dict(f)
    for phase,(start,end) in enumerate(zip(cfg['segments'][:-1],cfg['segments'][1:])):
        pre = f'phase{phase}_'; donor = data['donor_'+pre+'state']; receiver = data[pre+'state']
        times = np.arange(round(start/cfg['sample_interval']),round(end/cfg['sample_interval'])+1)*cfg['sample_interval']
        expected_S = causal_signal(cfg,donor,V,mode)
        for prefix,values,signal,which in [('',receiver,expected_S,'local'),('donor_',donor,donor[:,4*n:5*n],context)]:
            p = prefix+pre; at = label+'/'+p
            internal,it = data[p+'internal_state'],data[p+'internal_times']
            check(at+'times',not np.array_equal(data[p+'times'],times))
            check(at+'shape',values.shape != (len(times),16*n) or internal.shape != (len(it),16*n))
            check(at+'clock',not(np.isfinite(it).all() and it[0] == start and it[-1] == end and (np.diff(it)>0).all()))
            for field in ['state','internal_state','rhs','signal','flow','transport_rate','physical_upper']:
                check(at+'finite/'+field,not np.isfinite(data[p+field]).all())
            for field,value in meta.items(): check(at+'meta/'+field,not np.array_equal(data[p+field],value))
            for field,value in [('initial',data[p+'initial']),('sampled',values[0]),('accepted',internal[0])]:
                check(at+'source/'+field,not np.array_equal(value,previous[prefix]))
            check(at+'endpoint',not np.array_equal(values[-1],internal[-1]))
            check(at+'signal',float(abs(data[p+'signal']-signal).max()),limits['independent_rhs'])
            expected = block_rates(cfg,values,V,signal,which)
            check(at+'rhs',float(abs(data[p+'rhs']-expected).max()),limits['independent_rhs'])
            flow = expected[:,15*n:16*n]/V
            check(at+'flow',float(abs(data[p+'flow']-flow).max()),limits['independent_rhs'])
            check(at+'transport_rate',float(abs(data[p+'transport_rate']-flow*V).max()),limits['independent_rhs'])
            check(at+'instantaneous_conservation',float(abs((flow*V).sum(-1)).max()),limits['transport_conservation'])
            upper = physical_upper(cfg,values[0],V)
            check(at+'upper',float(abs(data[p+'physical_upper']-upper).max()),1e-12)
            for descriptor,z in [('sampled',values),('accepted',internal)]:
                check(at+descriptor+'/physical',max(0.,float(-(z[:,:5*n]/upper).min()),float((z[:,:5*n]/upper-1).max())),limits['physical_box'])
                gb,fb = balances(z,V,G0,F0)
                check(at+descriptor+'/gene_budget',float(abs(gb).max()),limits['relative_gene_budget'])
                check(at+descriptor+'/ligand_budget',float(abs(fb).max()),limits['relative_ligand_budget'])
                check(at+descriptor+'/signed_exchange_sum',float(abs(z[:,15*n:16*n].sum(-1)).max()),limits['transport_conservation'])
                check(at+descriptor+'/nonnegative_counters',max(0.,float(-z[:,5*n:15*n].min())),limits['physical_box'])
                check(at+descriptor+'/monotone_counters',max(0.,float(-np.diff(z[:,5*n:15*n],axis=0).min())),limits['physical_box'])
                if all(field in initial for field in ['initial_total','production','degradation']):
                    Q0 = initial['initial_total'][pi]
                    Ptotal = initial['production'][ci,pi]+z[:,13*n:14*n].sum(-1)
                    Dtotal = initial['degradation'][ci,pi]+z[:,14*n:15*n].sum(-1)
                    scale = np.maximum.reduce([np.full(len(z),Q0),abs(Ptotal),abs(Dtotal)])
                    error = abs((z[:,4*n:5*n]@V-Q0-Ptotal+Dtotal)/scale).max()
                    check(at+descriptor+'/formation_plus_continuation_ligand',float(error),limits['relative_ligand_budget'])
            geo = compartment_geometry(V,cfg['diffusivity'] if which == 'local' else 0.)
            geo['kind'] = 'ring' if which == 'local' else 'shared_pool'
            for field,value in geo.items():
                actual = data[p+'geometry_'+field]
                if field == 'kind': check(at+'geometry/'+field,str(actual) != value)
                else: check(at+'geometry/'+field,float(abs(actual-value).max()),limits['transport_spectrum'])
            if prefix == 'donor_' and context == 'shared':
                check(at+'shared_spread',float(np.ptp(values[:,4*n:5*n],axis=-1).max()),limits['shared_spread'])
            if phase:
                b = prefix+f'boundary{phase-1}_'
                check(label+'/'+b+'time',abs(float(data[b+'time'])-start))
                check(label+'/'+b+'kind',str(data[b+'kind']) != 'identity')
                for side in ['before','after']:
                    check(label+'/'+b+side,not np.array_equal(data[b+'state_'+side],previous[prefix]))
                    for field,value in meta.items(): check(label+'/'+b+field+'/'+side,not np.array_equal(data[b+field+'_'+side],value))
                    s = (causal_signal(cfg,previous['donor_'],V,mode) if prefix == '' else previous['donor_'][4*n:5*n])
                    check(label+'/'+b+'signal/'+side,float(abs(data[b+'signal_'+side]-s).max()),limits['independent_rhs'])
                    f = block_rates(cfg,previous[prefix],V,s,which)[15*n:16*n]/V
                    check(label+'/'+b+'flow/'+side,float(abs(data[b+'flow_'+side]-f).max()),limits['independent_rhs'])
            previous[prefix] = values[-1].copy()
            if parent is not None and prefix == 'donor_':
                check(at+'parent_reference',float(abs((values[:,:5*n]-parent[pre+'state'][:,:5*n])/scales).max()),limits['reference_replay'])
        if mode in ['local_replay','shared_replay']:
            check(label+'/'+pre+'replay_GNRE',float(abs((receiver[:,:4*n]-donor[:,:4*n])/scales[:4*n]).max()),limits['reference_replay'])
            if mode == 'local_replay':
                check(label+'/'+pre+'replay_F',float(abs(receiver[:,4*n:5*n]-donor[:,4*n:5*n]).max()),limits['reference_replay'])
        present = ci == 0 and pi == 0
        for prefix in ['', 'donor_']:
            check(label+'/'+prefix+pre+'jacobian_flag',bool(data[prefix+pre+'jacobian_probe_present']) != present)
        if present:
            joined = np.r_[donor[0],receiver[0]]
            finite,notes = paired_physical_jacobian(cfg,joined,V,mode)
            nonsmooth_probes.extend(dict(case=key,phase=phase,**note) for note in notes)
            check(label+'/'+pre+'paired_jacobian',float(abs(data[pre+'paired_physical_jacobian']-finite).max()),limits['independent_jacobian'])
        parts.append(dict(times=times,receiver=receiver,donor=donor,signal=expected_S))
    readouts = []
    for wi,t in enumerate(cfg['readout_times']):
        phase = int(np.searchsorted(cfg['segments'][1:],t,side='left')); part = parts[phase]
        hi = round((t-part['times'][0])/cfg['sample_interval']); lo = round((t-cfg['readout_window']-part['times'][0])/cfg['sample_interval'])
        row = {}
        for prefix,name in [('', 'receiver'),('donor_','donor')]:
            values = part[name]; p = prefix+f'w{wi}_'; S = part['signal'][hi] if prefix == '' else values[hi,4*n:5*n]
            GN = ((values[hi,5*n:7*n]-values[lo,5*n:7*n])/cfg['readout_window']).reshape(n,2)
            check(label+'/'+p+'time',abs(float(data[p+'time'])-t))
            check(label+'/'+p+'phase',int(data[p+'phase_index']) != phase)
            check(label+'/'+p+'window',float(abs(data[p+'GN']-GN).max()),limits['independent_window'])
            for field,value in [('GNRE',values[hi,:4*n].reshape(n,4)),('F',values[hi,4*n:5*n]),('state',values[hi]),('signal',S)]:
                check(label+'/'+p+field,float(abs(data[p+field]-value).max()),limits['independent_rhs'])
            for field,value in meta.items(): check(label+'/'+p+'meta/'+field,not np.array_equal(data[p+field],value))
            row[name] = dict(GN=GN,GNRE=values[hi,:4*n].reshape(n,4),F=values[hi,4*n:5*n],signal=S,state=values[hi].copy())
            if parent is not None and prefix == 'donor_':
                check(label+'/'+p+'parent_window',float(abs((GN-parent[f'w{wi}_GN'])/bounds(cfg['parameters'])[:2]).max()),limits['parent_window'])
        readouts.append(row)
    return dict(task=task,readouts=readouts,final_receiver=previous[''],final_donor=previous['donor_'],
                phase4_initial_receiver=parts[4]['receiver'][0].copy(),nonsmooth_probes=nonsmooth_probes)


def effect_row(a,b):
    """Registered paired preparation-level binary effect, with explicit n."""
    a,b = np.asarray(a,bool),np.asarray(b,bool)
    if a.shape != b.shape or a.ndim != 1 or len(a) < 2:
        raise ValueError('At least two matched preparation flags are required')
    delta = a.astype(float)-b
    mean = float(delta.mean()); se = float(delta.std(ddof=1)/np.sqrt(len(delta)))
    resolved = bool(abs(mean) >= .25 and abs(mean) > 2*se)
    return dict(intervention_ids=np.flatnonzero(a).tolist(),reference_ids=np.flatnonzero(b).tolist(),
                gained_ids=np.flatnonzero(a & ~b).tolist(),lost_ids=np.flatnonzero(~a & b).tolist(),
                paired_mean=mean,paired_SE=se,resolved=resolved,direction=int(np.sign(mean)),
                decision=int(np.sign(mean)) if resolved else 0)


def causal_observations(cfg,initial,collected):
    n,P = cfg['cells'],cfg['populations']; solvers = list(cfg['solvers']); modes = cfg['mechanism_modes']
    B = bounds(cfg['parameters']); records = {}; rows = []
    flags = np.zeros((2,len(solvers),len(modes),P),bool)
    for ci in range(2):
      for si,solver in enumerate(solvers):
       for pi in range(P):
        stable = initial['stable_codes'][ci,pi]; source_codes = initial['source_codes'][ci,-1,pi]
        eligible = np.isin(stable,[0,1]); marker = (stable == 0).astype(int)
        source_gate = bool(initial['formation_opposing'][ci,pi] and (stable == 0).sum() >= 2 and (stable == 1).sum() >= 2)
        get = lambda mode: collected[f'c{ci}-{pi:02d}-{mode}-undivided-{solver}']
        local_codes = np.stack([bands(r['receiver']['GN'],B) for r in get('local_replay')['readouts']])
        native = eligible & (local_codes[1:] == stable).all(0)
        for mi,mode in enumerate(modes):
            case = get(mode); code = np.stack([bands(r['receiver']['GN'],B) for r in case['readouts']])
            retain = eligible & (code[1:] == stable).all(0)
            late = eligible & (code[2:] == stable).all(0); final = eligible & (code[-1] == stable)
            end = case['final_receiver']; Pgene = end[7*n:10*n].reshape(n,3)
            origin = initial['capacities'][:,None]*initial['x'][ci,pi,:,:3]
            ratio = Pgene[np.arange(n),marker]/origin[np.arange(n),marker]
            start = case['phase4_initial_receiver']; birthx = start[:4*n].reshape(n,4)
            actual = (Pgene-start[7*n:10*n].reshape(n,3))[np.arange(n),marker]/(initial['capacities']*birthx[np.arange(n),marker])
            regen = retain & (ratio >= cfg['limits']['new_production_ratio'])
            transition = np.zeros((4,4),int)
            np.add.at(transition,(source_codes,code[-1]),1)
            key = case['task']['key']
            records[key] = dict(source_clock=ci,preparation=pi,solver=solver,context=mode,count='undivided',
                stable_codes=stable,source_codes=source_codes,eligible=eligible,bands_by_window=code,
                band_retention=retain,late_profile=late,final_profile=final,regenerated_retention=regen,
                native_retention=native,retained_rescue=eligible & ~native & retain,
                late_rescue=eligible & ~native & late,
                marker_production_ratio=[float(ratio[a]) if eligible[a] else None for a in range(n)],
                actual_last75_production_ratio=[float(actual[a]) if eligible[a] else None for a in range(n)],
                endpoint_transition_matrix=transition,
                all_cell_band_counts=np.stack([[(row == k).sum() for k in range(4)] for row in code]),
                source_formation_gate=source_gate,preparation_qualified=bool(source_gate and regen[eligible].all()))
            flags[ci,si,mi,pi] = records[key]['preparation_qualified']
       for mode in modes:
        group = [records[f'c{ci}-{pi:02d}-{mode}-undivided-{solver}'] for pi in range(P)]
        row = dict(source_clock=ci,solver=solver,context=mode,count='undivided',all_preparations=P,
                   all_source_cells=P*n,preparation_qualified=sum(r['preparation_qualified'] for r in group))
        for code,label in [(0,'N'),(1,'G')]:
            row[label+'_stable_origins'] = sum(int((r['stable_codes'] == code).sum()) for r in group)
            for field in ['band_retention','late_profile','final_profile','regenerated_retention','native_retention','retained_rescue','late_rescue']:
                row[label+'_'+field] = sum(int(r[field][r['stable_codes'] == code].sum()) for r in group)
        row['endpoint_transition_matrix'] = sum((r['endpoint_transition_matrix'] for r in group),np.zeros((4,4),int))
        rows.append(row)
    robust = [dict(context=mode,all_preparations=P,
                   both_source_and_solver_count=int(flags[:,:,mi].all((0,1)).sum()),
                   both_source_and_solver_ids=np.flatnonzero(flags[:,:,mi].all((0,1))).tolist())
              for mi,mode in enumerate(modes)]
    solver_disagreements = []; source_disagreements = []
    for ci in range(2):
      for pi in range(P):
       for mode in modes:
        pair = [records[f'c{ci}-{pi:02d}-{mode}-undivided-{solver}'] for solver in solvers]
        for field in ['bands_by_window','band_retention','late_profile','regenerated_retention']:
            if not np.array_equal(pair[0][field],pair[1][field]):
                solver_disagreements.append(dict(source_clock=ci,preparation=pi,context=mode,field=field))
    for solver in solvers:
      for pi in range(P):
       for mode in modes:
        pair = [records[f'c{ci}-{pi:02d}-{mode}-undivided-{solver}'] for ci in range(2)]
        for field in ['stable_codes','bands_by_window','band_retention','late_profile','regenerated_retention']:
            if not np.array_equal(pair[0][field],pair[1][field]):
                source_disagreements.append(dict(solver=solver,preparation=pi,context=mode,field=field))
    effects = []; robust_effects = []; effect_mismatches = []
    for mode in ['local_mean_replay','local_floor_replay']:
        group = []; contrast = mode+'-local_replay'
        for ci in range(2):
          for si,solver in enumerate(solvers):
            row = dict(contrast=contrast,source_clock=ci,solver=solver,all_preparations=P,
                       **effect_row(flags[ci,si,modes.index(mode)],flags[ci,si,modes.index('local_replay')]))
            effects.append(row); group.append(row)
        agrees = len({(g['direction'],g['decision']) for g in group}) == 1
        if not agrees: effect_mismatches.append(contrast)
        robust_effects.append(dict(contrast=contrast,all_preparations=P,source_solver_agreement=agrees,
                                  resolved=agrees and all(g['resolved'] for g in group),
                                  direction=group[0]['direction'] if agrees else None))
    return dict(records=records,rows=rows,robust_rows=robust,
        solver_decision_disagreements=len(solver_disagreements),solver_mismatches=solver_disagreements,
        source_decision_disagreements=len(source_disagreements),source_mismatches=source_disagreements,
        paired_contrasts=effects,robust_paired_contrasts=robust_effects,
        paired_effect_decision_disagreements=len(effect_mismatches),paired_effect_mismatches=effect_mismatches)


def load_npz(path):
    with np.load(path,allow_pickle=False) as f: return dict(f)


def flat_config(cfg,stage):
    return dict(cfg[stage],**{k:cfg[k] for k in ['parameters','ligand_parameters','initial_cell','common_signal']},
                limits=cfg[stage+'_limits'],formation_limits=cfg['formation_limits'],references=cfg['references'])


def check_reported_gates(check,label,rows):
    check(label+'/nonempty',not bool(rows))
    for i,row in enumerate(rows):
        expected = bool(np.isfinite(row['value']) and np.isfinite(row['limit']) and row['value'] <= row['limit'])
        check(label+f'/{i}/truth',bool(row['passed']) != expected)


def reference_qualified(label,result,audit,verification):
    """Accept the explicitly pinned older state-map receipt schema only.

    Its historical audit has ``passed`` rather than ``qualified``. This is not
    a fallback for new studies: all other labels require their current field.
    Missing mandatory fields deliberately raise instead of silently passing.
    """
    if label == 'state_map':
        return all(value is True for value in [result['complete'],result['numerical_pass'],audit['passed'],
            verification['passed'],verification['scientific_replay_exact'],verification['live_and_snapshot_hashes_match']])
    return all(value is True for value in [result['complete'],result['numerical_pass'],audit['qualified'],verification['passed']])


def check_shared_anchor(cfg,actual,parent,check,limits):
    B = bounds(cfg['parameters'])
    for field in ['times','ids','dt','conditions','capacities','initial_total','last_xi','last_bridge','last_noise_on']:
        check('formation/shared_anchor/exact/'+field,not np.array_equal(actual[field],parent[field]))
    for field in ['state','old_state','final_state']:
        check('formation/shared_anchor/'+field,float(abs((actual[field]-parent[field])/B).max()),limits['shared_anchor_state'])
    for field in ['window_GN','block_GN','integral_GN']:
        scale = B[:2]*(max(1.,cfg['duration']) if field == 'integral_GN' else 1.)
        check('formation/shared_anchor/'+field,float(abs((actual[field]-parent[field])/scale).max()),limits['shared_anchor_window'])
    for field in ['ligand','old_ligand','final_ligand']:
        check('formation/shared_anchor/'+field,float(abs(actual[field]-parent[field]).max()),limits['shared_anchor_state'])
    for field in ['production','degradation','final_production','final_degradation']:
        scale = np.maximum(abs(parent[field]),cfg['cells']*cfg['initial_ligand'])
        check('formation/shared_anchor/'+field,float(abs((actual[field]-parent[field])/scale).max()),limits['shared_anchor_counter'])
    a,b = formation_observations(cfg,actual),formation_observations(cfg,parent)
    for field in ['codes','retained']:
        check('formation/shared_anchor/'+field,int(np.count_nonzero(a[field] != b[field])))


def homogeneous_rates(cfg,y,context):
    y = np.asarray(y); S = cfg['common_signal'] if context == 'common' else y[...,4]
    prod,loss = regulator_fluxes(cfg,y[...,:4],S)
    q = ligand_source(cfg,y[...,1]); decay = cfg['ligand_parameters']['kdf']*y[...,4]
    return np.concatenate([prod-loss,(q-decay)[...,None],y[...,:2],
                           (cfg['cells']*q)[...,None],(cfg['cells']*decay)[...,None]],axis=-1)


def audit_homogeneous(cfg,data,refs,context,check,limits):
    B = bounds(cfg['parameters']); times = data['times']; S = len(times)
    scales = np.r_[B,max(cfg['initial_ligand'],1e-12),B[:2]*max(cfg['duration'],1.),
                   np.full(2,max(cfg['cells']*cfg['initial_ligand']*cfg['duration'],1.))]
    for solver,ref in refs.items():
        label = 'formation/reference/'+context+'/'+solver
        check(label+'/times',not np.array_equal(ref['times'],times))
        check(label+'/shape',ref['state'].shape != (S,9))
        check(label+'/method',str(ref['method']) != solver)
        check(label+'/context',str(ref['context']) != context)
        check(label+'/origin',float(abs(ref['initial_total']-cfg['cells']*cfg['initial_ligand'])))
        y = ref['state']; check(label+'/finite',not np.isfinite(y).all())
        check(label+'/initial',not np.array_equal(y[0],np.r_[cfg['initial_cell'],cfg['initial_ligand'],np.zeros(4)]))
        check(label+'/physical',max(0.,float(-y[:,:5].min()),float((y[:,3]-1).max())))
        budget = y[:,4]*cfg['cells']-cfg['cells']*cfg['initial_ligand']-y[:,7]+y[:,8]
        den = np.maximum.reduce([np.full(S,cfg['cells']*cfg['initial_ligand']),abs(y[:,7]),abs(y[:,8])])
        check(label+'/ligand_budget',float(abs(budget/den).max()),limits['relative_ligand_budget'])
        probe = np.unique([0,S//2,S-1])
        check(label+'/probe_times',not np.array_equal(ref['probe_times'],times[probe]))
        check(label+'/probe_states',not np.array_equal(ref['probe_states'],y[probe]))
        expected = homogeneous_rates(cfg,ref['probe_states'],context)
        check(label+'/rhs',float(abs(ref['probe_rhs']-expected).max()),limits['independent_rhs'])
        eps = 1e-6
        for qi,row in enumerate(ref['probe_states']):
            eye = np.diag(scales)*eps
            finite = ((homogeneous_rates(cfg,row+eye,context)-homogeneous_rates(cfg,row-eye,context))/(2*eps*scales[:,None])).T
            check(label+f'/jacobian/{qi}',float(abs(ref['probe_jacobian'][qi]-finite).max()),limits['independent_jacobian'])
        for ri in range(2):
            check(label+f'/EM_state/{ri}',float(abs((data['state'][ri,:,1]-y[:,None,None,:4])/B).max()),limits['deterministic_reference'])
            for field,index in [('ligand',4),('production',7),('degradation',8)]:
                target = y[:,None,None,index] if field == 'ligand' else y[:,None,index]
                check(label+f'/EM_{field}/{ri}',float(abs(data[field][ri,:,1]-target).max()),limits['deterministic_reference'])
            for wi,t in enumerate(cfg['readout_times']):
                hi = round(t/cfg['sample_interval']); lo = round((t-cfg['readout_window'])/cfg['sample_interval'])
                W = (y[hi,5:7]-y[lo,5:7])/cfg['readout_window']
                check(label+f'/EM_window/{ri}/{wi}',float(abs((data['window_GN'][ri,wi,1]-W)/B[:2]).max()),limits['deterministic_reference'])
    check('formation/reference/'+context+'/solver',float(abs((refs['BDF']['state']-refs['Radau']['state'])/scales).max()),limits['deterministic_solver'])


def audit_formation_stage(protocol,root,check):
    cfg = flat_config(protocol,'formation'); root = Path(root); stage = root/'formation'
    result = json.loads((stage/'result.json').read_text()); limits = protocol['formation_limits']
    parent_path = Path(protocol['references']['fresh']['root'])/'formation.npz'
    parent = load_npz(parent_path); obs = {}; audit_info = {}
    records = result['batches']; expected_tasks = {(c,bi) for c in cfg['contexts'] for bi in range(len(cfg['batches']))}
    check('formation/batch_records/coverage',len(records) != len(expected_tasks) or {(r['context'],r['batch']) for r in records} != expected_tasks)
    for row in records:
        name = f'{row["context"]}-batch-{row["batch"]}.npz'
        check('formation/batch_record/'+name+'/hash',sha(stage/name) != row['sha256'])
    for context in cfg['contexts']:
        actual = load_npz(stage/(context+'.npz'))
        audit_info[context] = audit_formation(cfg,actual,context,check,limits)
        # Reconstruct the merged arrays from each immutable registered batch.
        axes = {'state':3,'ligand':3,'window_GN':3,'block_GN':3,'integral_GN':3,
                'sample_old_state':3,'sample_old_ligand':3,'sample_last_xi':2,'sample_last_bridge':1,
                'gene_production':3,'gene_degradation':3,'gene_noise':3,'gene_projection':3,
                'cell_ligand_production':3,'cell_ligand_degradation':3,'cell_transport':3,
                'production':3,'degradation':3,'old_state':3,'old_ligand':3,'last_xi':2,'last_bridge':1,
                'hits':2,'upper_hits':2,'correction':2,'initial_total':1,'final_state':2,'final_ligand':2,
                'final_production':2,'final_degradation':2,'ids':0}
        batches = [load_npz(stage/f'{context}-batch-{bi}.npz') for bi in range(len(cfg['batches']))]
        for field in actual:
            if field in axes: expected = np.concatenate([b[field] for b in batches],axis=axes[field])
            elif field.startswith('max_'): expected = np.maximum.reduce([b[field] for b in batches])
            elif field == 'all_physical': expected = np.logical_and.reduce([b[field] for b in batches])
            else:
                expected = batches[0][field]
                check('formation/merge/'+context+'/'+field+'/batch_agreement',any(not np.array_equal(b[field],expected) for b in batches[1:]))
            check('formation/merge/'+context+'/'+field,not np.array_equal(actual[field],expected))
        if context == 'shared':
            check_shared_anchor(cfg,actual,parent,check,limits)
            scientific = parent
        else: scientific = actual
        obs[context] = formation_readouts(cfg,scientific)
        exists = 'observations' in result and context in result['observations']
        check('formation/reported/observations/'+context+'/present',not exists)
        if exists:
            compare(check,'formation/reported/observations/'+context,result['observations'][context],clean(obs[context]),1e-10)
        refs = {}
        for solver in ['BDF','Radau']:
            name = f'reference-{context}-{solver}.npz'; refs[solver] = load_npz(stage/name)
            check('formation/reference_hash/'+name,result['reference_files'][name] != sha(stage/name))
        audit_homogeneous(cfg,scientific,refs,context,check,limits)
        del batches,actual
    paired = formation_paired(cfg,obs)
    for field,value in paired.items():
        check('formation/reported/'+field+'/present',field not in result)
        if field in result: compare(check,'formation/reported/'+field,result[field],clean(value),1e-10)
    check('formation/paired_effect_decision_disagreements',paired['paired_effect_decision_disagreements'],limits['paired_effect_decision_disagreements'])
    check('formation/reported/preparations',result['preparations'] != cfg['populations'])
    check('formation/reported/new_independent_preparations',result['new_independent_preparations'] != 0)
    check('formation/shared_scientific_source/path',result['shared_scientific_source']['path'] != str(parent_path))
    check('formation/shared_scientific_source/hash',result['shared_scientific_source']['sha256'] != sha(parent_path))
    check('formation/anchor/hash',result['anchor']['sha256'] != sha(stage/'anchor.json'))
    anchor_receipt = json.loads((stage/'anchor.json').read_text())
    check('formation/anchor/parent',anchor_receipt['parent_sha256'] != sha(parent_path))
    check('formation/anchor/recomputed',anchor_receipt['recomputed_sha256'] != sha(stage/'shared.npz'))
    check_reported_gates(check,'formation/anchor/reported',anchor_receipt['checks'])
    check('formation/anchor/truth',bool(anchor_receipt['passed']) != all(g['passed'] for g in anchor_receipt['checks']))
    check_reported_gates(check,'formation/producer_checks',result['checks'])
    check('formation/producer_numerical_truth',bool(result['numerical_pass']) != all(g['passed'] for g in result['checks']))
    check('formation/producer_pass',not result['numerical_pass'])
    check('formation/complete',not result['complete'])
    return dict(complete=result['complete'],producer_pass=result['numerical_pass'],
                robust_rows=paired['robust_rows'],prespecified_effects=paired['prespecified_effects'],
                numerical={c:{k:v for k,v in r.items() if k != 'observations'} for c,r in audit_info.items()},
                new_integrations=0,new_root_searches=0,result_sha256=sha(stage/'result.json'))


def audit_causal_stage(protocol,root,check):
    cfg = flat_config(protocol,'causal'); root = Path(root); stage = root/'causal'; limits = protocol['causal_limits']
    result = json.loads((stage/'result.json').read_text()); initial = load_npz(stage/'initial.npz')
    parent = load_npz(Path(cfg['source']['root'])/'initial.npz')
    check('causal/initial/fields',set(initial) != set(parent))
    for field,value in parent.items(): check('causal/initial/'+field,not np.array_equal(initial[field],value))
    tasks = causal_tasks(cfg); records = {r['key']:r for r in result['cases']}
    check('causal/case_files/coverage',{p.stem for p in (stage/'cases').glob('*.npz')} != {t['key'] for t in tasks})
    check('causal/case_records/coverage',len(records) != len(result['cases']) or set(records) != {t['key'] for t in tasks})
    check('causal/case_count',result['case_count'] != len(tasks))
    check('causal/segment_count',result['segment_count'] != len(tasks)*(len(cfg['segments'])-1))
    collected = {}; paired = {}; n = cfg['cells']
    scales = np.r_[np.tile(bounds(cfg['parameters']),n),np.full(n,cfg['common_signal'])]
    B = bounds(cfg['parameters'])
    for task in tasks:
        key = task['key']; row = records[key]; path = stage/'cases'/(key+'.npz')
        for field,value in task.items(): check('causal/case_record/'+key+'/'+field,row[field] != value)
        check('causal/case_record/'+key+'/success',not row['success'])
        check('causal/case_record/'+key+'/hash',row['sha256'] != sha(path))
        check('causal/case_record/'+key+'/segments',len(row['segments']) != len(cfg['segments'])-1)
        for i,segment in enumerate(row['segments']):
            check('causal/case_record/'+key+f'/segment/{i}',not(segment['success'] and segment['reached_end']))
        data = load_npz(path)
        collected[key] = audit_causal_case(cfg,initial,task,data,check,limits,parent_root=cfg['source']['root'])
        pk = (task['source_clock'],task['pi'],task['context'])
        if task['solver'] == 'BDF':
            paired[pk] = {prefix+f'phase{phase}_state':data[prefix+f'phase{phase}_state'][:,:5*n].copy()
                          for prefix in ['', 'donor_'] for phase in range(len(cfg['segments'])-1)}
            for prefix in ['', 'donor_']:
                for wi in range(len(cfg['readout_times'])):
                    paired[pk][prefix+f'w{wi}_GN'] = data[prefix+f'w{wi}_GN'].copy()
        else:
            other = paired.pop(pk)
            for prefix in ['', 'donor_']:
                for phase in range(len(cfg['segments'])-1):
                    field = prefix+f'phase{phase}_state'
                    check('causal/'+key+'/'+field+'/solver_path',float(abs((data[field][:,:5*n]-other[field])/scales).max()),limits['solver_path'])
                for wi in range(len(cfg['readout_times'])):
                    field = prefix+f'w{wi}_GN'
                    check('causal/'+key+'/'+field+'/solver_window',float(abs((data[field]-other[field])/B[:2]).max()),limits['solver_window'])
    check('causal/solver_pairs_complete',bool(paired))
    observations = causal_observations(cfg,initial,collected)
    for field,value in observations.items(): compare(check,'causal/reported/'+field,result[field],clean(value),1e-10)
    check('causal/solver_decision_disagreements',observations['solver_decision_disagreements'],limits['solver_decision_disagreements'])
    check('causal/paired_effect_decision_disagreements',observations['paired_effect_decision_disagreements'],limits['paired_effect_decision_disagreements'])
    check_reported_gates(check,'causal/producer_checks',result['numerical']['checks'])
    truthful = all(g['passed'] for g in result['numerical']['checks'])
    check('causal/producer_numerical_truth',bool(result['numerical_pass']) != truthful or bool(result['numerical']['passed']) != truthful)
    check('causal/producer_pass',not result['numerical_pass'])
    check('causal/complete',not result['complete'])
    return dict(complete=result['complete'],producer_pass=result['numerical_pass'],rows=observations['rows'],
                robust_rows=observations['robust_rows'],paired_contrasts=observations['paired_contrasts'],
                robust_paired_contrasts=observations['robust_paired_contrasts'],
                source_mismatches=observations['source_mismatches'],solver_mismatches=observations['solver_mismatches'],
                nonsmooth_probes=[note for case in collected.values() for note in case['nonsmooth_probes']],
                result_sha256=sha(stage/'result.json'),new_integrations=0,new_root_searches=0)


def provenance(protocol,root,check):
    root = Path(root); repo = Path(__file__).resolve().parents[2]
    sources = json.loads((root/'sources.json').read_text()); receipt = json.loads((root/'precheck.json').read_text())
    required = {
        'embryo/communication_formation.py','benchmarks/stage_response/communication_formation.py',
        'benchmarks/stage_response/communication_formation_readouts.py','tests/test_communication_formation.py',
        'tests/test_communication_formation_readouts.py','embryo/ligand_context_mechanism.py',
        'benchmarks/stage_response/ligand_context_mechanism.py','tests/test_ligand_context_mechanism.py',
        'tests/test_ligand_context_mechanism_runner.py',
        'benchmarks/stage_response/communication_identity_audit.py','tests/test_communication_identity_audit.py',
        'benchmarks/stage_response/communication_identity.py','benchmarks/stage_response/communication_identity_precheck.py',
        'benchmarks/stage_response/communication_identity_diagnostics.py','benchmarks/stage_response/communication_identity_plot.py',
        'tests/test_communication_identity.py','docs/communication_identity_protocol.json','docs/communication_identity.md',
        'embryo/fresh_identity_formation.py','embryo/endogenous_identity.py','embryo/identity_common_garden.py',
        'embryo/noise_formation.py','embryo/progenitor_formation.py','embryo/formation_feedback_control.py',
        'embryo/growing_local_transport.py','embryo/tristable.py','benchmarks/stage_response/source_snapshot.py',
        'docs/communication_identity_precheck.json'}
    check('provenance/sources/coverage',set(sources) != required)
    for name,pin in sources.items():
        check('provenance/current/'+name,sha(repo/name) != pin)
        check('provenance/snapshot/'+name,sha(root/'source'/name) != pin)
    check('provenance/registration',sha(root/'registration.json') != sources['docs/communication_identity_protocol.json'])
    check('provenance/precheck/frozen',sha(root/'precheck.json') != sources['docs/communication_identity_precheck.json'])
    check('provenance/precheck/protocol',receipt['protocol_sha256'] != sha(root/'registration.json'))
    check('provenance/precheck/passed',not receipt['passed'])
    for name,pin in receipt['scientific_source_hashes'].items():
        check('provenance/precheck/source/'+name,sha(repo/name) != pin)
    if 'checks' in receipt: check_reported_gates(check,'provenance/precheck/checks',receipt['checks'])
    counts = {}
    for ref_name,ref in protocol['references'].items():
        base = Path(ref['root'])
        for name,pin in ref['hashes'].items(): check('provenance/'+ref_name+'/pin/'+name,sha(base/name) != pin)
        manifest = json.loads((base/'manifest.json').read_text())['files']; counts[ref_name] = len(manifest)
        for name,pin in manifest.items():
            expected = pin['sha256'] if isinstance(pin,dict) else pin
            check('provenance/'+ref_name+'/manifest/'+name,sha(base/name) != expected)
        prior_audit = json.loads((base/'independent_audit.json').read_text())
        verification = json.loads((base/'verification.json').read_text())
        prior_result = json.loads((base/'result.json').read_text())
        check('provenance/'+ref_name+'/qualified',not reference_qualified(ref_name,prior_result,prior_audit,verification))
    fresh = json.loads((Path(protocol['references']['fresh']['root'])/'registration.json').read_text())
    for field in ['parameters','ligand_parameters','initial_cell','common_signal']:
        check('provenance/unchanged/'+field,protocol[field] != fresh[field])
    f = protocol['formation']
    for field in ['cells','populations','conditions','omega','fine_step','coarse_factor','noise_stop','duration','sample_interval','readout_times','readout_window','initial_ligand','batches']:
        check('provenance/unchanged/formation/'+field,f[field] != fresh['formation'][field])
    check('provenance/formation/source_reference',f['root_reference'] != protocol['references']['fresh'])
    check('provenance/causal/source_reference',protocol['causal']['source'] != protocol['references']['endogenous'])
    env = json.loads((root/'provenance.json').read_text())
    for field in ['new_chemical_preparations','new_developmental_histories']:
        check('provenance/no_replication_inflation/'+field,env[field] != 0)
    return dict(source_count=len(sources),parent_manifest_counts=counts)


def diagnostic_exposure(t,s,threshold):
    t,s = np.asarray(t),np.asarray(s); below = s < threshold; dt = np.diff(t)
    deficit = np.maximum(threshold-s,0.)
    return dict(minimum=float(s.min()),minimum_sample_time=float(t[s.argmin()]),
                first_below_sample_time=float(t[np.flatnonzero(below)[0]]) if below.any() else None,
                below_samples=int(below.sum()),
                sampled_both_endpoints_below_duration=float(dt[below[:-1] & below[1:]].sum()),
                sampled_any_endpoint_below_duration=float(dt[below[:-1] | below[1:]].sum()),
                linear_trapezoid_deficit=float(((deficit[:-1]+deficit[1:])*dt/2).sum()))


def audit_diagnostics(protocol,root,check):
    root = Path(root); result = json.loads((root/'diagnostics'/'result.json').read_text())
    arrays = load_npz(root/'diagnostics'/'arrays.npz'); parent = Path(protocol['references']['endogenous']['root'])
    initial = load_npz(parent/'initial.npz'); B = bounds(protocol['parameters'])
    foldpath = Path(protocol['references']['state_map']['root'])/'folds.json'
    folds = json.loads(foldpath.read_text())['roots']; fold = max(folds,key=lambda r:r['state'][0])['signal']
    check('diagnostics/known_fold',abs(fold-.053321745620202844),1e-12)
    check('diagnostics/fold_hash',result['fold_source_sha256'] != sha(foldpath))
    check('diagnostics/arrays_hash',result['arrays_sha256'] != sha(root/'diagnostics'/'arrays.npz'))
    check('diagnostics/no_integrations',result['new_integrations'] != 0)
    check('diagnostics/no_roots',result['new_root_searches'] != 0)
    check('diagnostics/fold',abs(result['g_fold']-fold))
    check('diagnostics/floor',result['signal_floor'] != protocol['causal']['signal_floor'])
    records = []; hashes = {f:sha(parent/f) for f in ['initial.npz','result.json','independent_audit.json']}
    def concatenate(data,field):
        ts,ys = [],[]
        for phase in range(5):
            sl = slice(0,None) if phase == 0 else slice(1,None)
            ts.append(data[f'phase{phase}_times'][sl]); ys.append(data[f'phase{phase}_'+field][sl])
        return np.concatenate(ts),np.concatenate(ys)
    for ci in range(2):
      for solver in protocol['causal']['solvers']:
       for pi in range(protocol['causal']['populations']):
        stem = f'c{ci}-{pi:02d}-local-undivided-{solver}'; sharedstem = stem.replace('-local-','-shared-')
        local = load_npz(parent/'cases'/(stem+'.npz')); shared = load_npz(parent/'cases'/(sharedstem+'.npz'))
        t,y = concatenate(local,'state'); st,s = concatenate(shared,'signal')
        check('diagnostics/'+stem+'/matched_clock',not np.array_equal(t,st))
        n = protocol['causal']['cells']; V = initial['capacities']; F = y[:,4*n:5*n]; mean = F@V/V.sum()
        x = y[:,:4*n].reshape(len(t),n,4); code = bands(x[:,:,:2],B)
        stable = initial['stable_codes'][ci,pi]
        windowcode = np.stack([bands(local[f'w{w}_GN'],B) for w in [1,2,3]])
        for field,value in [(stem+'_F',F),(stem+'_mean',mean),(stem+'_GN',x[:,:,:2]),(stem+'_shared_signal',s)]:
            check('diagnostics/arrays/'+field,float(abs(arrays[field]-value).max()))
        for a in np.flatnonzero(np.isin(stable,[0,1])):
            origin = int(stable[a]); leaves = code[:,a] != origin
            records.append(dict(source_clock=ci,solver=solver,preparation=pi,ancestor=int(a),source_band=origin,
                retained_registered_windows=bool((windowcode[:,a] == origin).all()),
                final_instantaneous_band=int(code[-1,a]),
                first_sample_departure=float(t[np.flatnonzero(leaves)[0]]) if leaves.any() else None,
                own_fold_exposure=diagnostic_exposure(t,F[:,a],fold),
                own_floor_exposure=diagnostic_exposure(t,F[:,a],protocol['causal']['signal_floor']),
                cohort_mean_fold_exposure=diagnostic_exposure(t,mean,fold),
                shared_fold_exposure=diagnostic_exposure(t,s[:,a],fold)))
        for name in [stem,sharedstem]: hashes['cases/'+name+'.npz'] = sha(parent/'cases'/(name+'.npz'))
    check('diagnostics/arrays/times',not np.array_equal(arrays['times'],t))
    groups = []
    for ci in range(2):
      for solver in protocol['causal']['solvers']:
       for band in [0,1]:
        rows = [r for r in records if (r['source_clock'],r['solver'],r['source_band']) == (ci,solver,band)]
        groups.append(dict(source_clock=ci,solver=solver,band=band,origins=len(rows),
            retained=sum(r['retained_registered_windows'] for r in rows),
            sampled_fold_crossings=sum(r['own_fold_exposure']['below_samples'] > 0 for r in rows),
            sampled_fold_crossing_and_retained=sum(r['own_fold_exposure']['below_samples'] > 0 and r['retained_registered_windows'] for r in rows)))
    compare(check,'diagnostics/reported/records',result['records'],clean(records),1e-12)
    compare(check,'diagnostics/reported/groups',result['groups'],clean(groups))
    compare(check,'diagnostics/reported/hashes',result['parent_hashes'],hashes)
    return dict(groups=groups,record_count=len(records),result_sha256=sha(root/'diagnostics'/'result.json'),
                new_integrations=0,new_root_searches=0)


def audit(root):
    started = time.perf_counter(); root = Path(root); book = CheckBook()
    protocol = json.loads((root/'registration.json').read_text()); result = json.loads((root/'result.json').read_text())
    pins = provenance(protocol,root,book); stages = {}
    diagnostics = audit_diagnostics(protocol,root,book)
    for name,function in [('formation',audit_formation_stage),('causal',audit_causal_stage)]:
        before = len(book.failures)
        try:
            stages[name] = function(protocol,root,book)
        except (KeyError,ValueError,TypeError,IndexError,OSError) as error:
            # A malformed/incomplete stage cannot hide the other stage's audit.
            book('stage/'+name+'/exception/'+type(error).__name__,1.)
            stages[name] = dict(complete=False,producer_pass=False,audit_error=str(error),new_integrations=0,new_root_searches=0)
        stages[name]['qualified'] = len(book.failures) == before
        row = result['stages'][name]
        book('reported/stages/'+name+'/complete',bool(row['complete']) != bool(stages[name]['complete']))
        book('reported/stages/'+name+'/numerical_pass',bool(row['numerical_pass']) != bool(stages[name]['producer_pass']))
        if 'result_sha256' in row:
            book('reported/stages/'+name+'/hash',row['result_sha256'] != sha(root/name/'result.json'))
    book('reported/version',result['version'] != protocol['version'])
    book('reported/registration',result['registration_sha256'] != sha(root/'registration.json'))
    book('reported/source_count',result['source_count'] != pins['source_count'])
    book('reported/complete',bool(result['complete']) != all(v['complete'] for v in stages.values()))
    book('reported/numerical_pass',bool(result['numerical_pass']) != all(v['producer_pass'] for v in stages.values()))
    for field in ['new_chemical_preparations','new_developmental_histories']:
        book('reported/'+field,result[field] != 0)
    receipt = book.receipt()
    return clean(dict(version='communication-identity-independent-audit-v1',**receipt,
        qualified=receipt['passed'] and all(v['qualified'] for v in stages.values()),stages=stages,
        provenance=pins,diagnostics=diagnostics,registration_sha256=sha(root/'registration.json'),result_sha256=sha(root/'result.json'),
        new_integrations=0,new_root_searches=0,elapsed_seconds=time.perf_counter()-started,
        limitations=protocol['scope']))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__); parser.add_argument('root'); args = parser.parse_args()
    result = audit(args.root)
    (Path(args.root)/'independent_audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(qualified=result['qualified'],check_count=result['check_count'],
                         grouped_checks=len(result['checks']),failed_checks=result['failed_checks'])))
    raise SystemExit(0 if result['qualified'] else 1)
