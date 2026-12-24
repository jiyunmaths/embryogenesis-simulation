"""Common-donor deterministic transport-context continuation.

All cell variables and ligand evolve. Fixed equal-capacity compartments are
not an embryo, and the shared-to-local intervention also changes source mixing.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp

from embryo.identity_state_map import StateMap
from embryo.noise_formation import activity_bands, cell_terms, ligand_production
from embryo.progenitor_formation import graph_K, production_bounds, reference_equations, transport


def extract_initial(cfg, parent):
    s = cfg['source']; ti = round(s['time']/cfg['sample_interval'])-1
    ix = (s['timestep_index'], ti, s['amplitude_index'], s['noise_index'], s['context_index'])
    wi = (s['timestep_index'], s['readout_index'], s['amplitude_index'], s['noise_index'], s['context_index'])
    return dict(x=parent['state'][ix].copy(), F=parent['ligand'][ix].copy(),
        production=parent['production'][ix].copy(), degradation=parent['degradation'][ix].copy(),
        initial_total=np.full(cfg['populations'], cfg['cells']*cfg['initial_ligand']),
        donor_GN=parent['window_GN'][wi].copy(), ids=parent['ids'].copy())


def drift(cfg, x, F):
    """Arrays C,P,n,[4]; shared is context0, local contexts1 and2."""
    pg, dg, pn, dn, pr, dr, de = cell_terms(cfg['parameters'], *np.moveaxis(x, -1, 0), F)
    dx = np.stack([pg-dg, pn-dn, pr-dr, de], -1)
    q = ligand_production(cfg['ligand_parameters'], x[..., 1])
    flow = np.zeros_like(F)
    flow[1] = transport(F[1], cfg['edge_conductance'], [1])
    flow[2] = transport(F[2], cfg['edge_conductance'], [1, 2, 3])
    dF = q-cfg['ligand_parameters']['kdf']*F+flow
    dF[0] = q[0].mean(-1, keepdims=True)-cfg['ligand_parameters']['kdf']*F[0]
    return dx, dF, q, flow


def simulate(cfg, initial, progress=None):
    h = cfg['fine_step']; steps = round(cfg['duration']/h)
    sample = round(cfg['sample_interval']/h); window = round(cfg['readout_window']/h)
    marks = {round(t/h): i for i, t in enumerate(cfg['readout_times'])}
    if cfg['coarse_factor'] != 2 or any(k % 2 for k in [steps, sample, window, *marks]):
        raise ValueError('Clocks must align with both timesteps')
    shape = (len(cfg['contexts']),)+initial['F'].shape
    x = np.broadcast_to(initial['x'], (2,)+shape+(4,)).copy()
    F = np.broadcast_to(initial['F'], (2,)+shape).copy()
    P = np.broadcast_to(initial['production'], (2,)+shape[:-1]).copy()
    D = np.broadcast_to(initial['degradation'], P.shape).copy()
    S, T = steps//sample, len(marks)
    out = dict(times=np.arange(1, S+1)*cfg['sample_interval'], ids=initial['ids'],
        state=np.empty((2,S)+shape+(4,)), ligand=np.empty((2,S)+shape),
        block_GN=np.empty((2,S)+shape+(2,)), window_GN=np.empty((2,T)+shape+(2,)),
        production=np.empty((2,S)+shape[:-1]), degradation=np.empty((2,S)+shape[:-1]),
        old_state=np.empty((2,T)+shape+(4,)), old_ligand=np.empty((2,T)+shape),
        correction=np.zeros((2,)+shape[:-1]+(4,)), dt=np.array([h,2*h]),
        steps=np.array([steps,steps//2]), max_budget=np.zeros(2),max_transport=np.zeros(2),
        max_shared=np.zeros(2),all_physical=np.ones(2,bool))
    block = np.zeros((2,)+shape+(2,)); average = np.zeros_like(block)
    for k in range(1, steps+1):
        for ri, stride in enumerate([1,2]):
            if k % stride: continue
            dt = stride*h; oldx, oldF = x[ri].copy(), F[ri].copy()
            dx,dF,q,flow = drift(cfg,oldx,oldF)
            new = oldx+dt*dx
            delta = -np.minimum(new,0.);delta[...,3] += np.maximum(new[...,3]-1.,0.)
            out['correction'][ri] += delta.sum(-2)
            np.maximum(new,0.,out=new);np.minimum(new[...,3],1.,out=new[...,3])
            x[ri],F[ri] = new,oldF+dt*dF
            P[ri] += dt*q.sum(-1); D[ri] += dt*cfg['ligand_parameters']['kdf']*oldF.sum(-1)
            scale = np.maximum.reduce([np.broadcast_to(initial['initial_total'],P[ri].shape),abs(P[ri]),abs(D[ri])])
            out['max_budget'][ri] = max(out['max_budget'][ri],float((abs(F[ri].sum(-1)-initial['initial_total']-P[ri]+D[ri])/scale).max()))
            out['max_transport'][ri] = max(out['max_transport'][ri],float(abs(flow.sum(-1)).max()))
            out['max_shared'][ri] = max(out['max_shared'][ri],float(np.ptp(F[ri,0],axis=-1).max()))
            out['all_physical'][ri] &= bool(np.isfinite(new).all() and np.isfinite(F[ri]).all() and (F[ri]>=0).all() and (new>=0).all() and (new[...,3]<=1).all())
            if not out['all_physical'][ri]: raise FloatingPointError('Nonphysical continuation')
            block[ri] += dt*new[...,:2]
            if any(0<=m-k<window for m in marks): average[ri] += dt*new[...,:2]
            if k in marks:
                out['old_state'][ri,marks[k]]=oldx;out['old_ligand'][ri,marks[k]]=oldF
        if k in marks:
            out['window_GN'][:,marks[k]]=average/cfg['readout_window'];average.fill(0.)
        if k % sample == 0:
            i=k//sample-1
            out['state'][:,i]=x;out['ligand'][:,i]=F
            out['production'][:,i]=P;out['degradation'][:,i]=D
            out['block_GN'][:,i]=block/cfg['sample_interval'];block.fill(0.)
            if progress and k % (5*sample)==0: progress(k*h)
    return out


def reference(cfg, initial, pi, context, method):
    """Independent circuit implementation; augment with GN and amount quadratures."""
    n=cfg['cells'];m=StateMap(cfg);K=graph_K(cfg,context);d=5*n
    y0=np.r_[initial['x'][pi].ravel(),initial['F'][pi],np.zeros(2*n),initial['production'][pi],initial['degradation'][pi]]
    def equations(y):
        f,J=reference_equations(cfg,context,y[:d],m,K)
        x=y[:4*n].reshape(n,4);F=y[4*n:d]
        q=m.source(x[:,1]);qprime=m.source_derivative(x[:,1])
        rhs=np.r_[f,x[:,:2].ravel(),q.sum(),m.l['kdf']*F.sum()]
        jac=np.zeros((len(y),len(y)));jac[:d,:d]=J
        for i in range(n):
            jac[d+2*i,4*i]=1.;jac[d+2*i+1,4*i+1]=1.
        jac[-2,np.arange(n)*4+1]=qprime;jac[-1,4*n:d]=m.l['kdf']
        return rhs,jac
    times=np.r_[0.,np.arange(1,round(cfg['duration']/cfg['sample_interval'])+1)*cfg['sample_interval']]
    sol=solve_ivp(lambda t,y:equations(y)[0],(0.,cfg['duration']),y0,method=method,t_eval=times,
        jac=lambda t,y:equations(y)[1],rtol=cfg['references']['rtol'],atol=cfg['references']['atol'])
    return dict(population_id=pi,context=context,method=method,success=sol.success,message=sol.message,
        times=sol.t.tolist(),state=sol.y.T.tolist(),evaluations=sol.nfev)


def readouts(cfg, initial, data):
    B=production_bounds(cfg['parameters']);w=data['window_GN'];donor=initial['donor_GN']
    codes=activity_bands(w[...,0],w[...,1],B[:2]);dc=activity_bands(donor[...,0],donor[...,1],B[:2])
    counts=np.stack([(codes==k).sum(-1) for k in range(4)],-1)
    opposing=(counts[...,0]>=2)&(counts[...,1]>=2)
    source_opposing=((dc==0).sum(-1)>=2)&((dc==1).sum(-1)>=2)
    retained=opposing.all(1)&source_opposing
    transitions=np.zeros((2,3,cfg['populations'],4,4),int)
    for r in range(2):
        for c in range(3):
            for p in range(cfg['populations']):np.add.at(transitions[r,c,p],(dc[p],codes[r,-1,c,p]),1)
    gn_to_shared=np.sqrt(np.mean(((w-w[:,:,0:1])/B[:2])**2,axis=(-2,-1)))
    gn_from_donor=np.sqrt(np.mean(((w-donor)/B[:2])**2,axis=(-2,-1)))
    # Full raw endpoints: GNRE displacement is distinct from averaged-marker distance.
    indexes=[round(t/cfg['sample_interval'])-1 for t in cfg['readout_times']]
    raw=data['state'][:,indexes]
    full_to_shared=np.sqrt(np.mean(((raw-raw[:,:,0:1])/B)**2,axis=(-2,-1)))
    full_from_donor=np.sqrt(np.mean(((raw-initial['x'])/B)**2,axis=(-2,-1)))
    eligible=np.flatnonzero(((dc==0).sum(-1)>0)&((dc==1).sum(-1)>0))
    separation=np.empty((2,len(indexes),3,len(eligible),2))
    for j,p in enumerate(eligible):
        separation[:,:,:,j]=(w[:,:,:,p][:,:,: ,dc[p]==1].mean(-2)-w[:,:,:,p][:,:,:,dc[p]==0].mean(-2))/B[:2]
    rows=[]
    for c,context in enumerate(cfg['contexts']):
        by_step=[]
        for r in range(2):
            effect=[]
            for t in range(len(indexes)):
                v=gn_to_shared[r,t,c];mean=float(v.mean());se=float(v.std(ddof=1)/np.sqrt(len(v)))
                effect.append(dict(mean=mean,standard_error=se,resolved=bool(mean>=.03 and mean>2*se)))
            by_step.append(dict(retained_count=int(retained[r,c].sum()),opposing_counts=opposing[r,:,c].sum(-1).tolist(),
                late_formation_count=int((~source_opposing&opposing[r,-1,c]).sum()),
                band_fractions=(counts[r,:,c].mean(-2)/cfg['cells']).tolist(),context_effect=effect,
                transitions=transitions[r,c].tolist()))
        rows.append(dict(context=context,steps=by_step))
    return dict(rows=rows,source_opposing_count=int(source_opposing.sum()),
        source_opposing_ids=initial['ids'][source_opposing].tolist(),eligible_group_ids=initial['ids'][eligible].tolist(),
        retained=retained.tolist(),opposing=opposing.tolist(),donor_codes=dc.tolist(),codes=codes.tolist(),
        gn_to_shared=gn_to_shared.tolist(),gn_from_donor=gn_from_donor.tolist(),
        full_to_shared=full_to_shared.tolist(),full_from_donor=full_from_donor.tolist(),
        fixed_group_separation=separation.tolist())
