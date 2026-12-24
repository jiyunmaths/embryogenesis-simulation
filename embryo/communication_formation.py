"""Matched formation controls with fixed receptor input or finite local ligand.

The original shared-pool preparations remain the scientific reference. Their
recomputation qualifies the new implementation. New contexts use the same
coarse PCG64 and Brownian-bridge streams, Euler--Maruyama update,
kinetics, projection rule and observation convention. Numba only executes the
declared scalar update; fast math and parallel reductions are disabled.
"""
from __future__ import annotations

import numpy as np
from numba import njit

from embryo.fresh_identity_formation import validate as validate_parent
from embryo.progenitor_formation import production_bounds


CONTEXTS = ['shared', 'local', 'autocrine', 'common']
P_NAMES = ['vsg1', 'vsg2', 'vsn1', 'vsn2', 'vsfr1', 'vsfr2', 'va',
           'kdg', 'kdn', 'Kag1', 'Kag2', 'Kan', 'Kin2', 'Kig', 'Kin1',
           'Kafr', 'Kifr', 'Ka', 'Ki', 'Kd', 'r', 's', 'q', 'u', 'v',
           'w', 'vin', 'kdfr']
L_NAMES = ['basal', 'vsf', 'Kaf', 'z', 'kdf']


def validate(cfg):
    validate_parent(cfg)
    if cfg['cells'] < 3 or cfg['contexts'] != CONTEXTS:
        raise ValueError('Declared shared, local, autocrine and common contexts required')
    if not (np.isfinite(cfg['edge_conductance']) and cfg['edge_conductance'] >= 0
            and np.isfinite(cfg['common_signal']) and cfg['common_signal'] > 0):
        raise ValueError('Finite nonnegative conductance and positive common input required')
    if cfg['sample_interval'] < 2*cfg['fine_step']:
        raise ValueError('A saved interval must contain at least one coarse step')
    if 'chunk_coarse_steps' in cfg and round(cfg['sample_interval']/(2*cfg['fine_step']))>cfg['chunk_coarse_steps']:
        raise ValueError('A saved interval may not exceed the declared coarse-step chunk bound')


@njit(cache=True)
def _hill(value, half, power):
    a = value**power
    return a/(half**power+a)


@njit(cache=True)
def _rates(x, S, p, l):
    G, N, R, E = x
    pg = (p[0]*_hill(E,p[9],p[20])+p[1]*_hill(G,p[10],p[21]))*(1-_hill(N,p[13],p[22]))
    pn = (p[2]*(1-_hill(E,p[14],p[23]))+p[3]*_hill(N,p[11],p[24]))*(1-_hill(G,p[12],p[25]))
    pr = p[5]*_hill(G,p[15],1.)+p[4]*(1-_hill(N,p[16],1.))
    de = p[6]*R*S/(S+p[19])*(1-E)/(p[17]+1-E)-p[26]*E/(p[18]+E)
    q = l[0]+l[1]*_hill(N,l[2],l[3])
    return (pg,pn,pr), (p[7]*G,p[8]*N,p[27]*R), de, q


@njit(cache=True)
def _advance(state, ri, dt, xi, noise_on, kind, S0, conductance, omega, p, l, B, x0, F0):
    (x,F,Pg,Dg,Ng,Cg,PF,DF,T,quad,comp,block,hits,upper,correction,
     max_gene,max_ligand,max_transport,max_root,physical) = state
    conditions, populations, cells = F[ri].shape
    oldF = F[ri].copy()
    qvalues = np.empty_like(oldF)
    for ci in range(conditions):
        for pi in range(populations):
            for ai in range(cells):
                S = S0 if kind == 3 else oldF[ci,pi,ai]
                prod, loss, de, q = _rates(x[ri,ci,pi,ai],S,p,l)
                qvalues[ci,pi,ai] = q
                for j in range(4):
                    old = x[ri,ci,pi,ai,j]
                    stochastic = 0.
                    if j < 3:
                        raw = old+dt*(prod[j]-loss[j])
                        if noise_on and ci == 0:
                            stochastic = np.sqrt(dt*(prod[j]+loss[j])*(1./omega))*xi[pi,ai,j]
                            raw += stochastic
                        Pg[ri,ci,pi,ai,j] += dt*prod[j]
                        Dg[ri,ci,pi,ai,j] += dt*loss[j]
                        Ng[ri,ci,pi,ai,j] += stochastic
                    else:
                        raw = old+dt*de
                    if raw > B[j]:
                        upper[ri,ci,pi,j] += 1
                    new = max(raw,0.)
                    if j == 3:
                        new = min(new,1.)
                    projection = new-raw
                    if projection != 0.:
                        hits[ri,ci,pi,j] += 1
                    correction[ri,ci,pi,j] += abs(projection)
                    Cg[ri,ci,pi,ai,j] += projection
                    x[ri,ci,pi,ai,j] = new
                    if not np.isfinite(new) or new < 0. or (j == 3 and new > 1.):
                        physical[ri] = False
                    if ci == 1:
                        max_root[ri] = max(max_root[ri],abs((new-x0[j])/B[j]))
                    if j < 3:
                        residual = new-x0[j]-Pg[ri,ci,pi,ai,j]+Dg[ri,ci,pi,ai,j]-Ng[ri,ci,pi,ai,j]-Cg[ri,ci,pi,ai,j]
                        scale = max(x0[j],abs(Pg[ri,ci,pi,ai,j]),abs(Dg[ri,ci,pi,ai,j]),1e-300)
                        max_gene[ri] = max(max_gene[ri],abs(residual)/scale)
                    if j < 2:
                        increment = dt*new-comp[ri,ci,pi,ai,j]
                        total = quad[ri,ci,pi,ai,j]+increment
                        comp[ri,ci,pi,ai,j] = (total-quad[ri,ci,pi,ai,j])-increment
                        quad[ri,ci,pi,ai,j] = total
                        block[ri,ci,pi,ai,j] += dt*new
    for ci in range(conditions):
        for pi in range(populations):
            sumflow = 0.
            qmean = 0.
            if kind == 0:
                for ai in range(cells):
                    qmean += qvalues[ci,pi,ai]
                qmean /= cells
            for ai in range(cells):
                flow = 0.
                if kind == 1:
                    flow = conductance*(oldF[ci,pi,(ai-1)%cells]+oldF[ci,pi,(ai+1)%cells]-2*oldF[ci,pi,ai])
                q = qvalues[ci,pi,ai]
                if kind == 0:
                    flow = qmean-q
                decay = l[4]*oldF[ci,pi,ai]
                PF[ri,ci,pi,ai] += dt*q
                DF[ri,ci,pi,ai] += dt*decay
                T[ri,ci,pi,ai] += dt*flow
                rate = qmean-decay if kind == 0 else q-decay+flow
                F[ri,ci,pi,ai] = oldF[ci,pi,ai]+dt*rate
                sumflow += flow
                if not np.isfinite(F[ri,ci,pi,ai]) or F[ri,ci,pi,ai] < 0.:
                    physical[ri] = False
                residual = F[ri,ci,pi,ai]-F0-PF[ri,ci,pi,ai]+DF[ri,ci,pi,ai]-T[ri,ci,pi,ai]
                scale = max(F0,abs(PF[ri,ci,pi,ai]),abs(DF[ri,ci,pi,ai]),1e-300)
                max_ligand[ri] = max(max_ligand[ri],abs(residual)/scale)
            max_transport[ri] = max(max_transport[ri],abs(sumflow))


@njit(cache=True)
def _interval(state, start_coarse, xi, zeta, h, stop, kind, S0, g, omega, p, l, B, x0, F0):
    """One save interval, retaining the final pre-update states and raw draws."""
    x,F = state[:2]
    oldx = np.empty_like(x)
    oldF = np.empty_like(F)
    last = np.zeros((2,)+xi.shape[1:])
    lastbridge = np.zeros(xi.shape[1:])
    for k in range(len(xi)):
        on = 2*(start_coarse+k+1)*h <= stop+1e-12
        for sub in range(2):
            draw = (xi[k]+zeta[k])/np.sqrt(2.) if sub == 0 else (xi[k]-zeta[k])/np.sqrt(2.)
            if k == len(xi)-1 and sub == 1:
                oldx[0] = x[0]
                oldF[0] = F[0]
                oldx[1] = x[1]
                oldF[1] = F[1]
                last[0] = draw
                last[1] = xi[k]
                lastbridge = zeta[k].copy()
            _advance(state,0,h,draw,on,kind,S0,g,omega,p,l,B,x0,F0)
            if sub == 1:
                _advance(state,1,2*h,xi[k],on,kind,S0,g,omega,p,l,B,x0,F0)
    return oldx,oldF,last,lastbridge


def simulate(cfg, batch, context, progress=None):
    """All-cell two-clock comparison; one context and registered batch per call.

    The recomputed shared context is an implementation anchor only; scientific
    shared readouts must reuse its frozen parent samples. Array axes match
    that study (clock,time,condition,prep,cell,...).
    Every saved sample has an independently replayable preceding update.
    """
    validate(cfg)
    if context not in CONTEXTS:
        raise ValueError('One declared communication-formation context required')
    ids = np.asarray(batch['ids'],int)
    if ids.ndim != 1 or not len(ids) or len(np.unique(ids)) != len(ids) or (ids<0).any() or (ids>=cfg['populations']).any():
        raise ValueError('Distinct registered preparation IDs required')
    n,P = cfg['cells'],len(ids)
    h = cfg['fine_step'];steps = round(cfg['duration']/h)
    per = round(cfg['sample_interval']/(2*h));S = round(cfg['duration']/cfg['sample_interval'])
    shape = (2,2,P,n)
    x0 = np.asarray(cfg['initial_cell'],float);F0 = cfg['initial_ligand']
    B = production_bounds(cfg['parameters'])
    p = np.array([cfg['parameters'][name] for name in P_NAMES])
    l = np.array([cfg['ligand_parameters'][name] for name in L_NAMES])
    x = np.broadcast_to(x0,shape+(4,)).copy();F = np.full(shape,F0)
    state = (x,F,*[np.zeros(shape+(3,)) for _ in range(3)],np.zeros(shape+(4,)),
        *[np.zeros(shape) for _ in range(3)],*[np.zeros(shape+(2,)) for _ in range(3)],
        np.zeros((2,2,P,4),np.int64),np.zeros((2,2,P,4),np.int64),np.zeros((2,2,P,4)),
        np.zeros(2),np.zeros(2),np.zeros(2),np.zeros(2),np.ones(2,np.bool_))
    names = ['state','ligand','gene_production','gene_degradation','gene_noise','gene_projection',
             'cell_ligand_production','cell_ligand_degradation','cell_transport','integral_GN']
    out = {name:np.empty((2,S+1)+value.shape[1:]) for name,value in zip(names,state[:10])}
    out.update(times=np.arange(S+1)*cfg['sample_interval'],ids=ids,dt=np.array([h,2*h]),
        context=np.array(context),conditions=np.array(cfg['conditions']),capacities=np.ones(n),
        initial_total=np.full((2,P),n*F0),block_GN=np.zeros((2,S+1,2,P,n,2)),
        sample_old_state=np.empty((2,S+1,2,P,n,4)),sample_old_ligand=np.empty((2,S+1,2,P,n)),
        sample_last_xi=np.zeros((2,S+1,P,n,3)),sample_last_bridge=np.zeros((S+1,P,n,3)),
        sample_noise_on=np.zeros((2,S+1),bool))
    def save(j):
        for name,value in zip(names,state[:10]):out[name][:,j]=value
    save(0);out['sample_old_state'][:,0]=x;out['sample_old_ligand'][:,0]=F
    rng=np.random.Generator(np.random.PCG64(batch['noise_seed']))
    bridge=np.random.Generator(np.random.PCG64(batch['bridge_seed']))
    for j in range(1,S+1):
        begin=(j-1)*per
        noisy=max(0,min(per,round(cfg['noise_stop']/(2*h))-begin))
        xi=np.zeros((per,P,n,3));zeta=np.zeros_like(xi)
        if noisy:
            xi[:noisy]=rng.standard_normal((noisy,P,n,3))
            zeta[:noisy]=bridge.standard_normal((noisy,P,n,3))
        before,oldF,last,lastbridge=_interval(state,begin,xi,zeta,h,cfg['noise_stop'],
            CONTEXTS.index(context),cfg['common_signal'],cfg['edge_conductance'],cfg['omega'],p,l,B,x0,F0)
        save(j);out['block_GN'][:,j]=state[11]/cfg['sample_interval'];state[11].fill(0.)
        out['sample_old_state'][:,j]=before;out['sample_old_ligand'][:,j]=oldF
        out['sample_last_xi'][:,j]=last;out['sample_last_bridge'][j]=lastbridge
        out['sample_noise_on'][:,j]=out['times'][j]<=cfg['noise_stop']
        if not state[-1].all():raise FloatingPointError('Nonphysical communication-formation update')
        if progress and j%5==0:progress(float(out['times'][j]))
    indexes=np.array([round(t/cfg['sample_interval']) for t in cfg['readout_times']])
    width=round(cfg['readout_window']/cfg['sample_interval'])
    out['window_GN']=np.stack([out['block_GN'][:,i-width+1:i+1].mean(1) for i in indexes],axis=1)
    out['old_state']=out['sample_old_state'][:,indexes];out['old_ligand']=out['sample_old_ligand'][:,indexes]
    out['last_xi']=out['sample_last_xi'][:,indexes];out['last_bridge']=out['sample_last_bridge'][indexes]
    out['last_noise_on']=out['sample_noise_on'][:,indexes]
    out['production']=out['cell_ligand_production'].sum(-1)
    out['degradation']=out['cell_ligand_degradation'].sum(-1)
    out.update(hits=state[12],upper_hits=state[13],correction=state[14],
        max_gene_budget=state[15],max_cell_ligand_budget=state[16],max_transport_sum=state[17],
        max_noiseoff_root_motion=state[18],all_physical=state[19],
        steps=np.array([steps,steps//2]),cell_steps=np.array([steps*n,steps*n//2]),
        cell_time=np.full(2,n*cfg['duration']))
    for name,field in [('final_state','state'),('final_ligand','ligand'),('final_production','production'),('final_degradation','degradation')]:
        out[name]=out[field][:,-1].copy()
    return out
