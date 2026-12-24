"""Synchronous closed-donor and pair-swapped input formation trajectories.

Receivers read pre-update donor input from the SAME EM clock. Their physical
shared ligand still evolves from their own secretion/loss. No sampled-history
interpolation, medium clamp or feedback from receiver to donor is introduced.
"""
from __future__ import annotations

import numpy as np
from numba import njit

from embryo.communication_formation import P_NAMES,L_NAMES,_rates,_advance
from embryo.fresh_identity_formation import validate as validate_parent
from embryo.progenitor_formation import production_bounds


ROLES=['donor_closed_shared','self_replay','cross_replay']
SAVED_NAMES=['state','ligand','gene_production','gene_degradation','gene_noise',
    'gene_projection','cell_ligand_production','cell_ligand_degradation','cell_transport','integral_GN']


def validate(cfg):
    validate_parent(cfg)
    P=cfg['populations'];order=np.arange(P)
    if P%2 or cfg['roles']!=ROLES or not np.array_equal(cfg['permutation'],order^1):
        raise ValueError('An even cohort and the declared pair-swap donor map required')
    if not np.array_equal(cfg.get('pair_ids',[]),order//2):
        raise ValueError('Independent pair clusters must be declared without relabelling')
    if 'pair_clusters' in cfg and cfg['pair_clusters']!=P//2:
        raise ValueError('Declared independent-pair count does not match preparation count')
    ids=[pi for batch in cfg['batches'] for pi in batch['ids']]
    if ids!=order.tolist():raise ValueError('Original ordered batches must cover every preparation once')
    for batch in cfg['batches']:
        if set(np.asarray(batch['ids'])^1)!=set(batch['ids']):
            raise ValueError('Every donor-recipient pair must remain inside its original batch')
    if cfg['sample_interval']<2*cfg['fine_step']:
        raise ValueError('Save intervals must contain a coarse step')
    if 'chunk_coarse_steps' in cfg and round(cfg['sample_interval']/(2*cfg['fine_step']))>cfg['chunk_coarse_steps']:
        raise ValueError('Save interval exceeds the declared bounded chunk size')


def allocate(cfg,P):
    shape=(2,2,P,cfg['cells']);x0=np.asarray(cfg['initial_cell'],float)
    return (np.broadcast_to(x0,shape+(4,)).copy(),np.full(shape,cfg['initial_ligand']),
        *[np.zeros(shape+(3,)) for _ in range(3)],np.zeros(shape+(4,)),
        *[np.zeros(shape) for _ in range(3)],*[np.zeros(shape+(2,)) for _ in range(3)],
        np.zeros((2,2,P,4),np.int64),np.zeros((2,2,P,4),np.int64),np.zeros((2,2,P,4)),
        np.zeros(2),np.zeros(2),np.zeros(2),np.zeros(2),np.ones(2,np.bool_))


@njit(cache=True)
def _receiver_step(state,ri,dt,xi,noise_on,S,p,l,B,x0,F0,omega):
    (x,F,Pg,Dg,Ng,Cg,PF,DF,T,quad,comp,block,hits,upper,correction,
     max_gene,max_ligand,max_transport,max_root,physical)=state
    conditions,populations,cells=F[ri].shape;oldF=F[ri].copy();qvalues=np.empty_like(oldF)
    for ci in range(conditions):
        for pi in range(populations):
            for ai in range(cells):
                prod,loss,de,q=_rates(x[ri,ci,pi,ai],S[ci,pi,ai],p,l)
                qvalues[ci,pi,ai]=q
                for j in range(4):
                    old=x[ri,ci,pi,ai,j];stochastic=0.
                    if j<3:
                        raw=old+dt*(prod[j]-loss[j])
                        if noise_on and ci==0:
                            stochastic=np.sqrt(dt*(prod[j]+loss[j])*(1./omega))*xi[pi,ai,j]
                            raw+=stochastic
                        Pg[ri,ci,pi,ai,j]+=dt*prod[j];Dg[ri,ci,pi,ai,j]+=dt*loss[j]
                        Ng[ri,ci,pi,ai,j]+=stochastic
                    else:raw=old+dt*de
                    if raw>B[j]:upper[ri,ci,pi,j]+=1
                    new=max(raw,0.)
                    if j==3:new=min(new,1.)
                    projection=new-raw
                    if projection!=0.:hits[ri,ci,pi,j]+=1
                    correction[ri,ci,pi,j]+=abs(projection);Cg[ri,ci,pi,ai,j]+=projection
                    x[ri,ci,pi,ai,j]=new
                    if not np.isfinite(new) or new<0. or(j==3 and new>1.):physical[ri]=False
                    if ci==1:max_root[ri]=max(max_root[ri],abs((new-x0[j])/B[j]))
                    if j<3:
                        residual=new-x0[j]-Pg[ri,ci,pi,ai,j]+Dg[ri,ci,pi,ai,j]-Ng[ri,ci,pi,ai,j]-Cg[ri,ci,pi,ai,j]
                        scale=max(x0[j],abs(Pg[ri,ci,pi,ai,j]),abs(Dg[ri,ci,pi,ai,j]),1e-300)
                        max_gene[ri]=max(max_gene[ri],abs(residual)/scale)
                    if j<2:
                        increment=dt*new-comp[ri,ci,pi,ai,j];total=quad[ri,ci,pi,ai,j]+increment
                        comp[ri,ci,pi,ai,j]=(total-quad[ri,ci,pi,ai,j])-increment
                        quad[ri,ci,pi,ai,j]=total;block[ri,ci,pi,ai,j]+=dt*new
    for ci in range(conditions):
        for pi in range(populations):
            qmean=0.;sumflow=0.
            for ai in range(cells):qmean+=qvalues[ci,pi,ai]
            qmean/=cells
            for ai in range(cells):
                q=qvalues[ci,pi,ai];decay=l[4]*oldF[ci,pi,ai];flow=qmean-q
                PF[ri,ci,pi,ai]+=dt*q;DF[ri,ci,pi,ai]+=dt*decay;T[ri,ci,pi,ai]+=dt*flow
                F[ri,ci,pi,ai]=oldF[ci,pi,ai]+dt*(qmean-decay);sumflow+=flow
                if not np.isfinite(F[ri,ci,pi,ai]) or F[ri,ci,pi,ai]<0.:physical[ri]=False
                residual=F[ri,ci,pi,ai]-F0-PF[ri,ci,pi,ai]+DF[ri,ci,pi,ai]-T[ri,ci,pi,ai]
                scale=max(F0,abs(PF[ri,ci,pi,ai]),abs(DF[ri,ci,pi,ai]),1e-300)
                max_ligand[ri]=max(max_ligand[ri],abs(residual)/scale)
            max_transport[ri]=max(max_transport[ri],abs(sumflow))


@njit(cache=True)
def _all_steps(states,ri,dt,xi,on,order,p,l,B,x0,F0,omega):
    # All receptor inputs precede every donor/receiver update at this clock.
    own=states[0][1][ri].copy();cross=own[:,order,:].copy()
    _advance(states[0],ri,dt,xi,on,0,0.,0.,omega,p,l,B,x0,F0)
    _receiver_step(states[1],ri,dt,xi,on,own,p,l,B,x0,F0,omega)
    _receiver_step(states[2],ri,dt,xi,on,cross,p,l,B,x0,F0,omega)


@njit(cache=True)
def _interval(states,start,xi,zeta,h,stop,order,p,l,B,x0,F0,omega):
    shape=states[0][0].shape;oldx=np.empty((3,)+shape)
    oldF=np.empty((3,)+states[0][1].shape);oldS=np.empty_like(oldF)
    last=np.zeros((2,)+xi.shape[1:]);lastbridge=np.zeros(xi.shape[1:])
    for k in range(len(xi)):
        on=2*(start+k+1)*h<=stop+1e-12
        for sub in range(2):
            draw=(xi[k]+zeta[k])/np.sqrt(2.) if sub==0 else(xi[k]-zeta[k])/np.sqrt(2.)
            if k==len(xi)-1 and sub==1:
                for role in range(3):
                    oldx[role]=states[role][0];oldF[role]=states[role][1]
                own=states[0][1].copy();oldS[0]=own;oldS[1]=own
                oldS[2,0]=own[0][:,order,:];oldS[2,1]=own[1][:,order,:]
                last[0]=draw;last[1]=xi[k];lastbridge=zeta[k].copy()
            _all_steps(states,0,h,draw,on,order,p,l,B,x0,F0,omega)
            if sub==1:_all_steps(states,1,2*h,xi[k],on,order,p,l,B,x0,F0,omega)
    return oldx,oldF,oldS,last,lastbridge


def simulate(cfg,batch,progress=None):
    """Three roles, two paired clocks and both noise conditions; one batch."""
    validate(cfg);ids=np.asarray(batch['ids'],int)
    if not any(batch==entry for entry in cfg['batches']):raise ValueError('One exact registered batch required')
    P,n=len(ids),cfg['cells'];lookup={int(value):i for i,value in enumerate(ids)}
    order=np.array([lookup[int(value)^1] for value in ids],int)
    states=tuple(allocate(cfg,P) for _ in ROLES)
    h=cfg['fine_step'];S=round(cfg['duration']/cfg['sample_interval']);per=round(cfg['sample_interval']/(2*h))
    B=production_bounds(cfg['parameters']);x0=np.asarray(cfg['initial_cell'],float);F0=cfg['initial_ligand']
    p=np.array([cfg['parameters'][name] for name in P_NAMES]);l=np.array([cfg['ligand_parameters'][name] for name in L_NAMES])
    result={}
    for role,state in zip(ROLES,states):
        out={name:np.empty((2,S+1)+value.shape[1:]) for name,value in zip(SAVED_NAMES,state[:10])}
        out.update(times=np.arange(S+1)*cfg['sample_interval'],ids=ids,dt=np.array([h,2*h]),
            role=np.array(role),context=np.array(role),conditions=np.array(cfg['conditions']),capacities=np.ones(n),
            donor_ids=ids if role!='cross_replay' else ids^1,pair_ids=ids//2,
            permutation=np.asarray(cfg['permutation']),initial_total=np.full((2,P),n*F0),
            block_GN=np.zeros((2,S+1,2,P,n,2)),
            sample_old_state=np.empty((2,S+1,2,P,n,4)),sample_old_ligand=np.empty((2,S+1,2,P,n)),
            sample_old_signal=np.empty((2,S+1,2,P,n)),
            sample_last_xi=np.zeros((2,S+1,P,n,3)),sample_last_bridge=np.zeros((S+1,P,n,3)),
            sample_noise_on=np.zeros((2,S+1),bool))
        for name,value in zip(SAVED_NAMES,state[:10]):out[name][:,0]=value
        out['sample_old_state'][:,0]=state[0];out['sample_old_ligand'][:,0]=state[1];out['sample_old_signal'][:,0]=state[1]
        result[role]=out
    rng=np.random.Generator(np.random.PCG64(batch['noise_seed']));bridge=np.random.Generator(np.random.PCG64(batch['bridge_seed']))
    for j in range(1,S+1):
        begin=(j-1)*per;noisy=max(0,min(per,round(cfg['noise_stop']/(2*h))-begin))
        xi=np.zeros((per,P,n,3));zeta=np.zeros_like(xi)
        if noisy:
            xi[:noisy]=rng.standard_normal((noisy,P,n,3));zeta[:noisy]=bridge.standard_normal((noisy,P,n,3))
        oldx,oldF,oldS,last,lastbridge=_interval(states,begin,xi,zeta,h,cfg['noise_stop'],order,p,l,B,x0,F0,cfg['omega'])
        for ri,(role,state) in enumerate(zip(ROLES,states)):
            out=result[role]
            for name,value in zip(SAVED_NAMES,state[:10]):out[name][:,j]=value
            out['block_GN'][:,j]=state[11]/cfg['sample_interval'];state[11].fill(0.)
            out['sample_old_state'][:,j]=oldx[ri];out['sample_old_ligand'][:,j]=oldF[ri];out['sample_old_signal'][:,j]=oldS[ri]
            out['sample_last_xi'][:,j]=last;out['sample_last_bridge'][j]=lastbridge
            out['sample_noise_on'][:,j]=out['times'][j]<=cfg['noise_stop']
            if not state[-1].all():raise FloatingPointError('Nonphysical replay update')
        if progress and j%5==0:progress(float(j*cfg['sample_interval']))
    marks=np.array([round(t/cfg['sample_interval']) for t in cfg['readout_times']]);width=round(cfg['readout_window']/cfg['sample_interval'])
    steps=round(cfg['duration']/h)
    for role,state in zip(ROLES,states):
        out=result[role]
        out['window_GN']=np.stack([out['block_GN'][:,i-width+1:i+1].mean(1) for i in marks],axis=1)
        for key,source in [('old_state','sample_old_state'),('old_ligand','sample_old_ligand'),('old_signal','sample_old_signal'),('last_xi','sample_last_xi'),('last_noise_on','sample_noise_on')]:out[key]=out[source][:,marks]
        out['last_bridge']=out['sample_last_bridge'][marks]
        out['production']=out['cell_ligand_production'].sum(-1);out['degradation']=out['cell_ligand_degradation'].sum(-1)
        out.update(hits=state[12],upper_hits=state[13],correction=state[14],max_gene_budget=state[15],
            max_cell_ligand_budget=state[16],max_transport_sum=state[17],max_noiseoff_root_motion=state[18],
            all_physical=state[19],steps=np.array([steps,steps//2]),cell_steps=np.array([steps*n,steps*n//2]),cell_time=np.full(2,n*cfg['duration']))
        for key,source in [('final_state','state'),('final_ligand','ligand'),('final_production','production'),('final_degradation','degradation')]:out[key]=out[source][:,-1].copy()
    return result
