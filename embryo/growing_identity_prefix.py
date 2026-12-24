"""Paired stochastic 16-to32 prefixes for a later division/pulse challenge.

Two communication contexts share maternal/temporal and daughter-branch draws.
Only the birth at50 is stochastic. Concentrations copy, all amount counters
and origins partition with capacity, and quadratures retain ancestral offsets.
"""
from __future__ import annotations

import copy
import numpy as np
from numba import njit

from embryo.communication_formation import P_NAMES,L_NAMES,_rates
from embryo.growing_local_transport import ring_geometry,cfl_number
from embryo.progenitor_formation import production_bounds


def validate(cfg):
    if cfg['contexts']!=['shared','local'] or cfg['counts']!=['undivided','growing'] or cfg['conditions']!=['noise_on','noise_off']:
        raise ValueError('Declared two contexts, count arms and noise conditions required')
    if cfg['coarse_factor']!=2 or cfg['division_times']!=[50.,125.] or cfg['noise_stop']!=cfg['prefix_duration'] or cfg['prefix_duration']!=100.:
        raise ValueError('Declared first-birth/noise-stop prefix clocks required')
    h=cfg['fine_step'];clocks=[50.,100.,cfg['sample_interval'],cfg['readout_window'],*cfg['prefix_readout_times']]
    if h<=0 or cfg['omega']<=0 or cfg['prefix_readout_times']!=[90.,100.] or any(not np.isclose(t/(2*h),round(t/(2*h)),rtol=0,atol=1e-10) for t in clocks):
        raise ValueError('Positive parameters and aligned two-clock prefix required')
    if not np.array_equal(cfg['division_fractions'],[.45,.55]):raise ValueError('Conservative .45/.55 capacities required')
    ids=[i for batch in cfg['batches'] for i in batch['ids']]
    if ids!=list(range(cfg['populations'])):raise ValueError('All registered preparations must occur once in order')
    for V in [np.ones(cfg['cells']),np.tile(cfg['division_fractions'],cfg['cells'])]:
        geo=ring_geometry(V,cfg['diffusivity'])
        if cfl_number(V,geo['edge_conductances'],2*h,cfg['ligand_parameters']['kdf'])>cfg['limits']['local_cfl']:
            raise ValueError('Declared local positivity CFL failed')


def _allocate(cfg,x,F,V):
    P,n=x.shape[:2];shape=(2,2,P,n);classes=np.unique(V);k=len(classes)
    state=(np.broadcast_to(x,shape+(4,)).copy(),np.broadcast_to(F,shape).copy(),
        np.zeros(shape+(2,)),np.zeros(shape+(2,)),np.zeros(shape+(3,)),np.zeros(shape+(3,)),
        *[np.zeros(shape) for _ in range(3)],np.zeros(shape+(3,)),np.zeros(shape+(3,)),np.zeros(shape+(2,)),
        *[np.zeros((2,2,P,4),dtype=np.int64 if j in [0,4] else float) for j in range(5)],
        np.zeros((2,2,P,k,4),np.int64),np.zeros((2,2,P,k,4)),
        np.zeros((2,2)),np.zeros((2,2)),np.zeros((2,2)),np.ones((2,2),bool))
    meta=dict(capacities=V.copy(),ancestor=np.arange(n),path=np.full(n,'',dtype='U2'),
        parent_index=np.full(n,-1,int),generation=np.zeros(n,int),
        GNR_origin=np.broadcast_to(V[:,None]*x[...,:3],shape+(3,)).copy(),
        F_origin=np.broadcast_to(V*F,shape).copy())
    return state,meta


@njit(cache=True)
def _pack(state,ri):
    x,F,I,comp,P,D,FP,FD,T=state[:9];n=F.shape[-1];shape=F[ri].shape[:-1]
    return np.concatenate((x[ri].reshape(shape+(4*n,)),F[ri],I[ri].reshape(shape+(2*n,)),
        P[ri].reshape(shape+(3*n,)),D[ri].reshape(shape+(3*n,)),FP[ri],FD[ri],T[ri]),axis=-1)


def packed(state):
    return np.stack([_pack(state,ri) for ri in range(2)])


@njit(cache=True)
def _step(state,ri,dt,xi,on,V,g,classes,shared,p,l,B,G0,F0,omega):
    x,F,I,comp,P,D,FP,FD,T,W,C,block,hits,corr,whits,wcorr,upper,chits,ccorr,maxG,maxF,maxT,physical=state
    oldF=F[ri].copy();qvalues=np.empty_like(oldF);nc,pr,n=oldF.shape;volume=V.sum()
    for ci in range(nc):
      for pi in range(pr):
       for ai in range(n):
        prod,loss,de,q=_rates(x[ri,ci,pi,ai],oldF[ci,pi,ai],p,l);qvalues[ci,pi,ai]=q
        for j in range(4):
            stochastic=0.;old=x[ri,ci,pi,ai,j]
            if j<3:
                raw=old+dt*(prod[j]-loss[j])
                if on and ci==0:
                    stochastic=np.sqrt(dt*(prod[j]+loss[j])/(omega*V[ai]))*xi[pi,ai,j];raw+=stochastic
                P[ri,ci,pi,ai,j]+=dt*V[ai]*prod[j];D[ri,ci,pi,ai,j]+=dt*V[ai]*loss[j]
                W[ri,ci,pi,ai,j]+=V[ai]*stochastic
            else:raw=old+dt*de
            if raw>B[j]:upper[ri,ci,pi,j]+=1
            new=max(raw,0.)
            if j==3:new=min(new,1.)
            delta=new-raw;hit=delta!=0.
            hits[ri,ci,pi,j]+=int(hit);corr[ri,ci,pi,j]+=abs(delta)
            whits[ri,ci,pi,j]+=V[ai]*int(hit);wcorr[ri,ci,pi,j]+=V[ai]*abs(delta)
            chits[ri,ci,pi,classes[ai],j]+=int(hit);ccorr[ri,ci,pi,classes[ai],j]+=abs(delta)
            x[ri,ci,pi,ai,j]=new
            if not np.isfinite(new) or new<0. or(j==3 and new>1.):physical[ri,ci]=False
            if j<3:
                C[ri,ci,pi,ai,j]+=V[ai]*delta
                residual=V[ai]*new-G0[ri,ci,pi,ai,j]-P[ri,ci,pi,ai,j]+D[ri,ci,pi,ai,j]-W[ri,ci,pi,ai,j]-C[ri,ci,pi,ai,j]
                scale=max(abs(G0[ri,ci,pi,ai,j]),abs(P[ri,ci,pi,ai,j]),abs(D[ri,ci,pi,ai,j]),1e-300)
                maxG[ri,ci]=max(maxG[ri,ci],abs(residual)/scale)
            if j<2:
                increment=dt*new-comp[ri,ci,pi,ai,j];total=I[ri,ci,pi,ai,j]+increment
                comp[ri,ci,pi,ai,j]=(total-I[ri,ci,pi,ai,j])-increment
                I[ri,ci,pi,ai,j]=total;block[ri,ci,pi,ai,j]+=dt*new
    for ci in range(nc):
      for pi in range(pr):
        mean=0.
        for ai in range(n):mean+=V[ai]*qvalues[ci,pi,ai]
        mean/=volume;sumflow=0.
        for ai in range(n):
            q=qvalues[ci,pi,ai];decay=l[4]*oldF[ci,pi,ai]
            if shared:flow=V[ai]*(mean-q);rate=mean-decay
            else:
                face=g[ai]*(oldF[ci,pi,(ai+1)%n]-oldF[ci,pi,ai])
                previous=g[(ai-1)%n]*(oldF[ci,pi,ai]-oldF[ci,pi,(ai-1)%n])
                flow=face-previous;rate=q-decay+flow/V[ai]
            FP[ri,ci,pi,ai]+=dt*V[ai]*q;FD[ri,ci,pi,ai]+=dt*V[ai]*decay;T[ri,ci,pi,ai]+=dt*flow
            F[ri,ci,pi,ai]=oldF[ci,pi,ai]+dt*rate;sumflow+=flow
            if not np.isfinite(F[ri,ci,pi,ai]) or F[ri,ci,pi,ai]<0.:physical[ri,ci]=False
            residual=V[ai]*F[ri,ci,pi,ai]-F0[ri,ci,pi,ai]-FP[ri,ci,pi,ai]+FD[ri,ci,pi,ai]-T[ri,ci,pi,ai]
            scale=max(abs(F0[ri,ci,pi,ai]),abs(FP[ri,ci,pi,ai]),abs(FD[ri,ci,pi,ai]),1e-300)
            maxF[ri,ci]=max(maxF[ri,ci],abs(residual)/scale)
        maxT[ri,ci]=max(maxT[ri,ci],abs(sumflow))


@njit(cache=True)
def _daughter(maternal,branch,f):
    P,n,m= maternal.shape;out=np.empty((P,2*n,m))
    out[:,::2]=np.sqrt(f)*maternal+np.sqrt(1-f)*branch
    out[:,1::2]=np.sqrt(1-f)*maternal-np.sqrt(f)*branch
    return out


@njit(cache=True)
def _interval(state,xi,zeta,eta,theta,h,V,g,classes,shared,p,l,B,G0,F0,omega,noise,growing,fraction):
    shape=_pack(state,0).shape;old=np.empty((2,)+shape);firstold=np.empty_like(old);firstnew=np.empty_like(old)
    oldW=np.empty_like(state[9]);oldC=np.empty_like(state[10]);last=np.empty((2,len(xi[0]),len(V),3));firstdraw=np.empty_like(last)
    for k in range(len(xi)):
      for sub in range(2):
        draw=(xi[k]+zeta[k])/np.sqrt(2.) if sub==0 else(xi[k]-zeta[k])/np.sqrt(2.)
        extra=(eta[k]+theta[k])/np.sqrt(2.) if sub==0 else(eta[k]-theta[k])/np.sqrt(2.)
        actual=_daughter(draw,extra,fraction) if growing else draw
        if k==len(xi)-1 and sub==1:
            old[0]=_pack(state,0);oldW[0]=state[9][0];oldC[0]=state[10][0];last[0]=actual
        if k==0 and sub==0:firstold[0]=_pack(state,0);firstdraw[0]=actual
        _step(state,0,h,actual,noise,V,g,classes,shared,p,l,B,G0,F0,omega)
        if k==0 and sub==0:firstnew[0]=_pack(state,0)
        if sub==1:
            actual=_daughter(xi[k],eta[k],fraction) if growing else xi[k]
            if k==len(xi)-1:
                old[1]=_pack(state,1);oldW[1]=state[9][1];oldC[1]=state[10][1];last[1]=actual
            if k==0:firstold[1]=_pack(state,1);firstdraw[1]=actual
            _step(state,1,2*h,actual,noise,V,g,classes,shared,p,l,B,G0,F0,omega)
            if k==0:firstnew[1]=_pack(state,1)
    return old,oldW,oldC,last,firstold,firstnew,firstdraw


def _fork(cfg,state,meta,growing):
    n=len(meta['capacities']);f=np.tile(cfg['division_fractions'],n)
    if not growing:
        out=tuple(a.copy() for a in state);new=copy.deepcopy(meta)
    else:
        out=[]
        for j,value in enumerate(state):
            if j in [0,2,3,11]:newvalue=np.repeat(value,2,axis=-2)
            elif j in [4,5,9,10]:newvalue=np.repeat(value,2,axis=-2)*f[:,None]
            elif j in [1,6,7,8]:
                newvalue=np.repeat(value,2,axis=-1)
                if j!=1:newvalue*=f
            else:newvalue=value.copy()
            out.append(newvalue)
        out=tuple(out)
        new=dict(capacities=np.repeat(meta['capacities'],2)*f,
            ancestor=np.repeat(meta['ancestor'],2),path=np.array([str(v)+str(i) for v in meta['path'] for i in range(2)],dtype='U2'),
            parent_index=np.repeat(np.arange(n),2),generation=np.repeat(meta['generation'],2)+1,
            GNR_origin=np.repeat(meta['GNR_origin'],2,axis=-2)*f[:,None],F_origin=np.repeat(meta['F_origin'],2,axis=-1)*f)
    # Statistics are phase opportunities, not duplicated ancestral totals.
    mutable=list(out);P=state[0].shape[2];k=len(np.unique(new['capacities']))
    for j in range(12,17):mutable[j]=np.zeros((2,2,P,4),dtype=np.int64 if j in[12,16] else float)
    mutable[17]=np.zeros((2,2,P,k,4),np.int64);mutable[18]=np.zeros((2,2,P,k,4))
    for j in range(19,22):mutable[j]=np.zeros((2,2))
    mutable[22]=np.ones((2,2),bool)
    return tuple(mutable),new


def _phase_arrays(cfg,state,meta,times):
    y=packed(state);S=len(times);n=len(meta['capacities']);P=y.shape[2]
    out=dict(times=np.asarray(times),state=np.empty((2,S)+y.shape[1:]),
        old_state=np.empty((2,S)+y.shape[1:]),noise_amount=np.empty((2,S,2,P,n,3)),
        projection_amount=np.empty((2,S,2,P,n,3)),old_noise_amount=np.empty((2,S,2,P,n,3)),
        old_projection_amount=np.empty((2,S,2,P,n,3)),block_GN=np.zeros((2,S,2,P,n,2)),
        last_xi=np.zeros((2,S,P,n,3)),coarse_xi=np.zeros((S,P,cfg['cells'],3)),
        temporal_bridge=np.zeros((S,P,cfg['cells'],3)),branch_xi=np.zeros((S,P,cfg['cells'],3)),
        branch_temporal_bridge=np.zeros((S,P,cfg['cells'],3)))
    out.update({key:value.copy() for key,value in meta.items()})
    out['state'][:,0]=y;out['old_state'][:,0]=y
    for key,j in [('noise_amount',9),('old_noise_amount',9),('projection_amount',10),('old_projection_amount',10)]:out[key][:,0]=state[j]
    return out


def simulate(cfg,batch,progress=None,initial_override=None,noise=True):
    """Four matched prefixes; no adaptive suffix or target selection here."""
    validate(cfg)
    if batch not in cfg['batches']:raise ValueError('Only an exactly registered batch is allowed')
    ids=np.asarray(batch['ids'],int);P,n=len(ids),cfg['cells'];h=cfg['fine_step']
    x=np.broadcast_to(np.asarray(cfg['initial_cell']),(P,n,4)).copy()
    p=np.array([cfg['parameters'][name] for name in P_NAMES]);l=np.array([cfg['ligand_parameters'][name] for name in L_NAMES]);B=production_bounds(cfg['parameters'])
    if initial_override is not None:x=np.asarray(initial_override['x'],float).copy()
    if x.shape!=(P,n,4) or not np.isfinite(x).all() or (x<0).any() or (x[...,3]>1).any():
        raise ValueError('Finite physical initial GNRE in every registered cell required')
    systems={}
    for context in cfg['contexts']:
        F=np.full((P,n),cfg['initial_ligand']) if initial_override is None else np.asarray(initial_override[context+'_F'],float)
        if F.shape!=(P,n) or not np.isfinite(F).all() or (F<0).any() or (context=='shared' and np.ptp(F,axis=-1).max()>cfg['limits']['shared_spread']):
            raise ValueError('Finite nonnegative physical initial ligand with an unaveraged shared pool required')
        systems[context]=_allocate(cfg,x,F,np.ones(n))
    rng=np.random.Generator(np.random.PCG64(batch['noise_seed']));temporal=np.random.Generator(np.random.PCG64(batch['bridge_seed']))
    branch=np.random.Generator(np.random.PCG64(batch['branch_seed']));branchtime=np.random.Generator(np.random.PCG64(batch['branch_bridge_seed']))
    per=round(cfg['sample_interval']/(2*h));result={};phase0={}
    for phase,(start,end) in enumerate([(0.,cfg['division_times'][0]),(cfg['division_times'][0],cfg['prefix_duration'])]):
        times=np.arange(round(start/cfg['sample_interval']),round(end/cfg['sample_interval'])+1)*cfg['sample_interval']
        arrays={key:_phase_arrays(cfg,*values,times) for key,values in systems.items()}
        for j in range(1,len(times)):
            shape=(per,P,n,3);xi=rng.standard_normal(shape) if noise else np.zeros(shape);zeta=temporal.standard_normal(shape) if noise else np.zeros(shape)
            eta=branch.standard_normal(shape) if noise and phase else np.zeros(shape);theta=branchtime.standard_normal(shape) if noise and phase else np.zeros(shape)
            for key,(state,meta) in systems.items():
                context=key[0] if isinstance(key,tuple) else key;growing=isinstance(key,tuple) and key[1]=='growing'
                V=meta['capacities'];geo=ring_geometry(V,cfg['diffusivity']);classes=np.searchsorted(np.unique(V),V)
                old,oldW,oldC,last,firstold,firstnew,firstdraw=_interval(state,xi,zeta,eta,theta,h,V,
                    geo['edge_conductances'],classes,context=='shared',p,l,B,meta['GNR_origin'],meta['F_origin'],cfg['omega'],noise,growing,cfg['division_fractions'][0])
                out=arrays[key];out['state'][:,j]=packed(state);out['old_state'][:,j]=old
                out['noise_amount'][:,j]=state[9];out['projection_amount'][:,j]=state[10]
                out['old_noise_amount'][:,j]=oldW;out['old_projection_amount'][:,j]=oldC
                out['last_xi'][:,j]=last;out['coarse_xi'][j]=xi[-1];out['temporal_bridge'][j]=zeta[-1]
                out['branch_xi'][j]=eta[-1];out['branch_temporal_bridge'][j]=theta[-1]
                out['block_GN'][:,j]=state[11]/cfg['sample_interval'];state[11].fill(0.)
                if j==1:out.update(first_old_state=firstold,first_new_state=firstnew,first_xi=firstdraw)
                if not state[-1].all():raise FloatingPointError('Nonphysical prefix update')
            if progress and times[j]%5==0:progress(float(times[j]))
        for key,(state,meta) in systems.items():
            for name,index in [('hits',12),('correction',13),('weighted_hits',14),('weighted_correction',15),('upper_hits',16),
                ('class_hits',17),('class_correction',18),('max_gene_budget',19),('max_ligand_budget',20),('max_transport_sum',21),('all_physical',22)]:arrays[key][name]=state[index].copy()
            arrays[key]['class_capacities']=np.unique(meta['capacities'])
            arrays[key]['class_counts']=np.array([(meta['capacities']==v).sum() for v in arrays[key]['class_capacities']])
            arrays[key]['steps']=np.rint((end-start)/np.array([h,2*h])).astype(int)
        if phase==0:
            phase0=arrays;new={}
            for context,(state,meta) in systems.items():
                for count in cfg['counts']:new[(context,count)]=_fork(cfg,state,meta,count=='growing')
            systems=new
        else:
            width=round(cfg['readout_window']/cfg['sample_interval'])
            for (context,count),out in arrays.items():
                entry=dict(ids=ids,dt=np.array([h,2*h]),conditions=np.asarray(cfg['conditions']),context=np.array(context),population=np.array(count))
                entry.update({'phase0_'+name:value for name,value in phase0[context].items()})
                entry.update({'phase1_'+name:value for name,value in out.items()})
                entry['window_GN']=np.stack([out['block_GN'][:,round((t-times[0])/cfg['sample_interval'])-width+1:round((t-times[0])/cfg['sample_interval'])+1].mean(1) for t in cfg['prefix_readout_times']],axis=1)
                result[(context,count)]=entry
    return result


def checkpoint(data,source_clock,preparation,condition=0):
    n=len(data['phase1_capacities']);y=data['phase1_state'][source_clock,-1,condition,preparation].copy()
    static=['capacities','ancestor','path','parent_index','generation']
    meta={key:data['phase1_'+key].copy() for key in static}
    for key in ['GNR_origin','F_origin']:meta[key]=data['phase1_'+key][source_clock,condition,preparation].copy()
    for key in ['noise_amount','projection_amount']:meta[key]=data['phase1_'+key][source_clock,-1,condition,preparation].copy()
    if y.shape!=(16*n,):raise ValueError('Checkpoint dimension mismatch')
    return dict(state=y,accepted_state=y.copy(),meta=meta,
        GN90=data['window_GN'][source_clock,0,condition,preparation].copy(),
        GN100=data['window_GN'][source_clock,1,condition,preparation].copy())
