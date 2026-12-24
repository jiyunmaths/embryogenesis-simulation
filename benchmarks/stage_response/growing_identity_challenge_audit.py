"""Independent saved-state audit of formation and instructive challenge in growth.

No new model, producer, classifier or observation module is imported. Mathematical
primitives come from the older immutable independent audit. This module performs
no trajectory integration or steady-state search.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import time

import numpy as np

from benchmarks.stage_response.communication_identity_audit import (
    CheckBook,sha,clean,compare,bounds,bands,regulator_fluxes,ligand_source,
    load_npz,compartment_geometry,check_reported_gates,reference_qualified)


META = ['capacities','ancestor','path','parent_index','generation','GNR_origin','F_origin',
        'noise_amount','projection_amount']


def initial_state(cfg,x=None,F=None):
    n=cfg['cells'];V=np.ones(n)
    x=np.broadcast_to(np.asarray(cfg['initial_cell']), (n,4)).copy() if x is None else np.asarray(x).copy()
    F=np.full(n,cfg['initial_ligand']) if F is None else np.asarray(F).copy()
    y=np.r_[x.ravel(),F,np.zeros(11*n)]
    meta=dict(capacities=V,ancestor=np.arange(n),path=np.full(n,'',dtype='U2'),parent_index=np.full(n,-1,int),
        generation=np.zeros(n,int),GNR_origin=x[:,:3]*V[:,None],F_origin=V*F,
        noise_amount=np.zeros((n,3)),projection_amount=np.zeros((n,3)))
    return y,meta


def concentration_birth(cfg,y,meta):
    """Copy every concentration and divide every conserved amount by capacity."""
    n=len(meta['capacities']);f=np.tile(np.asarray(cfg['division_fractions']),n);nn=2*n
    z=np.zeros(16*nn)
    for lo,hi,width in [(0,4,4),(4,5,1),(5,7,2),(7,10,3),(10,13,3),(13,14,1),(14,15,1),(15,16,1)]:
        value=np.repeat(y[lo*n:hi*n].reshape(n,width),2,axis=0)
        if lo>=7:value=value*f[:,None]
        z[lo*nn:hi*nn]=value.ravel()
    child={}
    for key,value in meta.items():
        if key=='parent_index':child[key]=np.repeat(np.arange(n),2)
        elif key=='generation':child[key]=np.repeat(value,2)+1
        elif key=='path':child[key]=np.asarray([str(s)+str(k) for s in value for k in [0,1]],dtype='U2')
        else:
            child[key]=np.repeat(value,2,axis=0)
            amount=(key in ['capacities','GNR_origin','F_origin','noise_amount','projection_amount']
                    or key.startswith('marker_amount') or key.startswith('production_origin'))
            if amount:child[key]=child[key]*f.reshape((-1,)+(1,)*(np.ndim(value)-1))
    return z,child


def geometry(cfg,V,context):
    out=compartment_geometry(np.asarray(V),cfg['diffusivity'] if context=='local' else 0.)
    out.update(kind='ring' if context=='local' else 'shared_pool',order=np.arange(len(V)))
    return out


def instantaneous(cfg,y,meta,context,target_parent=-1,pulse=False):
    y=np.asarray(y);V=np.asarray(meta['capacities']);n=len(V);shape=y.shape[:-1]
    x=y[...,:4*n].reshape(shape+(n,4));F=y[...,4*n:5*n]
    target=(np.asarray(meta.get('challenge_parent_index',np.arange(n)))==target_parent) if target_parent>=0 else np.zeros(n,bool)
    alpha=np.ones(n);alpha[target]=cfg['pulse_factor'] if pulse else 1.
    S=F*alpha;P,D=regulator_fluxes(cfg,x,S);q=ligand_source(cfg,x[...,1]);decay=cfg['ligand_parameters']['kdf']*F
    geo=geometry(cfg,V,context)
    exchange=(q@V/V.sum())[...,None]-q if context=='shared' else -F@geo['K'].T/V
    rhs=np.concatenate([(P-D).reshape(shape+(4*n,)),q-decay+exchange,x[...,:2].reshape(shape+(2*n,)),
        (V[:,None]*P[...,:3]).reshape(shape+(3*n,)),(V[:,None]*D[...,:3]).reshape(shape+(3*n,)),
        q*V,decay*V,exchange*V],axis=-1)
    return dict(rhs=rhs,signal=S,natural_signal=F,flow=exchange,transport_rate=exchange*V,
                target=target,alpha=alpha,geometry=geo)


def em_step(cfg,y,meta,context,dt,xi,noise_on):
    """Independent post-update GN quadrature and signed amount receipts."""
    y=np.asarray(y);n=len(meta['capacities']);V=np.asarray(meta['capacities']);x=y[...,:4*n].reshape(y.shape[:-1]+(n,4))
    rhs=instantaneous(cfg,y,meta,context)['rhs'];P,D=regulator_fluxes(cfg,x,y[...,4*n:5*n])
    noise=np.zeros_like(x)
    if noise_on:noise[...,:3]=np.sqrt(dt*(P[...,:3]+D[...,:3])/(cfg['omega']*V[:,None]))*xi
    raw=x+dt*rhs[...,:4*n].reshape(x.shape)+noise;new=np.maximum(raw,0.);new[...,3]=np.minimum(new[...,3],1.)
    projection=new-raw;out=y+dt*rhs;out[...,:4*n]=new.reshape(y.shape[:-1]+(4*n,))
    out[...,5*n:7*n]=y[...,5*n:7*n]+dt*new[...,:2].reshape(y.shape[:-1]+(2*n,))
    return dict(state=out,noise=V[:,None]*noise[...,:3],projection=V[:,None]*projection[...,:3])


def normalized_budgets(y,meta,noise=None,projection=None):
    z=np.asarray(y);V=np.asarray(meta['capacities']);n=len(V);x=z[...,:4*n].reshape(z.shape[:-1]+(n,4))
    P=z[...,7*n:10*n].reshape(z.shape[:-1]+(n,3));D=z[...,10*n:13*n].reshape(z.shape[:-1]+(n,3))
    W=meta['noise_amount'] if noise is None else noise;C=meta['projection_amount'] if projection is None else projection
    scale=np.maximum.reduce([np.broadcast_to(meta['GNR_origin'],P.shape),abs(P),abs(D)])
    gene=(V[:,None]*x[...,:3]-meta['GNR_origin']-P+D-W-C)/scale
    FP,FD,T=[z[...,a*n:b*n] for a,b in [(13,14),(14,15),(15,16)]]
    scaleF=np.maximum.reduce([np.broadcast_to(meta['F_origin'],FP.shape),abs(FP),abs(FD),abs(T)])
    ligand=(V*z[...,4*n:5*n]-meta['F_origin']-FP+FD-T)/scaleF
    return gene,ligand


def targets_from_windows(cfg,GN90,GN100):
    """One common current-cell target from both windows and both clocks."""
    a,b=np.asarray(GN90),np.asarray(GN100)
    if a.shape!=b.shape or a.ndim!=4 or a.shape[0]!=2 or a.shape[-1]!=2:raise ValueError('Two clocks and two matched GN coordinates required')
    eligible=((bands(a,bounds(cfg['parameters']))==1)&(bands(b,bounds(cfg['parameters']))==1)).all(0)
    return np.asarray([int(np.flatnonzero(row)[0]) if row.any() else -1 for row in eligible]),eligible


def opposing_capacity(cfg,windows,V):
    code=bands(np.asarray(windows),bounds(cfg['parameters']));V=np.asarray(V)
    N=np.sum((code==0)*V,axis=-1);G=np.sum((code==1)*V,axis=-1)
    return dict(codes=code,N_capacity=N,G_capacity=G,opposing=(N>=2)&(G>=2))


def freeze_external_neighbors(meta,target):
    n=len(meta['capacities'])
    if target<0:return np.zeros(0,int)
    indices=np.asarray([(target-1)%n,(target+1)%n])
    return indices[np.asarray(meta['ancestor'])[indices]!=meta['ancestor'][target]]


def mark_amounts(y,meta,t):
    n=len(meta['capacities'])
    meta['marker_amount'+str(t)]=meta['capacities'][:,None]*y[:4*n].reshape(n,4)[:,:3]
    meta['production_origin'+str(t)]=y[7*n:10*n].reshape(n,3).copy()


def physical_upper(cfg,y,meta):
    n=len(meta['capacities']);x=y[:4*n].reshape(n,4)
    xx=np.maximum(x,bounds(cfg['parameters']));xx[:,3]=1.
    f=max(float(y[4*n:5*n].max()),float((ligand_source(cfg,xx[:,1])/cfg['ligand_parameters']['kdf']).max()))
    return np.r_[xx.ravel(),np.full(n,f)]


def audit_suffix_case(cfg,source,task,data,check,probe=False):
    """Reconstruct exact checkpoints, reception, accepted states and events."""
    label='suffix/'+task['key'];lim=cfg['limits'];B=bounds(cfg['parameters'])
    context,count,cue,solver=[task[k] for k in ['context','population','cue','solver']]
    target=int(task['target_parent']);y=np.asarray(source['state']).copy()
    meta={k:np.asarray(v).copy() for k,v in source['meta'].items()};n100=len(meta['capacities'])
    check(label+'/prefix/accepted',not np.array_equal(y,source['accepted_state']))
    check(label+'/prefix/count',n100!=cfg['cells']*(2 if count=='growing' else 1))
    meta['challenge_parent_index']=np.arange(n100);mark_amounts(y,meta,100)
    for field,value in [('checkpoint_state',y),('checkpoint_accepted_state',source['accepted_state']),
                        ('checkpoint_GN90',source['GN90']),('checkpoint_GN100',source['GN100']),
                        ('readout_times',np.asarray(cfg['readout_times'])),('target_parent',target)]:
        check(label+'/'+field,not np.array_equal(data[field],value))
    for field,value in [('context',context),('population',count),('cue',cue)]:check(label+'/'+field,str(data[field])!=value)
    for field,value in meta.items():check(label+'/checkpoint/'+field,not np.array_equal(data['checkpoint_'+field],value))
    before_pulse=False;parts=[]
    for phase,(start,end) in enumerate(zip(cfg['segments'][:-1],cfg['segments'][1:])):
        old=y.copy();oldmeta={k:v.copy() for k,v in meta.items()}
        before=instantaneous(cfg,old,oldmeta,context,target,before_pulse)
        birth=start==125. and count=='growing'
        if birth:y,meta=concentration_birth(cfg,y,meta)
        if start in [125.,150.]:mark_amounts(y,meta,int(start))
        on=cue=='pulse' and start<cfg['pulse_end'];rhs=instantaneous(cfg,y,meta,context,target,on)
        b=f'boundary{phase}_';pre=f'phase{phase}_';V=meta['capacities'];n=len(V)
        kind=('pulse_start' if phase==0 and cue=='pulse' else 'division' if birth
              else 'pulse_withdrawal' if start==150. and cue=='pulse' else 'identity')
        for field,value in [('time',start),('state_before',old),('state_after',y),('kind',kind)]:
            check(label+'/'+b+field,not np.array_equal(data[b+field],value))
        for side,z,md,r in [('before',old,oldmeta,before),('after',y,meta,rhs)]:
            for field in ['signal','natural_signal','flow']:
                check(label+'/'+b+field+'_'+side,float(abs(data[b+field+'_'+side]-r[field]).max()),lim['independent_rhs'])
            for field,value in md.items():check(label+'/'+b+field+'_'+side,not np.array_equal(data[b+field+'_'+side],value))
        if birth:
            nn=len(oldmeta['capacities']);vv=V.reshape(nn,2)
            xx=y[:4*n].reshape(nn,2,4);oo=old[:4*nn].reshape(nn,4)
            check(label+'/'+b+'copied_x',not np.array_equal(xx,np.repeat(oo[:,None],2,axis=1)))
            error=max(float(abs((vv[:,:,None]*xx[:,:,:3]).sum(1)-oldmeta['capacities'][:,None]*oo[:,:3]).max()),
                float(abs((vv*y[4*n:5*n].reshape(nn,2)).sum(1)-oldmeta['capacities']*old[4*nn:5*nn]).max()))
            check(label+'/'+b+'conservation',error,lim['event_conservation'])
        times=data[pre+'times'];z=data[pre+'state'];inside=data[pre+'internal_state'];it=data[pre+'internal_times']
        expected_times=np.arange(round(start/cfg['sample_interval']),round(end/cfg['sample_interval'])+1)*cfg['sample_interval']
        check(label+'/'+pre+'times',not np.array_equal(times,expected_times))
        check(label+'/'+pre+'shape',z.shape!=(len(times),16*n) or inside.shape!=(len(it),16*n))
        check(label+'/'+pre+'accepted_clock',not(np.isfinite(it).all() and it[0]==start and it[-1]==end and (np.diff(it)>0).all()))
        for field,value in [('initial',data[pre+'initial']),('sampled',z[0]),('accepted',inside[0])]:
            check(label+'/'+pre+'initial_'+field,not np.array_equal(value,y))
        check(label+'/'+pre+'endpoints',not np.array_equal(z[-1],inside[-1]))
        for field,value in meta.items():check(label+'/'+pre+'meta/'+field,not np.array_equal(data[pre+field],value))
        expected=instantaneous(cfg,z,meta,context,target,on)
        for field in ['rhs','signal','natural_signal','flow','transport_rate','target','alpha']:
            check(label+'/'+pre+field,float(abs(data[pre+field].astype(float)-np.asarray(expected[field],float)).max()),lim['independent_rhs'])
        for field,value in expected['geometry'].items():
            actual=data[pre+'geometry_'+field]
            if field=='kind':check(label+'/'+pre+'geometry/'+field,str(actual)!=value)
            else:check(label+'/'+pre+'geometry/'+field,float(abs(actual-value).max()),lim['independent_rhs'])
        upper=physical_upper(cfg,y,meta)
        check(label+'/'+pre+'upper',float(abs(data[pre+'physical_upper']-upper).max()),lim['independent_rhs'])
        for descriptor,zz in [('sampled',z),('accepted',inside)]:
            check(label+'/'+pre+descriptor+'/finite',not np.isfinite(zz).all())
            check(label+'/'+pre+descriptor+'/physical',max(0.,float(-(zz[:,:5*n]/upper).min()),float((zz[:,:5*n]/upper-1).max())),lim['physical_box'])
            g,f=normalized_budgets(zz,meta)
            check(label+'/'+pre+descriptor+'/gene_budget',float(abs(g).max()),lim['relative_gene_budget'])
            check(label+'/'+pre+descriptor+'/ligand_budget',float(abs(f).max()),lim['relative_ligand_budget'])
            check(label+'/'+pre+descriptor+'/signed_transport',float(abs(zz[:,15*n:16*n].sum(-1)).max()),lim['transport_sum'])
            check(label+'/'+pre+descriptor+'/positive_counters',max(0.,float(-zz[:,5*n:15*n].min())),lim['physical_box'])
            check(label+'/'+pre+descriptor+'/monotone_counters',max(0.,float(-np.diff(zz[:,5*n:15*n],axis=0).min())),lim['physical_box'])
            if context=='shared':check(label+'/'+pre+descriptor+'/shared_F',float(np.ptp(zz[:,4*n:5*n],axis=-1).max()),lim['shared_spread'])
        check(label+'/'+pre+'probe_flag',bool(data[pre+'jacobian_probe_present'])!=probe)
        if probe:
            scale=np.r_[np.tile(B,n),np.full(n,cfg['common_signal'])];eps=1e-6
            d=np.zeros((5*n,16*n));d[np.arange(5*n),np.arange(5*n)]=eps*scale
            plus=instantaneous(cfg,y+d,meta,context,target,on)['rhs'][:,:5*n]
            minus=instantaneous(cfg,y-d,meta,context,target,on)['rhs'][:,:5*n]
            finite=((plus-minus)/(2*eps*scale[:,None])).T
            check(label+'/'+pre+'jacobian',float(abs(finite-data[pre+'physical_jacobian']).max()),lim['independent_jacobian'])
        parts.append(dict(times=times,state=z.copy(),meta={k:v.copy() for k,v in meta.items()},active=on))
        y=z[-1].copy();before_pulse=on
    windows=[]
    for wi,t in enumerate(cfg['readout_times']):
        phase=int(np.searchsorted(cfg['segments'][1:],t,side='left'));part=parts[phase];md=part['meta'];n=len(md['capacities'])
        hi=round((t-part['times'][0])/cfg['sample_interval']);lo=round((t-cfg['readout_window']-part['times'][0])/cfg['sample_interval'])
        z=part['state'];W=((z[hi,5*n:7*n]-z[lo,5*n:7*n])/cfg['readout_window']).reshape(n,2)
        r=instantaneous(cfg,z[hi],md,context,target,part['active'])
        row=dict(time=t,phase_index=phase,GN=W,GNRE=z[hi,:4*n].reshape(n,4),F=z[hi,4*n:5*n],state=z[hi].copy(),
                 signal=r['signal'],natural_signal=r['natural_signal'],target=r['target'],**md)
        for field,value in row.items():
            if field=='GN':check(label+f'/w{wi}_'+field,float(abs(data[f'w{wi}_'+field]-value).max()),lim['window_reconstruction'])
            else:check(label+f'/w{wi}_'+field,not np.array_equal(data[f'w{wi}_'+field],value))
        windows.append(row)
    summaries=[dict(initial=p['state'][0].copy(),meta=p['meta'],active=p['active']) for p in parts]
    return dict(task=task,windows=windows,parts=summaries,checkpoint_meta={k:data['checkpoint_'+k] for k in meta if 'checkpoint_'+k in data})


def prefix_checkpoint(data,clock,preparation,condition=0):
    meta={k:data['phase1_'+k].copy() for k in META[:5]}
    for k in ['GNR_origin','F_origin']:meta[k]=data['phase1_'+k][clock,condition,preparation].copy()
    for k in ['noise_amount','projection_amount']:meta[k]=data['phase1_'+k][clock,-1,condition,preparation].copy()
    state=data['phase1_state'][clock,-1,condition,preparation].copy()
    return dict(state=state,accepted_state=state.copy(),meta=meta,
        GN90=data['window_GN'][clock,0,condition,preparation].copy(),GN100=data['window_GN'][clock,1,condition,preparation].copy())


def daughter_normals(maternal,branch,f):
    a,b=np.asarray(maternal),np.asarray(branch)
    if a.shape!=b.shape:raise ValueError('Matched independent maternal and branch draws required')
    out=np.empty(a.shape[:-2]+(2*a.shape[-2],a.shape[-1]))
    out[...,::2,:]=np.sqrt(f)*a+np.sqrt(1-f)*b
    out[...,1::2,:]=np.sqrt(1-f)*a-np.sqrt(f)*b
    return out


def audit_prefix_draws(cfg,data,count,check,label,stochastic=True):
    n=cfg['cells'];per=round(cfg['sample_interval']/(2*cfg['fine_step']));f=cfg['division_fractions'][0]
    for bi,batch in enumerate(cfg['batches']):
        ids=np.asarray(batch['ids']);P=len(ids)
        streams=[np.random.Generator(np.random.PCG64(batch[k])) for k in ['noise_seed','bridge_seed','branch_seed','branch_bridge_seed']]
        for phase in range(2):
            pre=f'phase{phase}_';S=len(data[pre+'times'])
            for j in range(1,S):
                raw=[s.standard_normal((per,P,n,3)) if stochastic and (k<2 or phase==1) else np.zeros((per,P,n,3)) for k,s in enumerate(streams)]
                for field,value in zip(['coarse_xi','temporal_bridge','branch_xi','branch_temporal_bridge'],raw):
                    check(label+f'/draws/{bi}/{phase}/{j}/'+field,not np.array_equal(data[pre+field][j,ids],value[-1]))
                a,b,c,d=[v[-1] for v in raw]
                expected=[(a-b)/np.sqrt(2.),a]
                if phase==1 and count=='growing':expected=[daughter_normals(expected[0],(c-d)/np.sqrt(2.),f),daughter_normals(a,c,f)]
                for clock,value in enumerate(expected):check(label+f'/draws/{bi}/{phase}/{j}/{clock}',not np.array_equal(data[pre+'last_xi'][clock,j,ids],value))
                if j==1:
                    a,b,c,d=[v[0] for v in raw];expected=[(a+b)/np.sqrt(2.),a]
                    if phase==1 and count=='growing':expected=[daughter_normals(expected[0],(c+d)/np.sqrt(2.),f),daughter_normals(a,c,f)]
                    for clock,value in enumerate(expected):check(label+f'/draws/first/{bi}/{phase}/{clock}',not np.array_equal(data[pre+'first_xi'][clock,ids],value))


def audit_prefix(cfg,data,context,count,check,initial_x=None,initial_F=None,stochastic=True):
    label='prefix/'+context+'/'+count;lim=cfg['limits'];P=cfg['populations'];n0=cfg['cells'];B=bounds(cfg['parameters'])
    check(label+'/context',str(data['context'])!=context or str(data['population'])!=count)
    check(label+'/ids',not np.array_equal(data['ids'],np.arange(P)))
    dt=np.array([cfg['fine_step'],2*cfg['fine_step']])
    check(label+'/dt',not np.array_equal(data['dt'],dt));check(label+'/conditions',not np.array_equal(data['conditions'],cfg['conditions']))
    x0=np.broadcast_to(np.asarray(cfg['initial_cell'] if initial_x is None else initial_x),(P,n0,4)).copy()
    F0=np.broadcast_to(np.asarray(cfg['initial_ligand'] if initial_F is None else initial_F),(P,n0)).copy()
    initial=[initial_state(cfg,x0[i],F0[i]) for i in range(P)]
    expected_y=np.broadcast_to(np.stack([p[0] for p in initial]),(2,2,P,16*n0)).copy()
    expected_static={k:initial[0][1][k] for k in META[:5]}
    expected_origin={k:np.broadcast_to(np.stack([p[1][k] for p in initial]),(2,2)+np.stack([p[1][k] for p in initial]).shape).copy() for k in ['GNR_origin','F_origin']}
    expected_W=np.zeros((2,2,P,n0,3));expected_C=expected_W.copy()
    for phase,(start,end) in enumerate([(0.,50.),(50.,100.)]):
        pre=f'phase{phase}_';n=n0*(2 if phase==1 and count=='growing' else 1)
        if phase==1:
            oldn=n0;next_y=np.empty((2,2,P,16*n));next_W=np.empty((2,2,P,n,3));next_C=next_W.copy()
            origins={k:np.empty((2,2,P,n)+( (3,) if k=='GNR_origin' else ())) for k in ['GNR_origin','F_origin']}
            for clock in range(2):
             for ci in range(2):
              for pi in range(P):
                md={k:v.copy() for k,v in expected_static.items()}
                md.update({k:v[clock,ci,pi].copy() for k,v in expected_origin.items()})
                md.update(noise_amount=expected_W[clock,ci,pi],projection_amount=expected_C[clock,ci,pi])
                if count=='growing':yy,mm=concentration_birth(cfg,expected_y[clock,ci,pi],md)
                else:yy,mm=expected_y[clock,ci,pi].copy(),md
                next_y[clock,ci,pi]=yy;next_W[clock,ci,pi]=mm['noise_amount'];next_C[clock,ci,pi]=mm['projection_amount']
                for k in origins:origins[k][clock,ci,pi]=mm[k]
            expected_y,expected_W,expected_C=next_y,next_W,next_C
            expected_static={k:mm[k] for k in META[:5]};expected_origin=origins
        t=np.arange(round(start/cfg['sample_interval']),round(end/cfg['sample_interval'])+1)*cfg['sample_interval']
        z=data[pre+'state'];W=data[pre+'noise_amount'];C=data[pre+'projection_amount'];V=expected_static['capacities']
        check(label+'/'+pre+'times',not np.array_equal(data[pre+'times'],t))
        check(label+'/'+pre+'shape',z.shape!=(2,len(t),2,P,16*n) or W.shape!=(2,len(t),2,P,n,3) or C.shape!=W.shape)
        check(label+'/'+pre+'initial',not np.array_equal(z[:,0],expected_y))
        check(label+'/'+pre+'initial_noise',not np.array_equal(W[:,0],expected_W))
        check(label+'/'+pre+'initial_projection',not np.array_equal(C[:,0],expected_C))
        for f,v in expected_static.items():check(label+'/'+pre+'meta/'+f,not np.array_equal(data[pre+f],v))
        for f,v in expected_origin.items():check(label+'/'+pre+'meta/'+f,not np.array_equal(data[pre+f],v))
        md=dict(expected_static,**{k:v[:,None] for k,v in expected_origin.items()})
        for descriptor,zz,ww,cc in [('sampled',z,W,C),('preupdate',data[pre+'old_state'],data[pre+'old_noise_amount'],data[pre+'old_projection_amount'])]:
            check(label+'/'+pre+descriptor+'/finite',not(np.isfinite(zz).all() and np.isfinite(ww).all() and np.isfinite(cc).all()))
            x=zz[...,:4*n].reshape(zz.shape[:-1]+(n,4));F=zz[...,4*n:5*n]
            check(label+'/'+pre+descriptor+'/physical',max(0.,float(-x.min()),float((x[...,3]-1).max()),float(-F.min())),lim['physical_box'])
            g,f=normalized_budgets(zz,md,ww,cc)
            check(label+'/'+pre+descriptor+'/gene_budget',float(abs(g).max()),lim['relative_gene_budget'])
            check(label+'/'+pre+descriptor+'/ligand_budget',float(abs(f).max()),lim['relative_ligand_budget'])
            check(label+'/'+pre+descriptor+'/transport_sum',float(abs(zz[...,15*n:16*n].sum(-1)).max()),lim['transport_sum'])
            check(label+'/'+pre+descriptor+'/projection_positive',max(0.,float(-cc.min())),lim['physical_box'])
            check(label+'/'+pre+descriptor+'/positive_counters',max(0.,float(-zz[...,5*n:15*n].min())),lim['physical_box'])
            if context=='shared':check(label+'/'+pre+descriptor+'/shared_F',float(np.ptp(F,axis=-1).max()),lim['shared_spread'])
        for f in ['max_gene_budget','max_ligand_budget','max_transport_sum']:
            cap=lim[{'max_gene_budget':'relative_gene_budget','max_ligand_budget':'relative_ligand_budget','max_transport_sum':'transport_sum'}[f]]
            check(label+'/'+pre+'reported/'+f,float(data[pre+f].max()),cap)
        check(label+'/'+pre+'reported_physical',not data[pre+'all_physical'].all())
        check(label+'/'+pre+'positive_counters',max(0.,float(-z[...,5*n:15*n].min())),lim['physical_box'])
        check(label+'/'+pre+'monotone_counters',max(0.,float(-np.diff(z[...,5*n:15*n],axis=1).min())),lim['physical_box'])
        if initial_x is None:
            x=z[:,:,1,...,:4*n].reshape(2,len(t),P,n,4)
            check(label+'/'+pre+'noiseoff_root',float(abs((x-np.asarray(cfg['initial_cell']))/B).max()),lim['noiseoff_root_motion'])
            check(label+'/'+pre+'noiseoff_F',float(abs((z[:,:,1,...,4*n:5*n]-cfg['initial_ligand'])/cfg['initial_ligand']).max()),lim['noiseoff_root_motion'])
        check(label+'/'+pre+'noiseoff_noise',float(abs(W[:,:,1]).max()))
        check(label+'/'+pre+'noiseoff_projection',float(abs(C[:,:,1]).max()))
        for j in range(1,len(t)):
          for clock in range(2):
           for ci in range(2):
            step=em_step(cfg,data[pre+'old_state'][clock,j,ci],{'capacities':V},context,dt[clock],data[pre+'last_xi'][clock,j],stochastic and ci==0)
            check(label+f'/{pre}update/{j}/{clock}/{ci}/state',float(abs(step['state']-z[clock,j,ci]).max()),lim['independent_sample_update'])
            check(label+f'/{pre}update/{j}/{clock}/{ci}/noise',float(abs(data[pre+'old_noise_amount'][clock,j,ci]+step['noise']-W[clock,j,ci]).max()),lim['independent_sample_update'])
            check(label+f'/{pre}update/{j}/{clock}/{ci}/projection',float(abs(data[pre+'old_projection_amount'][clock,j,ci]+step['projection']-C[clock,j,ci]).max()),lim['independent_sample_update'])
        for clock in range(2):
            geo=geometry(cfg,V,'local')
            check(label+f'/{pre}CFL/{clock}',float((dt[clock]*(cfg['ligand_parameters']['kdf']+np.diag(geo['K'])/V)).max()),lim['local_cfl'])
            for ci in range(2):
                step=em_step(cfg,data[pre+'first_old_state'][clock,ci],{'capacities':V},context,dt[clock],data[pre+'first_xi'][clock],stochastic and ci==0)
                check(label+f'/{pre}first/{clock}/{ci}/old',not np.array_equal(data[pre+'first_old_state'][clock,ci],z[clock,0,ci]))
                check(label+f'/{pre}first/{clock}/{ci}/update',float(abs(step['state']-data[pre+'first_new_state'][clock,ci]).max()),lim['independent_sample_update'])
        steps=np.rint((end-start)/dt).astype(int)
        check(label+'/'+pre+'steps',not np.array_equal(data[pre+'steps'],steps))
        classes=np.unique(V);counts=np.array([(V==v).sum() for v in classes])
        check(label+'/'+pre+'classes',not np.array_equal(data[pre+'class_capacities'],classes) or not np.array_equal(data[pre+'class_counts'],counts))
        check(label+'/'+pre+'class_hit_sum',not np.array_equal(data[pre+'class_hits'].sum(-2),data[pre+'hits']))
        check(label+'/'+pre+'class_correction_sum',float(abs((data[pre+'class_correction'].sum(-2)-data[pre+'correction'])/((end-start)*n*B)).max()),lim['independent_sample_update'])
        check(label+'/'+pre+'weighted_hit_sum',float(abs((np.sum(data[pre+'class_hits']*classes[:,None],axis=-2)-data[pre+'weighted_hits'])/(steps[:,None,None,None]*V.sum())).max()),lim['independent_sample_update'])
        check(label+'/'+pre+'weighted_correction_sum',float(abs((np.sum(data[pre+'class_correction']*classes[:,None],axis=-2)-data[pre+'weighted_correction'])/((end-start)*V.sum()*B)).max()),lim['independent_sample_update'])
        produced_projection=(C[:,-1]-C[:,0]).sum(-2)
        check(label+'/'+pre+'projection_amount_receipt',float(abs((produced_projection-data[pre+'weighted_correction'][...,:3])/((end-start)*V.sum()*B[:3])).max()),lim['independent_sample_update'])
        for clock in range(2):
            check(label+f'/{pre}projection_hits/{clock}',float((data[pre+'hits'][clock]/(steps[clock]*n)).max()),lim['projection_hit_fraction'])
            check(label+f'/{pre}projection_rate/{clock}',float((data[pre+'correction'][clock]/((end-start)*n*B)).max()),lim['normalized_projection_rate'])
            check(label+f'/{pre}weighted_projection_hits/{clock}',float((data[pre+'weighted_hits'][clock]/(steps[clock]*V.sum())).max()),lim['projection_hit_fraction'])
            check(label+f'/{pre}weighted_projection_rate/{clock}',float((data[pre+'weighted_correction'][clock]/((end-start)*V.sum()*B)).max()),lim['normalized_projection_rate'])
            check(label+f'/{pre}class_projection_hits/{clock}',float((data[pre+'class_hits'][clock]/(steps[clock]*counts[:,None])).max()),lim['projection_hit_fraction'])
            check(label+f'/{pre}class_projection_rate/{clock}',float((data[pre+'class_correction'][clock]/((end-start)*counts[:,None]*B)).max()),lim['normalized_projection_rate'])
        expected_y=z[:,-1].copy();expected_W=W[:,-1].copy();expected_C=C[:,-1].copy()
    n=len(expected_static['capacities']);phase1=data['phase1_state'];times=data['phase1_times'];windows=[]
    for wi,t in enumerate(cfg['prefix_readout_times']):
        hi=round((t-50)/cfg['sample_interval']);lo=round((t-cfg['readout_window']-50)/cfg['sample_interval'])
        W=((phase1[:,hi,...,5*n:7*n]-phase1[:,lo,...,5*n:7*n])/cfg['readout_window']).reshape(2,2,P,n,2)
        block=data['phase1_block_GN'][:,lo+1:hi+1].mean(1)
        check(label+f'/window/{wi}/quad',float(abs(W-data['window_GN'][:,wi]).max()),lim['window_reconstruction'])
        check(label+f'/window/{wi}/block',float(abs(block-data['window_GN'][:,wi]).max()),lim['window_reconstruction'])
        windows.append(W)
    audit_prefix_draws(cfg,data,count,check,label,stochastic)
    obs=prefix_observation(cfg,data);fraction=(obs['capacities']/expected_static['capacities'].sum()).mean(-2)
    check(label+'/paired_capacity_bands',float(abs(fraction[0]-fraction[1]).max()),lim['fine_coarse_band_fraction'])
    mean=((data['window_GN']/B[:2])*expected_static['capacities'][:,None]).sum(-2).mean(-2)/expected_static['capacities'].sum()
    check(label+'/paired_mean_GN',float(abs(mean[0]-mean[1]).max()),lim['fine_coarse_mean_GN'])
    check(label+'/paired_opposition_fraction',float(abs(obs['opposing'][0].mean(-1)-obs['opposing'][1].mean(-1)).max()),lim['retained_fraction_step_difference'])
    return dict(windows=np.stack(windows,axis=1),capacities=expected_static['capacities'])


def prefix_observation(cfg,data):
    W=data['window_GN'];B=bounds(cfg['parameters']);code=bands(W,B);V=data['phase1_capacities']
    capacity=np.stack([np.sum(V*(code==k),axis=-1) for k in range(4)],-1)
    opposing=np.all(np.all(capacity[...,:2]>=2,axis=-1),axis=1)
    target,_=targets_from_windows(cfg,W[:,0,0],W[:,1,0]);family=[]
    for a in np.unique(data['phase1_ancestor']):
        take=data['phase1_ancestor']==a;weights=V[take]/V[take].sum();u=W[...,take,:]
        avg=np.sum(u*weights[:,None],axis=-2)
        family.append(np.sum((u-avg[...,None,:])**2*weights[:,None],axis=-2))
    rows=[]
    for clock in range(2):
      for ci,condition in enumerate(cfg['conditions']):
        flag=opposing[clock,ci]
        rows.append(dict(context=str(data['context']),population=str(data['population']),source_clock=clock,
            condition=condition,preparations=cfg['populations'],capacity_opposing_count=int(flag.sum()),
            capacity_opposing_ids=np.flatnonzero(flag).tolist(),target_available_count=int((target>=0).sum()) if ci==0 else None,
            capacity_band_totals=capacity[clock,:,ci].sum(1).tolist(),
            raw_band_counts=[[int((code[clock,wi,ci]==k).sum()) for k in range(4)] for wi in range(2)]))
    different=np.argwhere(code[0]!=code[1])
    return dict(codes=code,capacities=capacity,opposing=opposing,targets=target,
        family_dispersion=np.stack(family,axis=-2),rows=rows,total_capacity=float(V.sum()),
        maximum_individual_normalized_GN_clock_difference=float(abs((W[0]-W[1])/B[:2]).max()),
        individual_clock_mismatches=[dict(window=cfg['prefix_readout_times'][w],condition=cfg['conditions'][c],
            preparation=int(p),cell=int(a),fine_code=int(code[0,w,c,p,a]),coarse_code=int(code[1,w,c,p,a])) for w,c,p,a in different])


def marker_regeneration(case,wi,marker):
    w=case['windows'][wi];n=len(w['capacities']);P=w['state'][7*n:10*n].reshape(n,3)[:,marker]
    new150=P-w['production_origin150'][:,marker];new125=P-w['production_origin125'][:,marker]
    s100=w['marker_amount100'][:,marker];s125=w['marker_amount125'][:,marker];s150=w['marker_amount150'][:,marker]
    return dict(new150=new150,new125=new125,stock100=s100,stock125=s125,stock150=s150,
        ratio150=new150/np.maximum(np.maximum(s100,s150),1e-300),ratio125=new125/np.maximum(s125,1e-300))


def case_pair_observation(cfg,prefix,pi,clock,sham,pulse):
    B=bounds(cfg['parameters']);lim=cfg['limits'];task=pulse['task'];target=int(task['target_parent']);eligible=target>=0
    p,s=pulse['windows'],sham['windows'];mask=p[0]['target'];pc=np.stack([bands(w['GN'],B) for w in p]);sc=np.stack([bands(w['GN'],B) for w in s])
    delta=(p[0]['GN']-s[0]['GN'])/B[:2];gnrms=np.sqrt(np.mean(delta**2,axis=-1))
    distance=np.stack([np.sqrt(np.mean(((a['GNRE']-b['GNRE'])/B)**2,axis=-1)) for a,b in zip(p,s)])
    def every(x):return bool(eligible and mask.any() and np.asarray(x)[mask].all())
    opposing=every((pc[0]==0)&(gnrms>=lim['response_floor'])&(delta[:,0]<=-lim['response_floor'])&(delta[:,1]>=lim['response_floor']))
    g150=every(sc[0]==1);glate=every(np.all(sc[1:]==1,axis=0));effective=opposing and g150
    bandreturn=effective and glate and every(np.all(pc[1:]==1,axis=0))
    profilereturn=bandreturn and every(np.all(distance[1:]<=lim['return_distance'],axis=0))
    nlate=effective and glate and every(np.all(pc[1:]==0,axis=0))
    regeneration={name:[marker_regeneration(pulse,w,j) for w in [1,2]] for name,j in [('G',0),('N',1)]}
    regen={name:all(every((r['ratio150']>=lim['new_production_ratio'])&(r['ratio125']>=lim['new_production_ratio'])) for r in rr) for name,rr in regeneration.items()}
    recovered=bool(profilereturn and regen['G']);persistent=bool(nlate and regen['N'])
    fixed=[];neighborN=False;aligned=False;neighbor_dist=[]
    if eligible and task['context']=='local':
        md={k:prefix['phase1_'+k] for k in META[:5]};fixed=list(dict.fromkeys(freeze_external_neighbors(md,target).tolist()))
        neighbors=np.isin(p[0]['challenge_parent_index'],fixed)
        pre=bands(prefix['window_GN'][clock,:,0,pi],B)
        neighborN=bool(fixed and neighbors.any() and (pre[:,fixed]==0).all() and (pc[1:,neighbors]==0).all())
        closeness=[]
        for wi in [1,2]:
            if neighbors.any():
                average=np.average(p[wi]['GNRE'][neighbors],axis=0,weights=p[wi]['capacities'][neighbors])
                ds=np.sqrt(np.mean(((p[wi]['GNRE']-average)/B)**2,axis=-1));neighbor_dist.append(ds[mask].tolist())
                closeness.append(every(distance[wi]-ds>=lim['response_floor']))
            else:neighbor_dist.append([]);closeness.append(False)
        aligned=bool(persistent and neighborN and all(closeness))
    raw={name:[{k:np.asarray(v)[mask].tolist() for k,v in r.items()} for r in rr] for name,rr in regeneration.items()}
    category=('no_prefix_target' if not eligible else 'ineffective_or_noncausal_instruction' if not effective else
              'regenerated_G_recovery' if recovered else 'persistent_regenerated_N' if persistent else 'mixed_or_unresolved')
    return dict(context=task['context'],population=task['population'],source_clock=clock,preparation=pi,
        target_parent=target,target_descendants=np.flatnonzero(mask).tolist(),eligible=eligible,opposing_response=opposing,
        sham_G150=g150,sham_G_late=glate,sham150_loss=eligible and not g150,late_sham_loss=eligible and not glate,
        effective_instruction=effective,original_band_late=every(np.all(pc[1:]==1,axis=0)),
        opposite_band_late=every(np.all(pc[1:]==0,axis=0)),band_return=bandreturn,profile_return=profilereturn,
        regenerated_G=regen['G'] and eligible,regenerated_N=regen['N'] and eligible,recovered=recovered,
        persistent_instruction=persistent,category=category,target_codes_pulse=pc[:,mask].tolist(),
        target_codes_sham=sc[:,mask].tolist(),target_normalized_GN_delta150=delta[mask].tolist(),
        target_GN_RMS150=gnrms[mask].tolist(),target_GNRE_distances=distance[:,mask].tolist(),regeneration=raw,
        fixed_neighbor_current_indices=fixed,neighbor_N_prefix_and_late=neighborN,context_alignment=aligned,
        neighbor_GNRE_distances=neighbor_dist,
        context_alignment_interpretation='Descriptive alignment only; internal instruction memory and causal neighbor support are not separated.')


def paired_effects(cfg,rows):
    lookup={(r['context'],r['population'],r['source_clock'],r['solver'],r['preparation']):r for r in rows}
    terms=[('growing-minus-undivided/shared', [('shared','growing',1),('shared','undivided',-1)]),
        ('growing-minus-undivided/local',[('local','growing',1),('local','undivided',-1)]),
        ('local-minus-shared/undivided',[('local','undivided',1),('shared','undivided',-1)]),
        ('local-minus-shared/growing',[('local','growing',1),('shared','growing',-1)]),
        ('interaction',[('local','growing',1),('local','undivided',-1),('shared','growing',-1),('shared','undivided',1)])]
    effects=[];mismatch=0
    for outcome in ['recovered','persistent_instruction']:
      for name,weights in terms:
        numerical=[];decisions=[]
        for clock in range(2):
          for solver in cfg['solvers']:
            delta=np.zeros(cfg['populations'])
            for context,count,sign in weights:
                delta+=sign*np.asarray([lookup[context,count,clock,solver,pi][outcome] for pi in range(cfg['populations'])],float)
            mean=float(delta.mean());se=float(delta.std(ddof=1)/np.sqrt(len(delta))) if len(delta)>1 else 0.
            resolved=bool(abs(mean)>=cfg['limits']['effect_floor'] and abs(mean)>2*se);decision=int(np.sign(mean)) if resolved else 0
            decisions.append(decision)
            numerical.append(dict(source_clock=clock,solver=solver,preparations=len(delta),paired_differences=delta.tolist(),
                paired_mean=mean,paired_standard_error=se,resolved=resolved,direction=decision))
        same=len(set(decisions))==1;mismatch+=int(not same)
        effects.append(dict(outcome=outcome,contrast=name,numerical=numerical,resolved_all=bool(same and decisions[0]),
            direction=decisions[0] if same else None,
            interpretation='Unresolved is not equivalence; all24 unconditional yields, with possibly different prefix risk sets.'))
    return effects,mismatch


def observations(cfg,prefixes,collected):
    pp={f'{c}-{n}':prefix_observation(cfg,z) for (c,n),z in prefixes.items()};rows=[]
    for (context,count),prefix in prefixes.items():
      for clock in range(2):
       for solver in cfg['solvers']:
        for pi in range(cfg['populations']):
            sham=collected[context,count,clock,pi,'sham',solver];pulse=collected[context,count,clock,pi,'pulse',solver]
            row=case_pair_observation(cfg,prefix,pi,clock,sham,pulse)
            formed=bool(pp[f'{context}-{count}']['opposing'][clock,0,pi])
            row.update(prefix_opposing=formed,formation_to_recovery=formed and row['recovered'],
                formation_to_persistent_instruction=formed and row['persistent_instruction'])
            rows.append(dict(row,solver=solver))
    grouped=[];fields=['prefix_opposing','eligible','opposing_response','effective_instruction','sham150_loss','late_sham_loss',
        'original_band_late','opposite_band_late','band_return','profile_return','recovered','persistent_instruction',
        'formation_to_recovery','formation_to_persistent_instruction','context_alignment']
    for context in cfg['contexts']:
     for count in cfg['counts']:
      for clock in range(2):
       for solver in cfg['solvers']:
        group=[r for r in rows if (r['context'],r['population'],r['source_clock'],r['solver'])==(context,count,clock,solver)]
        grouped.append(dict(context=context,population=count,source_clock=clock,solver=solver,preparations=len(group),
            **{f+'_count':sum(r[f] for r in group) for f in fields},**{f+'_ids':[r['preparation'] for r in group if r[f]] for f in fields},
            categories={f:sum(r['category']==f for r in group) for f in ['no_prefix_target','ineffective_or_noncausal_instruction','regenerated_G_recovery','persistent_regenerated_N','mixed_or_unresolved']}))
    effects,disagreement=paired_effects(cfg,rows);bad=[]
    categorical=['eligible','opposing_response','sham_G150','sham_G_late','effective_instruction','band_return','profile_return','recovered','persistent_instruction','context_alignment','category']
    for context in cfg['contexts']:
     for count in cfg['counts']:
      for pi in range(cfg['populations']):
        group=[r for r in rows if (r['context'],r['population'],r['preparation'])==(context,count,pi)]
        different=[f for f in categorical if any(r[f]!=group[0][f] for r in group)]
        if different:bad.append(dict(context=context,population=count,preparation=pi,fields=different))
    serial={k:{f:v for f,v in p.items() if f not in ['codes','capacities','opposing','targets','family_dispersion']} for k,p in pp.items()}
    return dict(prefix_observations=serial,rows=rows,grouped_rows=grouped,prespecified_effects=effects,
        target_response_disagreements=bad,paired_effect_decision_disagreements=disagreement,
        claim_boundary=('New independent chemical streams start at the same prescribed root. ' if cfg.get('cohort',{}).get('kind')=='independent'
            else 'New growing-graph trajectories reuse the24 existing chemical streams. ')+
            'No3D motion, independent zygote histories or named biological identities; ineffective cues cannot establish resistance or autonomy.')


def audit_reference(cfg,data,context,count,solver,check):
    label='reference/'+context+'/'+count+'/'+solver;lim=cfg['limits'];n0=cfg['cells']
    wave=1+.2*(-1.)**np.arange(n0);x=np.asarray(cfg['initial_cell'])*wave[:,None]
    F=cfg['initial_ligand']*(wave if context=='local' else np.ones(n0));y,meta=initial_state(cfg,x,F)
    for f,v in [('state',y),('GNRE',x),('F',F),*meta.items()]:check(label+'/initial_'+f,not np.array_equal(data['initial_'+f],v))
    for f,v in [('context',context),('population',count),('solver',solver)]:check(label+'/'+f,str(data[f])!=v)
    for phase,(start,end) in enumerate([(0.,50.),(50.,100.)]):
        if phase:
            old=y.copy();oldmeta={k:v.copy() for k,v in meta.items()}
            if count=='growing':y,meta=concentration_birth(cfg,y,meta)
            for f,v in [('time',50.),('state_before',old),('state_after',y),('kind','division' if count=='growing' else 'identity')]:
                check(label+'/boundary0_'+f,not np.array_equal(data['boundary0_'+f],v))
            for side,md in [('before',oldmeta),('after',meta)]:
                for f,v in md.items():check(label+'/boundary0_'+f+'_'+side,not np.array_equal(data['boundary0_'+f+'_'+side],v))
        p=f'phase{phase}_';n=len(meta['capacities']);t=data[p+'times'];z=data[p+'state'];inside=data[p+'internal_state'];it=data[p+'internal_times']
        expected=np.arange(round(start/cfg['sample_interval']),round(end/cfg['sample_interval'])+1)*cfg['sample_interval']
        check(label+'/'+p+'times',not np.array_equal(t,expected))
        check(label+'/'+p+'shape',z.shape!=(len(t),16*n) or inside.shape!=(len(it),16*n))
        check(label+'/'+p+'accepted_clock',not(np.isfinite(it).all() and it[0]==start and it[-1]==end and (np.diff(it)>0).all()))
        for f,v in [('sampled',z[0]),('accepted',inside[0]),('stored',data[p+'initial'])]:check(label+'/'+p+'initial/'+f,not np.array_equal(v,y))
        check(label+'/'+p+'endpoints',not np.array_equal(z[-1],inside[-1]))
        for f,v in meta.items():check(label+'/'+p+'meta/'+f,not np.array_equal(data[p+f],v))
        rate=instantaneous(cfg,z,meta,context)
        for f in ['rhs','signal','natural_signal','flow']:check(label+'/'+p+f,float(abs(data[p+f]-rate[f]).max()),lim['independent_rhs'])
        for f,v in rate['geometry'].items():
            if f=='kind':check(label+'/'+p+'geometry/'+f,str(data[p+'geometry_'+f])!=v)
            else:check(label+'/'+p+'geometry/'+f,float(abs(data[p+'geometry_'+f]-v).max()),lim['independent_rhs'])
        upper=physical_upper(cfg,y,meta);check(label+'/'+p+'upper',float(abs(data[p+'physical_upper']-upper).max()),lim['independent_rhs'])
        for descriptor,zz in [('sampled',z),('accepted',inside)]:
            check(label+'/'+p+descriptor+'/finite',not np.isfinite(zz).all())
            check(label+'/'+p+descriptor+'/physical',max(0.,float(-(zz[:,:5*n]/upper).min()),float((zz[:,:5*n]/upper-1).max())),lim['physical_box'])
            g,f=normalized_budgets(zz,meta)
            check(label+'/'+p+descriptor+'/gene_budget',float(abs(g).max()),lim['relative_gene_budget'])
            check(label+'/'+p+descriptor+'/ligand_budget',float(abs(f).max()),lim['relative_ligand_budget'])
            check(label+'/'+p+descriptor+'/transport_sum',float(abs(zz[:,15*n:16*n].sum(-1)).max()),lim['transport_sum'])
            check(label+'/'+p+descriptor+'/positive_counters',max(0.,float(-zz[:,5*n:15*n].min())),lim['physical_box'])
            check(label+'/'+p+descriptor+'/monotone_counters',max(0.,float(-np.diff(zz[:,5*n:15*n],axis=0).min())),lim['physical_box'])
        y=z[-1].copy()
    check(label+'/checkpoint_state',not np.array_equal(data['checkpoint_state'],y) or not np.array_equal(data['checkpoint_accepted_state'],y))
    for f,v in meta.items():check(label+'/checkpoint_'+f,not np.array_equal(data['checkpoint_'+f],v))
    for t in [90.,100.]:
        hi=round((t-50)/cfg['sample_interval']);lo=round((t-10-50)/cfg['sample_interval'])
        GN=((z[hi,5*n:7*n]-z[lo,5*n:7*n])/10).reshape(n,2)
        check(label+'/GN'+str(int(t)),float(abs(data['GN'+str(int(t))]-GN).max()),lim['window_reconstruction'])


def check_prefix_merge(cfg,root,context,count,data,check):
    axes={f:3 for f in ['state','old_state','noise_amount','projection_amount','old_noise_amount','old_projection_amount','block_GN']}
    axes.update({f:2 for f in ['GNR_origin','F_origin','first_old_state','first_new_state','hits','correction','weighted_hits','weighted_correction','upper_hits','class_hits','class_correction']})
    axes.update(first_xi=1,last_xi=2,coarse_xi=1,temporal_bridge=1,branch_xi=1,branch_temporal_bridge=1)
    offset=0;extrema={};label='merge/'+context+'/'+count
    for bi,batch in enumerate(cfg['batches']):
        z=load_npz(Path(root)/f'prefix-{context}-{count}-batch-{bi}.npz');size=len(batch['ids'])
        check(label+f'/{bi}/fields',set(z)!=set(data));check(label+f'/{bi}/ids',not np.array_equal(z['ids'],batch['ids']))
        for f,v in z.items():
            phase=f.startswith(('phase0_','phase1_'));name=f.split('_',1)[1] if phase else f
            axis=axes.get(name) if phase else (0 if f=='ids' else 3 if f=='window_GN' else None)
            if axis is not None:
                idx=[slice(None)]*data[f].ndim;idx[axis]=slice(offset,offset+size)
                check(label+f'/{bi}/'+f,not np.array_equal(data[f][tuple(idx)],v))
            elif name.startswith('max_') or name=='all_physical':
                if bi==0:extrema[f]=v.copy()
                elif name=='all_physical':extrema[f]&=v
                else:extrema[f]=np.maximum(extrema[f],v)
            else:check(label+f'/{bi}/'+f,not np.array_equal(data[f],v))
        offset+=size
    for f,v in extrema.items():check(label+'/'+f,not np.array_equal(data[f],v))


def case_tasks(cfg,targets):
    return [dict(context=c,population=n,source_clock=clock,pi=pi,cue=cue,solver=s,
                 target_parent=int(targets[c,n][pi]),key=f'{c}-{n}-r{clock}-p{pi:02d}-{cue}-{s}')
        for c in cfg['contexts'] for n in cfg['counts'] for clock in range(2) for pi in range(cfg['populations']) for cue in cfg['cues'] for s in cfg['solvers']]


def audit_outputs(cfg,root,check,stochastic_prefix=True):
    root=Path(root);lim=cfg['limits'];result=json.loads((root/'result.json').read_text());prefixes={};targets={}
    initial=load_npz(root/'initial0.npz')
    for f,v in [('ids',np.arange(cfg['populations'])),('GNRE',np.broadcast_to(cfg['initial_cell'],(cfg['populations'],cfg['cells'],4))),
                ('F',np.full((cfg['populations'],cfg['cells']),cfg['initial_ligand'])),('capacities',np.ones(cfg['cells']))]:
        check('initial0/'+f,not np.array_equal(initial[f],v))
    records={r['batch']:r for r in result['prefix_batches']}
    check('prefix/batch_coverage',len(records)!=len(result['prefix_batches']) or set(records)!=set(range(len(cfg['batches']))))
    for bi,row in records.items():
        check(f'prefix/batch/{bi}/ids',row['ids']!=cfg['batches'][bi]['ids'])
        check(f'prefix/batch/{bi}/complete',not row['complete'] or row['time']!=100.)
        names={f'prefix-{c}-{n}-batch-{bi}.npz' for c in cfg['contexts'] for n in cfg['counts']}
        check(f'prefix/batch/{bi}/files',set(row['files'])!=names)
        for f,pin in row['files'].items():check('prefix/batch/hash/'+f,sha(root/f)!=pin)
    for c in cfg['contexts']:
     for n in cfg['counts']:
        z=load_npz(root/f'prefix-{c}-{n}.npz');prefixes[c,n]=z
        check_prefix_merge(cfg,root,c,n,z,check);audit_prefix(cfg,z,c,n,check,stochastic=stochastic_prefix)
        targets[c,n]=prefix_observation(cfg,z)['targets']
    for c in cfg['contexts']:
        a,b=[prefixes[c,n] for n in cfg['counts']]
        for f in a:
            if f.startswith('phase0_'):check('prefix/shared_first_half/'+c+'/'+f,not np.array_equal(a[f],b[f]))
    targetfile=load_npz(root/'targets100.npz')
    check('target/fields',set(targetfile)!={f'{c}-{n}' for c,n in targets})
    for (c,n),v in targets.items():check('target/'+c+'/'+n,not np.array_equal(targetfile[c+'-'+n],v))
    refs=json.loads((root/'reference_index.json').read_text());index={(r['context'],r['population'],r['solver']):r for r in refs}
    check('reference/coverage',len(refs)!=len(index) or set(index)!={(c,n,s) for c in cfg['contexts'] for n in cfg['counts'] for s in cfg['solvers']})
    B=bounds(cfg['parameters'])
    for c in cfg['contexts']:
     for n in cfg['counts']:
        numerical={};det=load_npz(root/f'deterministic-{c}-{n}.npz');small=dict(cfg,populations=1,batches=[dict(cfg['batches'][0],ids=[0])])
        wave=1+.2*(-1.)**np.arange(cfg['cells']);xx=np.asarray(cfg['initial_cell'])*wave[:,None]
        FF=cfg['initial_ligand']*(wave if c=='local' else np.ones(cfg['cells']))
        audit_prefix(small,det,c,n,check,initial_x=xx,initial_F=FF,stochastic=False)
        for solver in cfg['solvers']:
            row=index[c,n,solver];filename=f'reference-{c}-{n}-{solver}.npz'
            check('reference/file/'+filename,row['file']!=filename or row['sha256']!=sha(root/filename))
            check('reference/segments/'+filename,len(row['segments'])!=2 or any(not(r['success'] and r['reached_end']) for r in row['segments']))
            z=load_npz(root/filename);audit_reference(cfg,z,c,n,solver,check);numerical[solver]=z
            nn=len(z['checkpoint_capacities']);scale=np.r_[np.tile(B,nn),np.full(nn,cfg['initial_ligand'])]
            for clock in range(2):check(f'reference/{c}/{n}/{solver}/{clock}/Euler_endpoint',float(abs((det['phase1_state'][clock,-1,0,0,:5*nn]-z['checkpoint_state'][:5*nn])/scale).max()),lim['reference_endpoint'])
        a,b=numerical.values()
        for phase in range(2):
            nn=len(a[f'phase{phase}_capacities']);scale=np.r_[np.tile(B,nn),np.full(nn,cfg['initial_ligand'])]
            check(f'reference/{c}/{n}/{phase}/solver_path',float(abs((a[f'phase{phase}_state'][:,:5*nn]-b[f'phase{phase}_state'][:,:5*nn])/scale).max()),lim['reference_solver_difference'])
    qualification=json.loads((root/'prefix_qualification.json').read_text())
    check_reported_gates(check,'prefix/reported_checks',qualification['checks'])
    check('prefix/qualification_truth',qualification['numerical_pass']!=all(g['passed'] for g in qualification['checks']))
    check('prefix/qualification_pass',not qualification['numerical_pass'] or not qualification['complete'])
    tasks=case_tasks(cfg,targets);compare(check,'tasks',json.loads((root/'tasks.json').read_text()),clean(tasks))
    receipts=json.loads((root/'case_index.json').read_text());rows={r['key']:r for r in receipts}
    check('suffix/coverage',len(rows)!=len(receipts) or set(rows)!={t['key'] for t in tasks})
    check('suffix/file_coverage',{p.stem for p in (root/'cases').glob('*.npz')}!={t['key'] for t in tasks})
    collected={};paired={}
    for task in tasks:
        key=task['key'];row=rows[key];filename='cases/'+key+'.npz';z=load_npz(root/filename)
        for f,v in task.items():check('suffix/record/'+key+'/'+f,row[f]!=v)
        check('suffix/record/'+key+'/file',row['file']!=filename or row['sha256']!=sha(root/filename))
        check('suffix/record/'+key+'/segments',len(row['segments'])!=3 or any(not(r['success'] and r['reached_end']) for r in row['segments']))
        c,n,clock,pi,cue,solver=[task[k] for k in ['context','population','source_clock','pi','cue','solver']]
        source=prefix_checkpoint(prefixes[c,n],clock,pi)
        collected[c,n,clock,pi,cue,solver]=audit_suffix_case(cfg,source,task,z,check,probe=clock==0 and pi==0)
        pairkey=c,n,clock,pi,cue
        if solver=='BDF':
            paired[pairkey]={f'phase{p}_state':z[f'phase{p}_state'][:,:5*len(z[f'phase{p}_capacities'])].copy() for p in range(3)}
            paired[pairkey].update({f'w{w}_GN':z[f'w{w}_GN'].copy() for w in range(3)})
        else:
            other=paired.pop(pairkey)
            for p in range(3):
                nn=len(z[f'phase{p}_capacities']);scale=np.r_[np.tile(B,nn),np.full(nn,cfg['initial_ligand'])]
                check('suffix/'+key+f'/phase{p}_solver_path',float(abs((z[f'phase{p}_state'][:,:5*nn]-other[f'phase{p}_state'])/scale).max()),lim['solver_path'])
            for w in range(3):check('suffix/'+key+f'/w{w}_solver_window',float(abs((z[f'w{w}_GN']-other[f'w{w}_GN'])/B[:2]).max()),lim['solver_window'])
    check('suffix/solver_pairs_complete',bool(paired));independent=observations(cfg,prefixes,collected)
    for f,v in independent.items():compare(check,'reported/'+f,result[f],clean(v),1e-10)
    check('target/response_agreement',len(independent['target_response_disagreements']),lim['target_decision_disagreements'])
    check('effects/decision_agreement',independent['paired_effect_decision_disagreements'],lim['paired_effect_decision_disagreements'])
    for f,v in [('reference_count',len(index)),('suffix_cases',len(tasks)),('segments',3*len(tasks)),('preparations',cfg['populations'])]:check('reported/'+f,result[f]!=v)
    check('registered/path_bound',len(tasks)!=cfg['maximum_case_paths'] or 3*len(tasks)!=cfg['maximum_segments'])
    new=cfg['populations'] if cfg.get('cohort',{}).get('kind')=='independent' else 0
    check('reported/new_preparations',result['new_independent_preparations']!=new);check('reported/new_histories',result['new_developmental_histories']!=0)
    check_reported_gates(check,'reported/checks',result['checks'])
    check('reported/numerical_truth',bool(result['numerical_pass'])!=all(r['passed'] for r in result['checks']))
    check('reported/numerical_pass',not result['numerical_pass']);check('reported/complete',not result['complete'])
    check('reported/version',result['version']!=cfg['version'])
    return dict(prefix_observations=independent['prefix_observations'],grouped_rows=independent['grouped_rows'],
                prespecified_effects=independent['prespecified_effects'],case_count=len(tasks),reference_count=len(index))


def provenance(cfg,root,check):
    root=Path(root);repo=Path(__file__).resolve().parents[2];paths=cfg['registration_paths'];cohort=cfg['cohort']
    check('provenance/registration_paths',set(paths)!={'protocol','precheck','method'})
    for value in paths.values():
        if Path(value).is_absolute() or '..' in Path(value).parts:raise ValueError('Registration paths must be repository relative')
    required={'embryo/growing_identity_prefix.py','embryo/growing_identity_challenge.py',
        'benchmarks/stage_response/growing_identity_challenge.py','benchmarks/stage_response/growing_identity_challenge_readouts.py',
        'benchmarks/stage_response/growing_identity_challenge_audit.py','benchmarks/stage_response/growing_identity_challenge_precheck.py',
        'benchmarks/stage_response/growing_identity_challenge_plot.py','tests/test_growing_identity_prefix.py',
        'tests/test_growing_identity_challenge.py','tests/test_growing_identity_challenge_runner.py',
        'tests/test_growing_identity_challenge_audit.py','tests/test_growing_identity_challenge_integration.py',
        'tests/test_growing_identity_challenge_workflow.py','embryo/communication_formation.py','embryo/growing_local_transport.py',
        'embryo/fresh_identity_formation.py','embryo/identity_state_map.py','embryo/progenitor_formation.py',
        'embryo/formation_feedback_control.py','embryo/noise_formation.py','embryo/identity_common_garden.py','embryo/tristable.py',
        'benchmarks/stage_response/communication_identity_audit.py','benchmarks/stage_response/source_snapshot.py',*paths.values()}
    sources=json.loads((root/'sources.json').read_text());receipt=json.loads((root/'precheck.json').read_text())
    check('provenance/source_coverage',set(sources)!=required)
    for name,pin in sources.items():
        if Path(name).is_absolute() or '..' in Path(name).parts:raise ValueError('Frozen source path must be relative')
        check('provenance/current/'+name,sha(repo/name)!=pin);check('provenance/snapshot/'+name,sha(root/'source'/name)!=pin)
    check('provenance/registration',sha(root/'registration.json')!=sources[paths['protocol']])
    check('provenance/precheck/frozen',sha(root/'precheck.json')!=sources[paths['precheck']])
    check('provenance/precheck/protocol',receipt['protocol_sha256']!=sha(root/'registration.json'))
    check('provenance/precheck/pass',not receipt['passed'])
    check('provenance/precheck/no_solves',receipt['new_integrations']!=0 or receipt['new_root_searches']!=0)
    check_reported_gates(check,'provenance/precheck/gates',receipt['checks'])
    check('provenance/precheck/source_coverage',set(receipt['scientific_source_hashes'])!=required-{paths['precheck']})
    for name,pin in receipt['scientific_source_hashes'].items():check('provenance/precheck/source/'+name,sha(repo/name)!=pin)
    compare(check,'provenance/precheck/reference_pins',receipt['reference_pins'],{k:v['hashes'] for k,v in cfg['references'].items()})
    independent=cohort['kind']=='independent';new=cfg['populations'] if independent else 0
    check('provenance/cohort_kind',cohort['kind'] not in ['independent','reused_maternal'])
    check('provenance/cohort_units',cohort['new_independent_preparations']!=new)
    expected={'fresh','feedback_recovery'}|({'growing_challenge'} if independent else set())
    check('provenance/parent_coverage',set(cfg['references'])!=expected)
    counts={};oldcounts={}
    for label,ref in cfg['references'].items():
        base=Path(ref['root']);manifest=json.loads((base/'manifest.json').read_text())['files']
        check('provenance/'+label+'/manifest_pin','manifest.json' not in ref['hashes'])
        files={name:(value['sha256'] if isinstance(value,dict) else value) for name,value in manifest.items()}
        for name,pin in ref['hashes'].items():
            if name in files:check('provenance/'+label+'/pin_agreement/'+name,files[name]!=pin)
            files[name]=pin
        for name,pin in files.items():
            if Path(name).is_absolute() or '..' in Path(name).parts:raise ValueError('Unsafe parent file path')
            check('provenance/'+label+'/inventory/'+name,sha(base/name)!=pin)
        counts[label]=dict(manifest_entries=len(manifest),unique_files=len(files),manifest_sha256=sha(base/'manifest.json'))
        compare(check,'provenance/precheck/inventory/'+label,receipt['parent_inventories'][label],counts[label])
        rr,aa,vv=[json.loads((base/f).read_text()) for f in ['result.json','independent_audit.json','verification.json']]
        check('provenance/'+label+'/qualified',not reference_qualified(label,rr,aa,vv))
        old=json.loads((base/'sources.json').read_text());oldcounts[label]=len(old)
        for name,pin in old.items():check('provenance/'+label+'/frozen_live/'+name,sha(repo/name)!=pin)
    compare(check,'provenance/precheck/old_source_counts',receipt['prior_frozen_source_counts'],oldcounts)
    fresh=json.loads((Path(cfg['references']['fresh']['root'])/'registration.json').read_text())
    for f in ['parameters','ligand_parameters','initial_cell','common_signal']:check('provenance/fixed/'+f,cfg[f]!=fresh[f])
    check('provenance/fixed/initial_F',cfg['initial_ligand']!=fresh['common_signal'])
    for f in ['cells','populations','fine_step','coarse_factor','omega','noise_stop','sample_interval','readout_window','conditions']:
        check('provenance/fixed/formation/'+f,cfg[f]!=fresh['formation'][f])
    seedkeys=['noise_seed','bridge_seed','branch_seed','branch_bridge_seed'];seeds=[]
    for bi,batch in enumerate(cfg['batches']):
        check('provenance/seed/preparations/'+str(bi),batch['ids']!=fresh['formation']['batches'][bi]['ids'])
        for k in seedkeys:
            seeds.append(batch[k]);check('provenance/seed/'+str(bi)+'/'+k,batch[k]!=cohort['seed_bases'][k]+bi)
        if not independent:
            for k in ['noise_seed','bridge_seed']:check('provenance/reused_maternal/'+str(bi)+'/'+k,batch[k]!=fresh['formation']['batches'][bi][k])
    check('provenance/seed/unique',len(seeds)!=16 or len(set(seeds))!=16)
    if independent:
        parent=json.loads((Path(cfg['references']['growing_challenge']['root'])/'registration.json').read_text())
        prior={b[k] for b in parent['batches'] for k in seedkeys};check('provenance/new_seeds',bool(prior.intersection(seeds)))
        fixed=['parameters','ligand_parameters','initial_cell','common_signal','cells','populations','contexts','counts','cues','conditions',
            'initial_ligand','omega','fine_step','coarse_factor','noise_stop','prefix_duration','duration','division_times','division_fractions',
            'pulse_start','pulse_end','pulse_factor','segments','prefix_readout_times','readout_times','readout_window','sample_interval',
            'diffusivity','solvers','primary_solver','limits','readouts','bookkeeping','numerical_references']
        for k in fixed:check('provenance/replication/'+k,cfg[k]!=parent[k])
    check('provenance/eight_arms',cfg['contexts']!=['shared','local'] or cfg['counts']!=['undivided','growing'] or cfg['cues']!=['sham','pulse'])
    check('provenance/clocks',cfg['division_times']!=[50.,125.] or cfg['segments']!=[100.,125.,150.,200.] or cfg['prefix_readout_times']!=[90.,100.] or cfg['readout_times']!=[150.,175.,200.])
    check('provenance/concentration_copy',cfg['division_fractions']!=[.45,.55])
    check('provenance/cue',cfg['pulse_factor']!=.25 or cfg['pulse_start']!=100. or cfg['pulse_end']!=150.)
    check('provenance/case_limits',cfg['maximum_case_paths']!=768 or cfg['maximum_segments']!=2304)
    check('provenance/numerical_references',cfg['numerical_references']['count']!=8 or cfg['numerical_references']['methods']!=['BDF','Radau'])
    check('provenance/resources',cfg['resources']!=dict(workers=4,threads_per_worker=1,address_space_per_worker_gib=8))
    V=np.ones(cfg['cells'])
    for generation in range(3):
        geo=geometry(cfg,V,'local');K=geo['K'];L=geo['laplacian']
        check('provenance/graph/symmetry/'+str(generation),float(abs(K-K.T).max()),1e-12)
        check('provenance/graph/null/'+str(generation),float(abs(L@np.ones(len(V))).max()),1e-12)
        check('provenance/graph/mass/'+str(generation),float(abs(V@L).max()),1e-12)
        check('provenance/graph/positive/'+str(generation),max(0.,float(-np.linalg.eigvalsh((K+K.T)/2).min())),1e-12)
        check('provenance/graph/volume/'+str(generation),abs(float(V.sum()-cfg['cells'])),1e-12)
        check('provenance/graph/CFL/'+str(generation),float((2*cfg['fine_step']*(cfg['ligand_parameters']['kdf']+np.diag(K)/V)).max()),cfg['limits']['local_cfl'])
        V=np.repeat(V,2)*np.tile(cfg['division_fractions'],len(V))
    env=json.loads((root/'provenance.json').read_text())
    check('provenance/environment/new_preparations',env['new_independent_preparations']!=new)
    check('provenance/environment/new_histories',env['new_developmental_histories']!=0)
    compare(check,'provenance/environment/cohort',env['cohort'],cohort)
    return dict(source_count=len(sources),parent_manifest_counts=counts,new_independent_preparations=new)


def audit(root):
    root=Path(root);started=time.perf_counter();book=CheckBook();cfg=json.loads((root/'registration.json').read_text())
    result=json.loads((root/'result.json').read_text());pins={};summary={}
    try:pins=provenance(cfg,root,book)
    except (KeyError,ValueError,IndexError,TypeError,OSError) as error:
        book('provenance/exception/'+type(error).__name__,1.);pins=dict(error=str(error))
    try:summary=audit_outputs(cfg,root,book)
    except (KeyError,ValueError,IndexError,TypeError,OSError,AssertionError) as error:
        book('outputs/exception/'+type(error).__name__,1.);summary=dict(error=str(error))
    receipt=book.receipt()
    return clean(dict(version='growing-identity-challenge-independent-audit-v1',**receipt,qualified=receipt['passed'],
        provenance=pins,summary=summary,registration_sha256=sha(root/'registration.json'),result_sha256=sha(root/'result.json'),
        new_integrations=0,new_root_searches=0,elapsed_seconds=time.perf_counter()-started,scope=cfg['scope']))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root');args=parser.parse_args();outcome=audit(args.root)
    (Path(args.root)/'independent_audit.json').write_text(json.dumps(outcome,indent=2,allow_nan=False)+'\n')
    print(json.dumps({k:outcome[k] for k in ['qualified','check_count','failed_checks','elapsed_seconds']}))
