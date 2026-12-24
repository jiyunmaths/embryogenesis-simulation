"""Independent saved-array reconstruction of division and regulatory memory.

This reader never integrates a new trajectory or imports assay/model analysis.
Cell activities, finite-volume ligand exchange, cleavage bookkeeping, windows,
turnover and the reported hierarchy are rebuilt from archived arrays.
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
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def bounds(p):
    return np.array([(p['vsg1']+p['vsg2'])/p['kdg'],
                     (p['vsn1']+p['vsn2'])/p['kdn'],
                     (p['vsfr1']+p['vsfr2'])/p['kdfr'],1.])


def bands(GN,B):
    gn=np.asarray(GN)/np.asarray(B)[:2];g,n=gn[...,0],gn[...,1]
    return np.where((n>=.8)&(g<=.1),0,np.where((g>=.8)&(n<=.1),1,
                    np.where((g>=.25)&(n>=.25),2,3)))


def regulator_fluxes(cfg,x,S):
    """Independent rational production and loss, including ERK activity flux."""
    p=cfg['parameters'];x=np.asarray(x);G,N,R,E=np.moveaxis(x,-1,0)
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


def ring_operator(V,diffusivity):
    """Separate face-amount assembly, retaining the physical capacity weights."""
    V=np.asarray(V,dtype=float)
    if V.ndim!=1 or len(V)<3 or not np.isfinite(V).all() or not(V>0).all():
        raise ValueError('Positive finite ring capacities required')
    n=len(V);K=np.zeros((n,n));faces=np.empty(n)
    for i in range(n):
        j=(i+1)%n;g=diffusivity/(.5*(V[i]+V[j]));faces[i]=g
        K[i,i]+=g;K[j,j]+=g;K[i,j]-=g;K[j,i]-=g
    return -K/V[:,None],faces


def perceived_signal(cfg,context,arm,times,F,targets,profiles):
    """Right-continuous reception; actual ligand is never clamped or removed."""
    F=np.asarray(F);times=np.asarray(times);targets=np.asarray(targets,dtype=int)
    profiles=np.asarray(profiles,dtype=int)
    if context not in ['common','local'] or arm not in ['sham','pulse']:
        raise ValueError('Declared receptor context and arm required')
    S=np.full(F.shape,cfg['common_signal']) if context=='common' else F.copy()
    if arm=='pulse':
        pulse=cfg['pulse'];active=(times>=pulse['start'])&(times<pulse['end'])
        gain=np.asarray([pulse['G_gain'],pulse['N_gain']])[profiles]
        S[...,targets]*=np.where(active[...,None],gain,1.)
    return S


def augmented_rates(cfg,y,S,V,targets):
    """State x4n,F_n,GNquadratures2n,selected P4m,D4m,global PF,DF."""
    y=np.asarray(y);V=np.asarray(V);targets=np.asarray(targets,dtype=int)
    n=len(V);m=len(targets);leading=y.shape[:-1]
    x=y[...,:4*n].reshape(leading+(n,4));F=y[...,4*n:5*n]
    prod,loss=regulator_fluxes(cfg,x,S);q=ligand_source(cfg,x[...,1])
    decay=cfg['ligand_parameters']['kdf']*F;L,_=ring_operator(V,cfg['diffusivity'])
    return np.concatenate([(prod-loss).reshape(leading+(4*n,)),q-decay+F@L.T,
        x[...,:2].reshape(leading+(2*n,)),
        (prod[...,targets,:]*V[targets,None]).reshape(leading+(4*m,)),
        (loss[...,targets,:]*V[targets,None]).reshape(leading+(4*m,)),
        np.sum(q*V,axis=-1,keepdims=True),np.sum(decay*V,axis=-1,keepdims=True)],axis=-1)


def event_map(cfg,before,V,targets,count):
    """Equal G/N/R amounts; E and F copy as fractions/concentrations.

    Counters for selected intracellular activities reset at the registered
    analysis origin in both count arms. Global ligand counters do not reset.
    """
    before=np.asarray(before);V=np.asarray(V);targets=np.asarray(targets,dtype=int)
    n=len(V);x=before[:4*n].reshape(n,4);F=before[4*n:5*n];I=before[5*n:7*n].reshape(n,2)
    if count=='undivided':postV=V.copy();postx=x.copy();postF=F.copy();postI=I.copy();posttargets=targets.copy()
    elif count=='divided':
        f=np.asarray(cfg['division_fractions']);postV=np.repeat(V,2)*np.tile(f,n)
        postx=np.repeat(x,2,axis=0);postx[:,:3]*=np.tile(.5/f,n)[:,None]
        postF=np.repeat(F,2);postI=np.repeat(I,2,axis=0)
        posttargets=(2*targets[:,None]+np.arange(2)).ravel()
    else:raise ValueError('Declared count arm required')
    m=len(posttargets);post=np.r_[postx.ravel(),postF,postI.ravel(),np.zeros(8*m),before[-2:]]
    return post,postV,posttargets


def physical_scale(cfg,n):
    return np.r_[np.tile(bounds(cfg['parameters']),n),np.full(n,cfg['common_signal'])]


def fd_jacobian(fun,x,scales,step=1e-6):
    x=np.asarray(x);scales=np.asarray(scales)
    return np.column_stack([(fun(x+step*e)-fun(x-step*e))/(2*step*s)
                            for e,s in zip(np.diag(scales),scales)])


def eigen_error(a,b):
    a,b=np.asarray(a,dtype=complex),np.asarray(b,dtype=complex)
    if a.shape!=b.shape:return float('inf')
    i,j=linear_sum_assignment(abs(a[:,None]-b[None,:]))
    return float(abs(a[i]-b[j]).max(initial=0.))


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


def clean(value):
    if isinstance(value,np.ndarray):return clean(value.tolist())
    if isinstance(value,np.generic):return clean(value.item())
    if isinstance(value,dict):return {k:clean(v) for k,v in value.items()}
    if isinstance(value,(list,tuple)):return [clean(v) for v in value]
    if isinstance(value,float) and not np.isfinite(value):return None
    return value


def tasks(cfg):
    return [dict(source_clock=ci,pi=pi,context=context,count=count,arm=arm,solver=solver,
        key=f'c{ci}-{pi:02d}-{context}-{count}-{arm}-{solver}')
        for ci in range(2) for pi in range(cfg['populations']) for context in cfg['contexts']
        for count in cfg['counts'] for arm in cfg['interventions'] for solver in cfg['solvers']]


def source_state(initial,ci,pi):
    n=len(initial['capacities']);m=2
    return np.r_[initial['x'][ci,pi].ravel(),initial['F'][ci,pi],np.zeros(2*n+8*m),
                 initial['production'][ci,pi],initial['degradation'][ci,pi]]


def digest(*arrays):
    h=hashlib.sha256()
    for a in arrays:
        a=np.ascontiguousarray(a);h.update(str((a.shape,a.dtype.str)).encode());h.update(a.tobytes())
    return h.hexdigest()


def provenance(cfg,initial,check):
    """Pin both complete archives and reconstruct native starting states."""
    archive_counts={}
    for label in ['source','memory_reference']:
        spec=cfg[label];root=Path(spec['root'])
        for name,pin in spec['hashes'].items():check(label+'/pin/'+name,sha(root/name)!=pin)
        manifest=json.loads((root/'manifest.json').read_text())['files']
        actual={str(p.relative_to(root)) for p in root.rglob('*') if p.is_file() and p.name!='manifest.json'}
        check(label+'/coverage',set(manifest)!=actual)
        for name,pin in manifest.items():check(label+'/manifest/'+name,sha(root/name)!=pin)
        result=json.loads((root/'result.json').read_text());audit=json.loads((root/'independent_audit.json').read_text())
        verification=json.loads((root/'verification.json').read_text())
        check(label+'/qualified',not(result['complete'] and result['numerical_pass'] and audit['qualified'] and verification['passed']))
        archive_counts[label]=len(manifest)
    with np.load(Path(cfg['source']['root'])/'initial.npz',allow_pickle=False) as source:
        for name in source.files:check('initial/source/'+name,name not in initial or not np.array_equal(initial[name],source[name]))
        tags=bands(source['donor_GN'],bounds(cfg['parameters']));selected=np.full((2,cfg['populations']),-1,int)
        for ip,code in enumerate([1,0]):
            for pi in range(cfg['populations']):
                matching=np.flatnonzero((tags[:,pi]==code).all(0))
                selected[ip,pi]=matching[0] if len(matching) else -1
        check('initial/source_tags',not np.array_equal(tags,source['source_codes']))
        check('initial/preselected_targets',not np.array_equal(selected,source['targets']))
    for ci in range(2):
        for pi in range(cfg['populations']):
            for fi,profile in enumerate(cfg['profiles']):
                path=Path(cfg['memory_reference']['root'])/'cases'/f'c{ci}-{pi:02d}-{profile}-common-native-Radau.npz'
                label=f'initial/certificate/{ci}/{pi}/{profile}/'
                with np.load(path,allow_pickle=False) as saved:
                    check(label+'case_hash',str(initial['reference_case_sha256'][ci,pi,fi])!=sha(path))
                    for field in ['state','secondary_state','rhs']:
                        check(label+field,not np.array_equal(initial['reference_root_'+field][ci,pi,fi],saved['root_'+field][:4]))
                    check(label+'jacobian',not np.array_equal(initial['reference_root_jacobian'][ci,pi,fi],saved['root_jacobian'][:4,:4]))
                    check(label+'qualified',bool(initial['reference_root_qualified'][ci,pi,fi])!=bool(saved['root_qualified']))
                    expected=np.linalg.eigvals(saved['root_jacobian'][:4,:4]);reported=initial['reference_root_eigenvalues'][ci,pi,fi]
                    check(label+'spectrum',eigen_error(expected,reported[:,0]+1j*reported[:,1]),1e-12)
    return archive_counts


def case_metadata(cfg,initial,pi,count,post=False):
    V=initial['capacities'].copy();family=np.arange(len(V));selected=initial['targets'][:,pi].copy();profiles=np.arange(2)
    if post and count=='divided':
        V=np.repeat(V,2)*np.tile(cfg['division_fractions'],len(V));family=np.repeat(family,2)
        selected=(2*selected[:,None]+np.arange(2)).ravel();profiles=np.repeat(profiles,2)
    return dict(capacities=V,family=family,target_indices=selected,
                target_profiles=profiles,target_families=family[selected])


def upper_bounds(cfg,y,V):
    n=len(V);B=bounds(cfg['parameters']);x=y[:4*n].reshape(n,4)
    upper=np.maximum(x,B);upper[:,3]=1.
    fmax=max(float(y[4*n:5*n].max()),float(ligand_source(cfg,upper[:,1].max())/cfg['ligand_parameters']['kdf']))
    return np.r_[upper.ravel(),np.full(n,fmax)]


def collect(cfg,initial,root,check):
    """Hold only selected readouts and one numerical-comparison path at a time."""
    root=Path(root);B=bounds(cfg['parameters']);P=cfg['populations'];T=len(cfg['readout_times'])
    shape=(2,2,2,2,2,P,T,2,2)
    collected={name:np.full(shape+tail,np.nan) for name,tail in
        [('GN',(2,)),('raw_GNRE',(4,)),('ligand',()),('signal',()),('root_distance',())]}
    collected['production_ratio']=np.full(shape[:6]+(2,2),np.nan)
    collected['root_qualified']=np.zeros(shape[:6]+(2,2),bool)
    maxima={k:0. for k in ['source','prefix','boundary','event','event_conservation','physical_box','relative_budget',
        'rhs','window','signal','transport','solver_path','solver_window','root_jacobian','root_spectrum']}
    sourceprefix={};pulseprefix={};comparisons={};records=[]
    for task in tasks(cfg):
        ci,pi=task['source_clock'],task['pi'];hi=cfg['contexts'].index(task['context'])
        ki=cfg['counts'].index(task['count']);ai=cfg['interventions'].index(task['arm']);mi=list(cfg['solvers']).index(task['solver'])
        key=task['key'];label=key+'/';phases={}
        with np.load(root/'cases'/(key+'.npz'),allow_pickle=False) as data:
            start=source_state(initial,ci,pi)
            mapped,V1,targets1=event_map(cfg,data['event_before'],initial['capacities'],initial['targets'][:,pi],task['count'])
            error=float(abs(mapped-data['event_after']).max());check(label+'event/mapping',error,cfg['limits']['source_equality']);maxima['event']=max(maxima['event'],error)
            for stage,t0,t1,expected_start in [('prefix',0.,cfg['division_time'],start),('post',cfg['division_time'],cfg['duration'],mapped)]:
                meta=case_metadata(cfg,initial,pi,task['count'],post=stage=='post');V=meta['capacities'];targets=meta['target_indices'];profiles=meta['target_profiles']
                n=len(V);m=len(targets);dim=7*n+8*m+2
                y=data[stage+'_state'];times=data[stage+'_times'];iy=data[stage+'_internal_state'];it=data[stage+'_internal_times']
                expected_times=np.arange(round(t0/cfg['sample_interval']),round(t1/cfg['sample_interval'])+1)*cfg['sample_interval']
                check(label+stage+'/times',not np.array_equal(times,expected_times))
                check(label+stage+'/dimensions',y.shape!=(len(times),dim) or iy.shape!=(len(it),dim))
                check(label+stage+'/internal_clock',it[0]!=t0 or it[-1]!=t1 or not(np.diff(it)>0).all())
                check(label+stage+'/finite',not all(np.isfinite(data[stage+'_'+name]).all() for name in
                    ['state','internal_state','times','internal_times','rhs','signal','origin_amount','physical_upper']))
                for field,value in meta.items():check(label+stage+'/metadata/'+field,not np.array_equal(data[stage+'_'+field],value))
                for name,value in [('sampled',y[0]),('internal',iy[0]),('initial',data[stage+'_initial'])]:
                    error=float(not np.array_equal(value,expected_start));check(label+stage+'/initial/'+name,error);maxima['source']=max(maxima['source'],error)
                check(label+stage+'/internal_endpoint',not np.array_equal(iy[-1],y[-1]))
                origin=V[targets,None]*expected_start[:4*n].reshape(n,4)[targets]
                check(label+stage+'/gene_origin',float(abs(data[stage+'_origin_amount']-origin).max()))
                upper=upper_bounds(cfg,expected_start,V)
                check(label+stage+'/expanded_invariant',float(abs(upper-data[stage+'_physical_upper']).max()),1e-12)
                S=perceived_signal(cfg,task['context'],task['arm'],times,y[:,4*n:5*n],targets,profiles)
                error=float(abs(data[stage+'_signal']-S).max());check(label+stage+'/signal',error,cfg['limits']['independent_rhs']);maxima['signal']=max(maxima['signal'],error)
                rhs=augmented_rates(cfg,y,S,V,targets);error=float(abs(data[stage+'_rhs']-rhs).max())
                check(label+stage+'/rhs',error,cfg['limits']['independent_rhs']);maxima['rhs']=max(maxima['rhs'],error)
                L,_=ring_operator(V,cfg['diffusivity'])
                for kind,z in [('sampled',y),('accepted',iy)]:
                    normalized=z[:,:5*n]/upper;physical=max(0.,float(-normalized.min()),float((normalized-1).max()))
                    check(label+stage+'/'+kind+'/physical',physical,cfg['limits']['physical_box']);maxima['physical_box']=max(maxima['physical_box'],physical)
                    x=z[:,:4*n].reshape(len(z),n,4)[:,targets];Preg=z[:,7*n:7*n+4*m].reshape(len(z),m,4);Dreg=z[:,7*n+4*m:7*n+8*m].reshape(len(z),m,4)
                    residual=V[targets,None]*x-origin-Preg+Dreg
                    denom=np.maximum.reduce([np.broadcast_to(origin,residual.shape),abs(Preg),abs(Dreg),np.full_like(residual,1e-300)])
                    gerror=float(abs(residual/denom).max())
                    F=z[:,4*n:5*n];fres=F@V-initial['initial_total'][pi]-z[:,-2]+z[:,-1]
                    fscale=np.maximum.reduce([np.full(len(z),initial['initial_total'][pi]),abs(z[:,-2]),abs(z[:,-1])])
                    budget=max(gerror,float(abs(fres/fscale).max()));check(label+stage+'/'+kind+'/budgets',budget,cfg['limits']['relative_budget']);maxima['relative_budget']=max(maxima['relative_budget'],budget)
                    flow=F@L.T;transport=float((abs(flow@V)/np.maximum(1.,abs(flow)@V)).max())
                    check(label+stage+'/'+kind+'/transport',transport,cfg['limits']['conservation']);maxima['transport']=max(maxima['transport'],transport)
                    check(label+stage+'/'+kind+'/counter_sign',max(0.,float(-z[:,5*n:].min())),cfg['limits']['physical_box'])
                    check(label+stage+'/'+kind+'/counter_monotonicity',max(0.,float(-np.diff(z[:,5*n:],axis=0).min())),cfg['limits']['physical_box'])
                phases[stage]=dict(y=y.copy(),times=times.copy(),iy=iy.copy(),it=it.copy(),meta=meta,origin=origin)
            check(label+'event/before',not np.array_equal(data['event_before'],phases['prefix']['y'][-1]))
            check(label+'event/after',not np.array_equal(data['event_after'],phases['post']['y'][0]))
            check(label+'event/global_counter_copy',not np.array_equal(data['event_after'][-2:],data['event_before'][-2:]))
            n0=cfg['cells'];x0=data['event_before'][:4*n0].reshape(n0,4);F0=data['event_before'][4*n0:5*n0]
            if task['count']=='divided':
                child=data['event_after'];x1=child[:8*n0].reshape(n0,2,4);F1=child[8*n0:10*n0].reshape(n0,2);W=V1.reshape(n0,2)
                errors=np.max(abs((x1[:,:,:3]*W[:,:,None]).sum(1)-x0[:,:3]*initial['capacities'][:,None]),axis=1)
                ferr=abs((F1*W).sum(1)-F0*initial['capacities'])
                for mother in range(n0):
                    check(label+f'event/mother_GNR/{mother}',errors[mother],cfg['limits']['conservation'])
                    check(label+f'event/mother_F/{mother}',ferr[mother],cfg['limits']['conservation'])
                error=max(float(errors.max()),float(ferr.max()),abs(float(V1.sum()-initial['capacities'].sum())))
                maxima['event_conservation']=max(maxima['event_conservation'],error)
            check(label+'boundary/times',not np.array_equal(data['boundary_times'],cfg['segments'][2:-1]))
            error=float(abs(data['boundary_before']-data['boundary_after']).max());check(label+'boundary/continuity',error);maxima['boundary']=max(maxima['boundary'],error)
            post=phases['post'];y=post['y'];V=post['meta']['capacities'];targets=post['meta']['target_indices'];profiles=post['meta']['target_profiles'];n=len(V);m=len(targets)
            for bi,t in enumerate(cfg['segments'][2:-1]):
                mark=round((t-cfg['division_time'])/cfg['sample_interval'])
                check(label+f'boundary/sampled/{bi}',not np.array_equal(y[mark],data['boundary_after'][bi]))
                check(label+f'boundary/accepted/{bi}',not(post['it']==t).any())
            windows=np.array([((y[round((t-cfg['division_time'])/cfg['sample_interval']),5*n:7*n]
                -y[round((t-cfg['readout_window']-cfg['division_time'])/cfg['sample_interval']),5*n:7*n])/cfg['readout_window']).reshape(n,2)
                for t in cfg['readout_times']])
            error=float(abs(windows-data['window_GN']).max());check(label+'window',error,cfg['limits']['independent_window']);maxima['window']=max(maxima['window'],error)
            marks=np.rint((np.asarray(cfg['readout_times'])-cfg['division_time'])/cfg['sample_interval']).astype(int)
            samples=y[marks,:4*n].reshape(T,n,4)[:,targets];S=data['post_signal'][marks][:,targets]
            root_supported=task['context']=='common';check(label+'root/supported',bool(data['root_supported'])!=root_supported)
            if root_supported:
                for field in ['state','secondary_state','rhs','jacobian','eigenvalues','qualified']:
                    expected=initial['reference_root_'+field][ci,pi,profiles]
                    check(label+'root/reference/'+field,not np.array_equal(data['root_'+field],expected))
                rootdist=np.max(abs((samples-data['root_state'])/B),axis=-1)
                check(label+'root/distance',float(abs(rootdist-data['root_distance']).max()),1e-12)
                check(label+'root/settled',not np.array_equal(data['root_settled'],data['root_qualified'][None,:]&(rootdist<=cfg['limits']['common_root_match'])))
                for j in range(m):
                    r=data['root_state'][j];r2=data['root_secondary_state'][j]
                    fun=lambda x:np.subtract(*regulator_fluxes(cfg,x,cfg['common_signal']))
                    residual=float(abs(fun(r)/B).max());secondary=float(abs(fun(r2)/B).max());match=float(abs((r-r2)/B).max())
                    J=fd_jacobian(fun,r,B);eigs=np.linalg.eigvals(J)
                    jerr=float(abs(J-data['root_jacobian'][j]).max());ee=eigen_error(eigs,data['root_eigenvalues'][j,:,0]+1j*data['root_eigenvalues'][j,:,1])
                    check(label+f'root/{j}/rhs',float(abs(fun(r)-data['root_rhs'][j]).max()),cfg['limits']['independent_rhs'])
                    check(label+f'root/{j}/jacobian',jerr,1e-6);check(label+f'root/{j}/eigenvalues',ee,1e-6)
                    check(label+f'root/{j}/residual',max(residual,secondary),1e-9);check(label+f'root/{j}/match',match,1e-7)
                    check(label+f'root/{j}/stable',not(eigs.real.max()<=-1e-6))
                    check(label+f'root/{j}/physical',max(0.,float(-(r/B).min()),float((r/B-1).max())),1e-9)
                    check(label+f'root/{j}/qualified',not bool(data['root_qualified'][j]))
                    maxima['root_jacobian']=max(maxima['root_jacobian'],jerr);maxima['root_spectrum']=max(maxima['root_spectrum'],ee)
            for j in range(m):
                fi=int(profiles[j]);di=j%2 if task['count']=='divided' else 0;slot=(ci,mi,hi,ki,ai,pi,slice(None),fi,di)
                collected['GN'][slot]=windows[:,targets[j]]/B[:2];collected['raw_GNRE'][slot]=samples[:,j]/B
                collected['ligand'][slot]=y[marks,4*n+targets[j]];collected['signal'][slot]=S[:,j]
                collected['production_ratio'][ci,mi,hi,ki,ai,pi,fi,di]=y[-1,7*n+4*j+fi]/post['origin'][j,fi]
                if root_supported:
                    collected['root_distance'][slot]=rootdist[:,j];collected['root_qualified'][ci,mi,hi,ki,ai,pi,fi,di]=bool(data['root_qualified'][j])
            prefix=phases['prefix'];pkey=(ci,pi,task['context'],task['arm'],task['solver'])
            sig=digest(prefix['times'],prefix['y'],prefix['it'],prefix['iy'])
            if task['count']=='undivided':sourceprefix[pkey]=sig
            else:
                error=float(sourceprefix[pkey]!=sig);check(label+'count_prefix',error);maxima['prefix']=max(maxima['prefix'],error)
            mask=post['times']<=cfg['pulse']['start'];imask=post['it']<=cfg['pulse']['start']
            sig=digest(prefix['times'],prefix['y'],prefix['it'],prefix['iy'],post['times'][mask],y[mask],post['it'][imask],post['iy'][imask])
            pkey=(ci,pi,task['context'],task['count'],task['solver'])
            if task['arm']=='sham':pulseprefix[pkey]=sig
            else:
                error=float(pulseprefix[pkey]!=sig);check(label+'pulse_prefix',error);maxima['prefix']=max(maxima['prefix'],error)
            pkey=(ci,pi,task['context'],task['count'],task['arm'])
            pairdata=(prefix['y'][:,:5*cfg['cells']],y[:,:5*n],windows)
            if mi==0:comparisons[pkey]=tuple(a.copy() for a in pairdata)
            else:
                ref=comparisons.pop(pkey);pe=max(float(abs((pairdata[0]-ref[0])/physical_scale(cfg,cfg['cells'])).max()),float(abs((pairdata[1]-ref[1])/physical_scale(cfg,n)).max()))
                we=float(abs((windows-ref[2])/B[:2]).max());check(label+'solver/path',pe,cfg['limits']['normalized_solver_path']);check(label+'solver/window',we,cfg['limits']['solver_window'])
                maxima['solver_path']=max(maxima['solver_path'],pe);maxima['solver_window']=max(maxima['solver_window'],we)
            records.append(dict(key=key,sha256=sha(root/'cases'/(key+'.npz'))))
    return collected,maxima,records


def observations(cfg,initial,data):
    """Rebuild every-member decisions before reducing to families/preparations."""
    GN,raw=data['GN'],data['raw_GNRE'];production=data['production_ratio'];root_distance=data['root_distance']
    shape=GN.shape[:-1];codes=np.full(shape,-1,int);valid=np.isfinite(GN[...,0]);codes[valid]=bands(GN[valid],[1.,1.])
    member=np.array([[True,False],[True,True]]);C,M,H,K,A,P,T,_,_=shape
    fshape=(C,M,H,K,A,P,2,2);sshape=(C,M,H,K,P,2,2)
    flags={name:np.zeros(fshape,bool) for name in ['band_retention','turnover','daughter_retention',
        'daughter_recovery','daughter_inheritance','root_settled_daughters']}
    sham_stability=np.zeros(sshape,bool);distance=np.max(abs(raw-raw[:,:,:,:,0:1]),axis=-1)
    mother_distance=np.sqrt(np.mean((GN-GN[:,:,:,0:1,0:1,:,:,:,0:1])**2,axis=-1))
    late=np.array([T-2,T-1]);stable=np.array([0,T-2,T-1]);expected=[1,0]
    for ci in range(C):
     for mi in range(M):
      for hi in range(H):
       for ki in range(K):
        for pi in range(P):
         for fi in range(2):
          mother_stable=bool((codes[ci,mi,hi,0,0,pi,stable,fi,0]==expected[fi]).all())
          for di in range(2):
           if not member[ki,di]:continue
           stable_sham=bool((codes[ci,mi,hi,ki,0,pi,stable,fi,di]==expected[fi]).all())
           sham_stability[ci,mi,hi,ki,pi,fi,di]=stable_sham
           for ai in range(A):
            index=(ci,mi,hi,ki,ai,pi,fi,di)
            retained=bool((codes[ci,mi,hi,ki,ai,pi,late,fi,di]==expected[fi]).all())
            regenerated=bool(production[index]>=cfg['limits']['dominant_production_turnover'])
            flags['band_retention'][index]=retained;flags['turnover'][index]=regenerated
            flags['daughter_retention'][index]=retained and regenerated
            flags['daughter_recovery'][index]=(retained and regenerated and stable_sham and
                bool((distance[ci,mi,hi,ki,ai,pi,late,fi,di]<=cfg['limits']['perturbed_recovery']).all()))
            flags['daughter_inheritance'][index]=(retained and regenerated and mother_stable and
                bool((mother_distance[ci,mi,hi,ki,ai,pi,late,fi,di]<=cfg['limits']['division_GN_distance']).all()))
            flags['root_settled_daughters'][index]=(hi==0 and bool(data['root_qualified'][index]) and
                bool(root_distance[ci,mi,hi,ki,ai,pi,-1,fi,di]<=cfg['limits']['common_root_match']))
    for name,base in [('retention','daughter_retention'),('recovery','daughter_recovery'),('inheritance','daughter_inheritance')]:
        family=np.zeros(fshape[:-1],bool)
        # Explicit take keeps the member axis last.
        for ki in range(K):family[:,:,:,ki]=np.take(flags[base][:,:,:,ki],np.flatnonzero(member[ki]),axis=-1).all(-1)
        flags['family_'+name]=family;flags['paired_'+name]=family.all(-1)
    root_families=np.zeros(fshape[:-1],bool)
    for ki in range(K):root_families[:,:,:,ki]=np.take(flags['root_settled_daughters'][:,:,:,ki],np.flatnonzero(member[ki]),axis=-1).all(-1)
    flags['root_settled_families']=root_families;flags['sham_stability']=sham_stability
    pulse_index=cfg['readout_times'].index(cfg['pulse']['end'])
    response=GN[:,:,:,:,1,:,pulse_index]-GN[:,:,:,:,0,:,pulse_index]
    family_response=np.empty((C,M,H,K,P,2,2))
    for ki,count in enumerate(cfg['counts']):
        for fi in range(2):
            indices=np.flatnonzero(member[ki]);weight=np.array(cfg['division_fractions']) if count=='divided' else np.array([1.])
            values=np.take(response[:,:,:,ki,:,fi],indices,axis=-2)
            family_response[:,:,:,ki,:,fi]=np.sum(values*weight[:,None],axis=-2)
    contrast=np.max(abs(family_response[...,0,:]-family_response[...,1,:]),axis=-1)
    displacement=np.max(abs(raw[:,:,:,:,1,:,pulse_index]-raw[:,:,:,:,0,:,pulse_index]),axis=-1)
    window_displacement=np.max(abs(response),axis=-1)
    effective=np.zeros(sshape,bool)
    for ki in range(K):effective[:,:,:,ki]=(window_displacement[:,:,:,ki]>=cfg['limits']['response_floor'])&member[ki]
    flags['pulse_effective']=effective;flags['pulse_resolved']=contrast>=cfg['limits']['response_floor']
    flags['memory_with_response']=flags['paired_inheritance'].all(4)&flags['paired_recovery'][:,:,:,:,1]&flags['pulse_resolved']
    flags['common_memory_with_response']=flags['memory_with_response'][:,:,0]&flags['root_settled_families'][:,:,0].all((-1,-3))
    robust={name:values.all(0) for name,values in flags.items()}
    mismatches={name:np.argwhere(values[0]!=values[1]).tolist() for name,values in flags.items()}
    mismatches['codes']=np.argwhere(codes[0]!=codes[1]).tolist()
    return dict(source_dt=initial['source_dt'],contexts=cfg['contexts'],counts=cfg['counts'],arms=cfg['interventions'],
        member_mask=member,GN=GN,raw_GNRE=raw,ligand=data['ligand'],signal=data['signal'],codes=codes,
        production_ratio=production,passive_inherited_fraction=np.exp(-np.array([cfg['parameters'][k] for k in ['kdg','kdn','kdfr']])*(cfg['duration']-cfg['division_time'])),
        root_distance=root_distance,recovery_distance=distance,mother_GN_distance=mother_distance,
        response_GN=response,family_response_GN=family_response,pulse_contrast=contrast,
        pulse_displacement=displacement,pulse_window_displacement=window_displacement,
        **flags,robust=robust,source_mismatches=mismatches)


def rows(cfg,out):
    """Independent preparation counts; sources/solvers/daughters stay nested."""
    by_source=[];robust=[]
    for ci in range(2):
      for mi,solver in enumerate(cfg['solvers']):
       for hi,context in enumerate(cfg['contexts']):
        for ki,count in enumerate(cfg['counts']):
            item=dict(source_clock=ci,source_dt=out['source_dt'][ci],solver=solver,
                context=context,count=count,preparations=cfg['populations'])
            for key in ['paired_retention','paired_inheritance','paired_recovery']:
                item[key+'_counts']=np.sum(np.asarray(out[key])[ci,mi,hi,ki],axis=-1)
            for key in ['pulse_resolved','memory_with_response']:
                item[key+'_count']=int(np.count_nonzero(np.asarray(out[key])[ci,mi,hi,ki]))
            if context=='common':item['certified_memory_with_response_count']=int(np.count_nonzero(np.asarray(out['common_memory_with_response'])[ci,mi,ki]))
            for key in ['family_retention','family_recovery']:
                item[key+'_counts']=np.sum(np.asarray(out[key])[ci,mi,hi,ki],axis=1)
            by_source.append(item)
    for mi,solver in enumerate(cfg['solvers']):
      for hi,context in enumerate(cfg['contexts']):
       for ki,count in enumerate(cfg['counts']):
            item=dict(solver=solver,context=context,count=count,all_preparations=cfg['populations'])
            for key in ['paired_retention','paired_inheritance','paired_recovery']:
                item[key+'_both_counts']=np.sum(np.asarray(out['robust'][key])[mi,hi,ki],axis=-1)
            for key in ['pulse_resolved','memory_with_response']:
                item[key+'_both_count']=int(np.count_nonzero(np.asarray(out['robust'][key])[mi,hi,ki]))
            if context=='common':item['certified_memory_with_response_both_count']=int(np.count_nonzero(np.asarray(out['robust']['common_memory_with_response'])[mi,ki]))
            robust.append(item)
    return clean(by_source),clean(robust)


FLAG_KEYS=['band_retention','daughter_retention','family_retention','paired_retention',
    'daughter_recovery','family_recovery','paired_recovery','turnover','pulse_effective',
    'pulse_resolved','memory_with_response','sham_stability','daughter_inheritance',
    'family_inheritance','paired_inheritance','common_memory_with_response',
    'root_settled_daughters','root_settled_families']


def audit(root):
    started=time.perf_counter();root=Path(root)
    read=lambda name:json.loads((root/name).read_text())
    cfg,result=read('registration.json'),read('result.json')
    with np.load(root/'initial.npz',allow_pickle=False) as data:initial={name:data[name].copy() for name in data.files}
    checks=[]
    def check(name,value,limit=0.):
        value=float(value);limit=float(limit)
        checks.append(dict(name=name,value=value,limit=limit,passed=bool(np.isfinite(value) and value<=limit)))
    planned=tasks(cfg);launch=read('launch.json')
    check('registration/result_pin',result['protocol_sha256']!=sha(root/'registration.json'))
    check('registration/launch_pin',launch['protocol_sha256']!=sha(root/'registration.json'))
    compare(check,'launch/tasks',launch['tasks'],planned)
    check('bounded/cases',len(planned)!=cfg['maximum_integrations'] or 4*len(planned)!=cfg['maximum_segments'])
    check('cases/coverage',{p.stem for p in (root/'cases').glob('*.npz')}!={t['key'] for t in planned})
    archive_counts=provenance(cfg,initial,check)
    frozen=read('sources.json');repo=Path(__file__).resolve().parents[2]
    for name,pin in frozen.items():
        check('source_snapshot/current/'+name,sha(repo/name)!=pin)
        check('source_snapshot/saved/'+name,sha(root/'source'/name)!=pin)
    for name,pin in result['artifact_hashes'].items():check('artifacts/'+name,sha(root/name)!=pin)
    records={row['key']:row for row in result['cases']}
    check('case_records/coverage',set(records)!={task['key'] for task in planned} or len(records)!=len(result['cases']))
    for task in planned:
        record=records.get(task['key'])
        if record is None:continue
        for key,value in task.items():check('case_record/'+task['key']+'/'+key,record.get(key)!=value)
        check('case_record/'+task['key']+'/success',not bool(record['success']))
        check('case_record/'+task['key']+'/hash',record['sha256']!=sha(root/'cases'/(task['key']+'.npz')))
        check('case_record/'+task['key']+'/segments',len(record['segments'])!=4 or any(not(s['success'] and s['reached_end']) for s in record['segments']))
    collected,maxima,case_records=collect(cfg,initial,root,check);out=observations(cfg,initial,collected)
    compare(check,'reported/readouts',result['readouts'],clean(out),1e-10)
    source_rows,robust_rows=rows(cfg,out)
    compare(check,'reported/rows',result['rows'],source_rows,1e-12)
    compare(check,'reported/robust_rows',result['robust_rows'],robust_rows,1e-12)
    numerical=[]
    def gate(name,value,limit):numerical.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(np.isfinite(value) and value<=limit)))
    for name,limit in [('source',cfg['limits']['source_equality']),('prefix',cfg['limits']['prefix_equality']),
        ('boundary',0.),('event',0.),('event_conservation',cfg['limits']['conservation']),('physical_box',cfg['limits']['physical_box']),('relative_budget',cfg['limits']['relative_budget']),
        ('rhs',cfg['limits']['independent_rhs']),('signal',cfg['limits']['independent_rhs']),('window',cfg['limits']['independent_window']),
        ('transport',cfg['limits']['conservation']),('solver_path',cfg['limits']['normalized_solver_path']),('solver_window',cfg['limits']['solver_window'])]:gate(name,maxima[name],limit)
    disagreements={name:np.argwhere(np.asarray(out[name])[:,0]!=np.asarray(out[name])[:,1]).tolist() for name in FLAG_KEYS+['codes']}
    gate('solver_decision_disagreements',sum(len(v) for v in disagreements.values()),cfg['limits']['solver_decision_disagreements'])
    numerical_pass=all(v['passed'] for v in numerical)
    check('reported/complete',not result['complete']);check('reported/numerical_pass',bool(result['numerical_pass'])!=numerical_pass)
    check('reported/trajectory_count',result['trajectory_count']!=len(planned));check('reported/segments',result['solver_segments']!=4*len(planned))
    check('reported/histories',result['new_developmental_histories']!=0)
    check('reported/source_gate',result['source_clock_sensitivity_is_numerical_gate'] is not False)
    source_sensitive={name:np.argwhere(np.asarray(values)[0]!=np.asarray(values)[1]).tolist() for name,values in out.items() if name in FLAG_KEYS+['codes']}
    return clean(dict(version='division-memory-independent-audit-v1',passed=all(v['passed'] for v in checks),
        numerical_pass=numerical_pass,qualified=all(v['passed'] for v in checks) and numerical_pass,
        checks=checks,numerical_checks=numerical,maxima=maxima,rows=source_rows,robust_rows=robust_rows,
        source_sensitive=source_sensitive,solver_disagreements=disagreements,archive_files_checked=archive_counts,
        result_sha256=sha(root/'result.json'),elapsed_seconds=time.perf_counter()-started,new_integrations=0,
        limitations='Conditional regenerated inheritance under declared common reception is distinct from ligand-independent identity. Local paths establish finite-window coupled retention/recovery, not certified network attractors or moving 3D development.'))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root');args=parser.parse_args()
    result=audit(args.root)
    (Path(args.root)/'independent_audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(qualified=result['qualified'],checks=len(result['checks']),numerical_checks=len(result['numerical_checks']),
        failures=[v for v in result['checks']+result['numerical_checks'] if not v['passed']])))
    raise SystemExit(0 if result['qualified'] else 1)
