"""Independent saved-data reader for the localized profile challenge.

No producer imports or integrations. Separate inherited source clocks remain
conditional starting states; only BDF/Radau within a clock qualify an ODE path.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import time

import numpy as np

from benchmarks.stage_response.growing_local_formation_audit import (
    band_codes, bounds, compare_structure, ring_geometry,
)

ARMS=['sham','low_withdraw','high_withdraw','low_hold','high_hold']


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def source(l,N):
    return l['basal']+l['vsf']*N**l['z']/(l['Kaf']**l['z']+N**l['z'])


def cell_rates(p,x,signal):
    """Independent rational GNRE equations with receptor-local input."""
    G,N,R,E=np.moveaxis(np.asarray(x),-1,0)
    h=lambda value,k,power:value**power/(k**power+value**power)
    return np.stack([
        (p['vsg1']*h(E,p['Kag1'],p['r'])+p['vsg2']*h(G,p['Kag2'],p['s']))
            /(1+(N/p['Kig'])**p['q'])-p['kdg']*G,
        (p['vsn1']/(1+(E/p['Kin1'])**p['u'])+p['vsn2']*h(N,p['Kan'],p['v']))
            /(1+(G/p['Kin2'])**p['w'])-p['kdn']*N,
        p['vsfr1']/(1+N/p['Kifr'])+p['vsfr2']*h(G,p['Kafr'],1)-p['kdfr']*R,
        p['va']*R*signal/(p['Kd']+signal)*(1-E)/(p['Ka']+1-E)
            -p['vin']*E/(p['Ki']+E),
    ],axis=-1)


def receptor_input(cfg,arm,times,F,target):
    """Right-continuous input, modifying only the selected target."""
    F=np.asarray(F);out=F.copy()
    if arm not in ARMS:raise ValueError('Unknown challenge arm')
    if target<0 or arm=='sham':return out
    active=np.ones(len(times),bool) if arm.endswith('_hold') else np.asarray(times)<cfg['pulse_end']
    if arm.startswith('low'):out[active,target]=cfg['low_gain']*F[active,target]
    else:out[active,target]=F[active,target]+cfg['high_offset']
    return out


def augmented_rates(cfg,values,signal,V=None,L=None):
    n=cfg['cells'];values=np.asarray(values)
    V=np.asarray(cfg['capacities'] if V is None else V)
    if L is None:L=ring_geometry(V,cfg['diffusivity'])['delta']
    x=values[...,:4*n].reshape(values.shape[:-1]+(n,4));F=values[...,4*n:5*n]
    q=source(cfg['ligand_parameters'],x[...,1]);loss=cfg['ligand_parameters']['kdf']*F
    dx=cell_rates(cfg['parameters'],x,signal)
    return np.concatenate([dx.reshape(values.shape[:-1]+(4*n,)),q-loss+F@np.asarray(L).T,
        x[...,:2].reshape(values.shape[:-1]+(2*n,)),
        np.sum(q*V,axis=-1,keepdims=True),np.sum(loss*V,axis=-1,keepdims=True)],axis=-1)


def source_targets(cfg,donor_GN):
    codes=band_codes(donor_GN,bounds(cfg['parameters']))
    targets=np.full((2,codes.shape[1]),-1,dtype=int)
    for di,code in enumerate([1,0]):
        for pi in range(codes.shape[1]):
            eligible=np.flatnonzero(np.all(codes[:,pi]==code,axis=0))
            if eligible.size:targets[di,pi]=eligible[0]
    return codes,targets


def digest_arrays(*arrays):
    """Exact accepted-prefix identity without retaining all adaptive paths."""
    h=hashlib.sha256()
    for a in arrays:
        a=np.ascontiguousarray(a);h.update(str((a.shape,a.dtype.str)).encode());h.update(a.tobytes())
    return h.hexdigest()


def initial_state(initial,ci,pi):
    n=initial['x'].shape[-2]
    return np.r_[initial['x'][ci,pi].ravel(),initial['F'][ci,pi],np.zeros(2*n),
        initial['production'][ci,pi],initial['degradation'][ci,pi]]


def collect_cases(cfg,initial,root,check):
    """Reconstruct480 case arrays with one accepted path resident at a time."""
    root=Path(root);B=bounds(cfg['parameters']);n=cfg['cells'];P=cfg['populations'];V=np.asarray(initial['capacities'])
    L=ring_geometry(V,cfg['diffusivity'])['delta'];solvers=list(cfg['solvers']);C=len(initial['x']);R=len(solvers)
    times=np.arange(0.,cfg['duration']+cfg['sample_interval']/2,cfg['sample_interval'])
    windows=np.empty((C,R,3,5,P,n,2));raw=np.empty((C,R,3,5,P,n,4));ligand=np.empty((C,R,3,5,P,n))
    signal_marks=np.empty_like(ligand)
    physical_B=np.maximum(B,initial['x'].max((0,1,2)));physical_B[3]=1.
    Fbound=max(float(source(cfg['ligand_parameters'],physical_B[1])/cfg['ligand_parameters']['kdf']),float(initial['F'].max()))
    scales=np.r_[np.tile(B,n),np.full(n,cfg['initial_ligand'])]
    box_scales=np.r_[np.tile(physical_B,n),np.full(n,Fbound)]
    maxima={k:0. for k in ['physical_box','relative_budget','transport_sum','window_reconstruction',
        'boundary_continuity','rhs_reconstruction','signal_reconstruction','intervention_locality','prefix_equality',
        'internal_prefix_equality','solver_path','solver_window','source_equality','ineligible_sham_equality']}
    case_numeric={}
    through=round(cfg['pulse_end']/cfg['sample_interval'])+1
    for ci in range(C):
        for pi in range(P):
            samples={};prefixes={};fullpaths={};initial_rhs={}
            for ri,solver in enumerate(solvers):
                for ai,arm in enumerate(cfg['arms']):
                    key=f'c{ci}-{pi:02d}-{arm}-{solver}';prefix=key+'/'
                    with np.load(root/'cases'/(key+'.npz'),allow_pickle=False) as data:
                        values=data['state'];it=data['internal_times'];iy=data['internal_state']
                        direction=0 if arm.startswith('low') else 1 if arm.startswith('high') else -1
                        target=int(initial['targets'][direction,pi]) if direction>=0 else -1
                        start=initial_state(initial,ci,pi)
                        check(prefix+'times',not np.array_equal(data['times'],times))
                        check(prefix+'state_shape',values.shape!=(len(times),7*n+2))
                        finite=not(np.isfinite(values).all() and np.isfinite(iy).all())
                        check(prefix+'finite',not all(np.isfinite(data[k]).all() for k in ['state','internal_state','window_GN','signal','rhs','initial']))
                        case_numeric[f'times/{ci}/{pi}/{arm}/{solver}']=(float(not np.array_equal(data['times'],times)),0.)
                        case_numeric[f'finite/{ci}/{pi}/{arm}/{solver}']=(float(finite),0.)
                        case_numeric[f'internal_clock/{ci}/{pi}/{arm}/{solver}']=(float(not(np.isfinite(it).all() and it[0]==0 and it[-1]==cfg['duration'] and(np.diff(it)>0).all())),0.)
                        case_numeric[f'target/{ci}/{pi}/{arm}/{solver}']=(float(int(data['target'])!=target),0.)
                        check(prefix+'target',int(data['target'])!=target)
                        for label,state in [('saved',data['initial']),('sampled',values[0]),('internal',iy[0])]:
                            check(prefix+'initial/'+label,not np.array_equal(state,start))
                            if label!='internal':maxima['source_equality']=max(maxima['source_equality'],float(not np.array_equal(state,start)))
                        check(prefix+'internal_shape',iy.ndim!=2 or iy.shape[1]!=7*n+2 or len(it)!=len(iy))
                        check(prefix+'internal_endpoint',not np.array_equal(iy[-1],values[-1]))
                        check(prefix+'internal_interval',max(abs(it[0]),abs(it[-1]-cfg['duration'])))
                        check(prefix+'internal_order',not(np.diff(it)>0).all())
                        check(prefix+'exact_boundary',not(it==cfg['pulse_end']).any())
                        check(prefix+'boundary_sample',not np.array_equal(values[through-1],data['boundary_before']))
                        boundary=float(abs(data['boundary_before']-data['boundary_after']).max())
                        maxima['boundary_continuity']=max(maxima['boundary_continuity'],boundary)
                        check(prefix+'split_continuity',boundary)
                        expected_signal=receptor_input(cfg,arm,times,values[:,4*n:5*n],target)
                        check(prefix+'signal',abs(data['signal']-expected_signal).max())
                        maxima['signal_reconstruction']=max(maxima['signal_reconstruction'],float(abs(data['signal']-expected_signal).max()))
                        rates=augmented_rates(cfg,values,expected_signal,V,L)
                        error=float(abs(rates-data['rhs']).max());maxima['rhs_reconstruction']=max(maxima['rhs_reconstruction'],error)
                        check(prefix+'rhs',error,cfg['limits']['independent_rhs'])
                        initial_rhs[ri,arm]=rates[0]
                        for ti,t in enumerate(cfg['readout_times']):
                            hi=round(t/cfg['sample_interval']);lo=round((t-cfg['readout_window'])/cfg['sample_interval'])
                            mean=((values[hi,5*n:7*n]-values[lo,5*n:7*n])/cfg['readout_window']).reshape(n,2)
                            error=float(abs(mean-data['window_GN'][ti]).max());maxima['window_reconstruction']=max(maxima['window_reconstruction'],error)
                            check(prefix+f'window/{ti}',error,cfg['limits']['independent_window'])
                            raw[ci,ri,ti,ai,pi]=values[hi,:4*n].reshape(n,4)
                            ligand[ci,ri,ti,ai,pi]=values[hi,4*n:5*n]
                            signal_marks[ci,ri,ti,ai,pi]=expected_signal[hi]
                        windows[ci,ri,:,ai,pi]=data['window_GN']
                        for label,states in [('sampled',values),('internal',iy)]:
                            z=states[:,:5*n]/box_scales
                            violation=max(0.,float(-z.min()),float((z-1.).max(initial=0.)))
                            maxima['physical_box']=max(maxima['physical_box'],violation)
                            F=states[:,4*n:5*n];origin=initial['initial_total'][pi]
                            scale=np.maximum.reduce([np.full(len(states),origin),abs(states[:,-2]),abs(states[:,-1])])
                            budget=float((abs(F@V-origin-states[:,-2]+states[:,-1])/scale).max())
                            maxima['relative_budget']=max(maxima['relative_budget'],budget)
                            flow=F@L.T
                            check(prefix+label+'/transport',float(abs(flow@V).max()),cfg['limits']['transport_sum'])
                            if label=='sampled':maxima['transport_sum']=max(maxima['transport_sum'],float((abs(flow@V)/np.maximum(1.,abs(flow)@V)).max()))
                        mask=it<=cfg['pulse_end']
                        prefixes[ri,arm]=digest_arrays(it[mask],iy[mask])
                        fullpaths[ri,arm]=digest_arrays(it,iy)
                        samples[ri,arm]=values.copy()
            for arm in cfg['arms']:
                maxima['solver_path']=max(maxima['solver_path'],float(abs((samples[0,arm][:,:5*n]-samples[1,arm][:,:5*n])/scales).max()))
            for ri in range(R):
                sham=initial_rhs[ri,'sham']
                for arm in cfg['arms']:
                    direction=0 if arm.startswith('low') else 1 if arm.startswith('high') else -1
                    target=int(initial['targets'][direction,pi]) if direction>=0 else -1
                    allowed=np.zeros(7*n+2,bool)
                    if target>=0:allowed[4*target+3]=True
                    maxima['intervention_locality']=max(maxima['intervention_locality'],float(abs((initial_rhs[ri,arm]-sham)[~allowed]).max()))
                    if target<0:maxima['ineligible_sham_equality']=max(maxima['ineligible_sham_equality'],float(not np.array_equal(samples[ri,arm],samples[ri,'sham'])),float(fullpaths[ri,arm]!=fullpaths[ri,'sham']))
                for direction in ['low','high']:
                    a,b=direction+'_withdraw',direction+'_hold'
                    maxima['prefix_equality']=max(maxima['prefix_equality'],float(not np.array_equal(samples[ri,a][:through],samples[ri,b][:through])))
                    maxima['internal_prefix_equality']=max(maxima['internal_prefix_equality'],float(prefixes[ri,a]!=prefixes[ri,b]))
    maxima['solver_window']=float(abs((windows[:,0]-windows[:,1])/B[:2]).max())
    return dict(windows=windows,raw=raw,ligand=ligand,signal=signal_marks,maxima=maxima,
        case_numeric=case_numeric,Fbound=Fbound)


def outcomes(cfg,initial,windows,raw,signals):
    """Csource,Msolver,T,A,P,n observations; fixed target flags C,M,D,P."""
    B=bounds(cfg['parameters']);GN=windows/B[:2];codes=band_codes(windows,B)
    V=np.asarray(initial['capacities']);targets=np.asarray(initial['targets']);C,M,T,A,P,n=codes.shape
    eligible=targets>=0
    counts=np.stack([(codes==k).sum(-1) for k in range(4)],axis=-1)
    amounts=np.stack([np.sum((codes==k)*V,axis=-1) for k in range(4)],axis=-1)
    delta=GN-GN[:,:,:,0:1];distance=np.sqrt(np.mean(delta**2,-1))
    directed=np.full((C,M,T,2,P,2),np.nan);held_directed=np.full_like(directed,np.nan)
    target_GN=np.full((C,M,T,A,2,P,2),np.nan)
    tcodes=np.full((C,M,T,A,2,P),-1,int)
    target_distance=np.full(tcodes.shape,np.nan);target_signal=np.full(tcodes.shape,np.nan)
    source_distance=np.full(tcodes.shape,np.nan)
    neighbor=np.full((C,M,T,2,P),np.nan);held_neighbor=np.full_like(neighbor,np.nan)
    non_target=np.full_like(neighbor,np.nan);held_non_target=np.full_like(neighbor,np.nan)
    for di in range(2):
        for pi in range(P):
            cell=targets[di,pi]
            if cell<0:continue
            sign=np.array([-1.,1.]) if di==0 else np.array([1.,-1.])
            directed[:,:,:,di,pi]=delta[:,:,:,1+di,pi,cell]*sign
            held_directed[:,:,:,di,pi]=delta[:,:,:,3+di,pi,cell]*sign
            target_GN[:,:,:,:,di,pi]=GN[:,:,:,:,pi,cell]
            tcodes[:,:,:,:,di,pi]=codes[:,:,:,:,pi,cell]
            target_distance[:,:,:,:,di,pi]=distance[:,:,:,:,pi,cell]
            target_signal[:,:,:,:,di,pi]=signals[:,:,:,:,pi,cell]
            source_distance[:,:,:,:,di,pi]=np.sqrt(np.mean((GN[:,:,:,:,pi,cell]-initial['donor_GN'][:,pi,cell][:,None,None,None,:]/B[:2])**2,-1))
            neighbors=np.array([(cell-1)%n,(cell+1)%n]);others=np.flatnonzero(np.arange(n)!=cell)
            for arm,destination,other_destination in [(1+di,neighbor,non_target),(3+di,held_neighbor,held_non_target)]:
                selected=delta[:,:,:,arm,pi]
                destination[:,:,:,di,pi]=np.sqrt(np.mean(np.take(selected,neighbors,axis=-2)**2,axis=(-2,-1)))
                other_destination[:,:,:,di,pi]=np.sqrt(np.mean(np.take(selected,others,axis=-2)**2,axis=(-2,-1)))
    original=np.array([1,0])[None,None,:,None];opposite=np.array([0,1])[None,None,:,None]
    withdrawn_codes=np.stack([tcodes[:,:,:,1,0],tcodes[:,:,:,2,1]],axis=3)
    held_codes=np.stack([tcodes[:,:,:,3,0],tcodes[:,:,:,4,1]],axis=3)
    sham_codes=tcodes[:,:,:,0]
    withdrawn_distance=np.stack([target_distance[:,:,:,1,0],target_distance[:,:,:,2,1]],axis=3)
    effective=eligible[None,None]&(withdrawn_codes[:,:,0]==opposite)&(directed[:,:,0]>.1).all(-1)
    sham_stable=eligible[None,None]&(sham_codes==original[:,:,None]).all(2)
    recovered=effective&sham_stable&(withdrawn_codes[:,:,1:]==original[:,:,None]).all(2)&(withdrawn_distance[:,:,1:]<=.05).all(2)
    persisted=effective&(withdrawn_codes[:,:,1:]==opposite[:,:,None]).all(2)
    coexpressed=effective&(withdrawn_codes[:,:,1:]==2).all(2)
    other=effective&(withdrawn_codes[:,:,1:]==3).all(2)
    unresolved=effective&~recovered&~persisted
    ineffective=eligible[None,None]&~effective
    ineligible=np.broadcast_to(~eligible,(C,M,2,P)).copy()
    held_at=eligible[None,None,None]&(held_codes==opposite[:,:,None])&(held_directed>.1).all(-1)
    flags=dict(effective=effective,sham_stable=sham_stable,sham_unstable=eligible[None,None]&~sham_stable,recovered=recovered,persisted=persisted,
        coexpressed=coexpressed,other=other,unresolved=unresolved,ineffective=ineffective,ineligible=ineligible,
        held_effective=held_at[:,:,0],held_sustained=held_at.all(2))
    robust={key+'_both':value.all(0) for key,value in flags.items()};robust['eligible']=eligible
    mismatches={key:np.argwhere(value[0]!=value[1]).tolist() for key,value in flags.items()}
    mismatches.update(target_codes=np.argwhere(tcodes[0]!=tcodes[1]).tolist(),target_GN_difference=target_GN[0]-target_GN[1])
    result=dict(source_dt=initial['source_dt'],source_codes=initial['source_codes'],targets=targets,eligible=eligible,
        source_sensitive=np.logical_or.reduce([v[0]!=v[1] for v in flags.values()]),
        GN=GN,codes=codes,counts=counts,capacity_fractions=amounts/V.sum(),
        directed=directed,held_directed=held_directed,target_codes=tcodes,target_GN=target_GN,
        target_rms_vs_sham=target_distance,target_signal=target_signal,target_rms_from_source=source_distance,
        cell_rms_vs_sham=distance,population_rms_vs_sham=np.sqrt(np.mean(delta**2,axis=(-2,-1))),
        raw_full_rms_vs_sham=np.sqrt(np.mean(((raw-raw[:,:,:,0:1])/B)**2,axis=(-2,-1))),
        neighbor_rms_vs_sham=neighbor,held_neighbor_rms_vs_sham=held_neighbor,
        non_target_rms_vs_sham=non_target,held_non_target_rms_vs_sham=held_non_target,
        **flags,robust=robust,source_mismatches=mismatches)
    return clean(result)


def clean(value):
    if isinstance(value,np.ndarray):return clean(value.tolist())
    if isinstance(value,dict):return {k:clean(v) for k,v in value.items()}
    if isinstance(value,(tuple,list)):return [clean(v) for v in value]
    if isinstance(value,float) and not np.isfinite(value):return None
    return value


def compare_output(check,name,actual,expected,tolerance=1e-11):
    """Null targets are explicit missing observations, never numerical zeros."""
    if expected is None:check(name,actual is not None)
    elif isinstance(expected,dict):
        check(name+'/keys',set(actual)!=set(expected))
        for k,v in expected.items():
            if k in actual:compare_output(check,name+'/'+k,actual[k],v,tolerance)
    elif isinstance(expected,list):
        try:array=np.asarray(expected)
        except ValueError:array=np.asarray(expected,dtype=object)
        if array.dtype.kind in 'biuf' and array.size:compare_structure(check,name,actual,expected,tolerance)
        else:
            check(name+'/length',len(actual)!=len(expected))
            for k,(a,b) in enumerate(zip(actual,expected)):compare_output(check,name+'/'+str(k),a,b,tolerance)
    else:compare_structure(check,name,actual,expected,tolerance)


FLAG_NAMES=['effective','held_effective','held_sustained','sham_stable','sham_unstable',
    'recovered','persisted','coexpressed','other','unresolved','ineffective','ineligible']


def response_rows(cfg,out):
    """Exact preparation denominators; solvers and clocks are not replicates."""
    rows=[];robust=[];P=cfg['populations'];eligible=np.asarray(out['eligible'])
    for ci in range(2):
        for mi,solver in enumerate(cfg['solvers']):
            for di,direction in enumerate(['low','high']):
                observations=[]
                for pi in range(P):
                    observations.append(dict(population_id=pi,target=int(out['targets'][di][pi]),eligible=bool(eligible[di,pi]),
                        **{k:bool(out[k][ci][mi][di][pi]) for k in FLAG_NAMES}))
                rows.append(dict(source_clock=ci,source_dt=out['source_dt'][ci],solver=solver,direction=direction,
                    eligible_count=int(eligible[di].sum()),effective_count=sum(x['effective'] for x in observations),
                    effective_sham_stable_count=sum(x['effective'] and x['sham_stable'] for x in observations),
                    preparations=observations,totals={k:sum(x[k] for x in observations) for k in FLAG_NAMES}))
    for mi,solver in enumerate(cfg['solvers']):
        for di,direction in enumerate(['low','high']):
            observations=[]
            for pi in range(P):
                observations.append(dict(population_id=pi,target=int(out['targets'][di][pi]),eligible=bool(eligible[di,pi]),
                    **{k:bool(out['robust'][k+'_both'][mi][di][pi]) for k in FLAG_NAMES}))
            robust.append(dict(solver=solver,direction=direction,all_preparations=P,eligible_count=int(eligible[di].sum()),
                effective_both_count=sum(x['effective'] for x in observations),sham_stable_both_count=sum(x['sham_stable'] for x in observations),
                effective_and_stable_both_count=sum(x['effective'] and x['sham_stable'] for x in observations),
                recovered_both_count=sum(x['recovered'] for x in observations),
                preparations=observations,totals={k:sum(x[k] for x in observations) for k in FLAG_NAMES}))
    return rows,robust


def numerical_reconstruction(cfg,collected,out):
    limits=cfg['limits'];maxima=collected['maxima'];expected=dict(collected['case_numeric'])
    thresholds=dict(source_equality=limits['source_equality'],physical_box=limits['physical_box'],relative_budget=limits['relative_budget'],
        window_reconstruction=limits['independent_window'],boundary_continuity=0.,intervention_locality=0.,
        prefix_equality=limits['prefix_equality'],internal_prefix_equality=limits['prefix_equality'],
        solver_path=limits['normalized_solver_path'],solver_window=limits['solver_window'],rhs_reconstruction=limits['independent_rhs'],
        signal_reconstruction=0.,transport_sum=limits['transport_sum'],ineligible_sham_equality=0.)
    for name,value in maxima.items():expected[name]=(float(value),float(thresholds[name]))
    disagreements=sum(int(np.count_nonzero(np.asarray(out[k])[:,0]!=np.asarray(out[k])[:,1])) for k in ['codes',*FLAG_NAMES])
    expected['solver_decision_disagreements']=(disagreements,limits['solver_decision_disagreements'])
    return [dict(name=k,value=v,limit=l,passed=bool(np.isfinite(v) and v<=l)) for k,(v,l) in expected.items()]


def audit(root):
    started=time.perf_counter();root=Path(root);read=lambda name:json.loads((root/name).read_text())
    cfg,result=read('registration.json'),read('result.json');initial=dict(np.load(root/'initial.npz',allow_pickle=False))
    checks=[]
    def check(name,value,limit=0.):
        checks.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(np.isfinite(value) and value<=limit)))
    check('registration_hash',sha(root/'registration.json')!=result['protocol_sha256'])
    launch=read('launch.json');check('launch/registration_hash',launch['protocol_sha256']!=sha(root/'registration.json'))
    for name,pin in result['artifact_hashes'].items():check('artifact/'+name,sha(root/name)!=pin)
    repo=Path(__file__).resolve().parents[2]
    for name,pin in read('sources.json').items():
        relative=Path(name)
        if relative.is_absolute():relative=relative.relative_to(repo)
        check('snapshot/'+str(relative),sha(root/'source'/relative)!=pin)
        check('live/'+str(relative),sha(repo/relative)!=pin)
    for label,spec in [('parent',cfg['parent']),*[(k,v) for k,v in cfg.get('provenance',{}).items()]]:
        parent=Path(spec['root'])
        for name,pin in spec['hashes'].items():check(label+'/pin/'+name,sha(parent/name)!=pin)
        old= json.loads((parent/'result.json').read_text());qualified=json.loads((parent/'independent_audit.json').read_text())
        check(label+'/qualified',not(old['numerical_pass'] and qualified['qualified']))
    parent=Path(cfg['parent']['root']);oldcfg=json.loads((parent/'registration.json').read_text())
    s=cfg['source'];ci=s['timestep_indices'];si=s['sample_index'];wi=s['readout_index']
    with np.load(parent/'arrays.npz',allow_pickle=False) as data:
        for field,parent_key in [('x','state'),('F','ligand'),('production','production'),('degradation','degradation')]:
            check('source/'+field,not np.array_equal(initial[field],data['divided_'+parent_key][ci,si]))
        check('source/donor_GN',not np.array_equal(initial['donor_GN'],data['divided_window_GN'][ci,wi]))
        for field,parent_key in [('ids','ids'),('capacities','capacities_divided')]:check('source/'+field,not np.array_equal(initial[field],data[parent_key]))
        check('source/timesteps',not np.array_equal(initial['source_dt'],data['dt'][ci]))
        check('source/time',data['post_times'][si]!=s['time'])
    with np.load(parent/'initial.npz',allow_pickle=False) as data:check('source/budget_origin',not np.array_equal(initial['initial_total'],data['initial_total']))
    codes,targets=source_targets(cfg,initial['donor_GN'])
    check('source/tags',not np.array_equal(initial['source_codes'],codes))
    check('source/targets',not np.array_equal(initial['targets'],targets))
    for k in ['parameters','ligand_parameters','diffusivity','populations','initial_ligand']:check('source/unchanged/'+k,cfg[k]!=oldcfg[k])
    check('bounded/source',ci!=[0,1] or si!=-1 or wi!=-1 or s['time']!=200.)
    check('bounded/cohort',cfg['populations']!=24 or cfg['cells']!=32 or not np.array_equal(initial['ids'],np.arange(24)))
    check('bounded/capacities',not np.array_equal(initial['capacities'],np.tile([.45,.55],16)) or not np.array_equal(initial['capacities'],cfg['capacities']))
    check('bounded/arms',cfg['arms']!=ARMS)
    check('bounded/cue',cfg['low_gain']!=.25 or cfg['high_offset']!=.12 or cfg['pulse_end']!=50.)
    check('bounded/clock',cfg['duration']!=150. or cfg['readout_times']!=[50.,100.,150.] or cfg['readout_window']!=10. or cfg['sample_interval']!=1.)
    check('bounded/solvers',list(cfg['solvers'])!=['BDF','Radau'] or cfg['primary_solver']!='Radau')
    check('bounded/solver_accuracy',any(v!={'method':k,'rtol':1e-9,'atol':1e-11} for k,v in cfg['solvers'].items()))
    expected_tasks=[dict(source_clock=c,pi=p,arm=a,solver=m,key=f'c{c}-{p:02d}-{a}-{m}')
        for c in range(2) for p in range(cfg['populations']) for a in ARMS for m in cfg['solvers']]
    check('launch/task_set',launch['tasks']!=expected_tasks)
    check('bounded/task_budget',len(expected_tasks)!=cfg['maximum_integrations'] or 2*len(expected_tasks)!=cfg['maximum_segments'])
    check('cases/coverage',{p.stem for p in (root/'cases').glob('*.npz')}!={t['key'] for t in expected_tasks})
    records={r['key']:r for r in result['cases']}
    check('cases/record_coverage',set(records)!={t['key'] for t in expected_tasks} or len(records)!=len(result['cases']))
    for task in expected_tasks:
        key=task['key'];record=records.get(key)
        if record is None:continue
        check('cases/record/'+key,any(record[k]!=v for k,v in task.items()) or not record['success'])
        check('cases/hash/'+key,sha(root/'cases'/(key+'.npz'))!=record['sha256'])
        check('cases/segments/'+key,len(record['segments'])!=2 or any(not(s['success'] and s['reached_end']) for s in record['segments']))
    V=np.asarray(initial['capacities']);geometry=ring_geometry(V,cfg['diffusivity']);L=geometry['delta'];K=geometry['stiffness']
    check('transport/symmetry',abs(K-K.T).max(),cfg['limits']['operator_identity'])
    check('transport/constant',abs(L@np.ones(len(V))).max(),cfg['limits']['operator_identity'])
    check('transport/conservation',abs(V@L).max(),cfg['limits']['operator_identity'])
    check('transport/conductances',abs(geometry['conductance'][np.arange(32),(np.arange(32)+1)%32]-.165).max(),cfg['limits']['operator_identity'])
    receipt=read('source_preflight.json');snapshot=read('sources.json')
    check('preflight/snapshot',sha(root/'source_preflight.json')!=snapshot['docs/local_profile_challenge_preflight.json'])
    for name,pin in receipt['input_hashes'].items():check('preflight/input/'+name,sha(root/'source'/name)!=pin)
    check('preflight/qualified',not receipt['passed'])
    compare_output(check,'preflight/targets',receipt['targets'],targets.tolist())
    compare_output(check,'preflight/source_clocks',receipt['source_clocks'],initial['source_dt'].tolist())
    compare_output(check,'preflight/ids',receipt['source_preparations'],initial['ids'].tolist())
    candidates=[np.all(codes==code,axis=0).sum(-1).tolist() for code in [1,0]]
    compare_output(check,'preflight/candidates',receipt['common_band_candidate_counts'],candidates)
    compare_output(check,'preflight/eligible',receipt['eligible_preparations'],(targets>=0).sum(-1).tolist())
    compare_output(check,'preflight/source_bands',receipt['source_band_disagreements'],np.argwhere(codes[0]!=codes[1]).tolist())
    B=bounds(cfg['parameters']);x,F=initial['x'],initial['F']
    differences=np.maximum(abs((x[0]-x[1])/B).max((1,2)),abs((F[0]-F[1])/cfg['initial_ligand']).max(-1))
    compare_output(check,'preflight/full_source_sensitivity',receipt['source_normalized_path_difference_by_preparation'],differences.tolist())
    target_differences=[]
    for direction in targets:
        target_differences.append([None if target<0 else float(max(abs((x[0,pi,target]-x[1,pi,target])/B).max(),
            abs(F[0,pi,target]-F[1,pi,target])/cfg['initial_ligand'])) for pi,target in enumerate(direction)])
    compare_output(check,'preflight/target_source_sensitivity',receipt['selected_target_normalized_source_difference'],target_differences)
    Nbound=max(float(B[1]),float(x[...,1].max()));Fbound=max(float(F.max()),float(source(cfg['ligand_parameters'],Nbound)/cfg['ligand_parameters']['kdf']))
    for name,value in dict(total_capacity=V.sum(),invariant_N_bound=Nbound,invariant_F_bound=Fbound,
            low_reception_upper_bound=cfg['low_gain']*Fbound,high_reception_lower_bound=cfg['high_offset']).items():
        compare_output(check,'preflight/'+name,receipt[name],float(value))
    inherited=abs(initial['F']@V-initial['initial_total']-initial['production']+initial['degradation'])
    scale=np.maximum.reduce([np.broadcast_to(initial['initial_total'],inherited.shape),abs(initial['production']),abs(initial['degradation'])])
    check('source/inherited_budget',float((inherited/scale).max()),cfg['limits']['relative_budget'])
    collected=collect_cases(cfg,initial,root,check)
    calculated=outcomes(cfg,initial,collected['windows'],collected['raw'],collected['signal'])
    compare_output(check,'reported/readouts',result['readouts'],calculated)
    rows,robust=response_rows(cfg,calculated)
    compare_output(check,'reported/rows',result['rows'],rows)
    compare_output(check,'reported/robust_rows',result['robust_rows'],robust)
    numerical=numerical_reconstruction(cfg,collected,calculated);produced={c['name']:c for c in result['numerical_checks']}
    check('reported/numerical_names',set(produced)!={c['name'] for c in numerical} or len(produced)!=len(result['numerical_checks']))
    for item in numerical:
        if item['name'] in produced:compare_output(check,'reported/numerical/'+item['name'],produced[item['name']],item)
    expected_pass=all(c['passed'] for c in numerical)
    check('reported/numerical_pass',result['numerical_pass']!=expected_pass)
    for key,expected in dict(complete=True,trajectory_count=len(expected_tasks),solver_segments=2*len(expected_tasks),new_developmental_histories=0,
            cue_effectiveness_is_numerical_gate=False,source_clock_sensitivity_is_numerical_gate=False).items():check('reported/'+key,result[key]!=expected)
    check('reported/ligand_bound',abs(result['endogenous_ligand_bound']-collected['Fbound']),1e-14)
    return dict(version='local-profile-challenge-independent-audit-v1',passed=all(c['passed'] for c in checks),
        numerical_pass=expected_pass,qualified=all(c['passed'] for c in checks) and expected_pass,
        checks=checks,numerical_checks=numerical,rows=rows,robust_rows=robust,
        source_sensitive=calculated['source_sensitive'],result_sha256=sha(root/'result.json'),elapsed_seconds=time.perf_counter()-started,
        limitations='Saved source/cue/local transport/rate/window/budget/solver/response reconstruction. Source-clock sensitivity is reported separately; restoration is network-supported, not autonomous identity.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root');args=p.parse_args();result=audit(args.root)
    (Path(args.root)/'independent_audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(qualified=result['qualified'],checks=len(result['checks']),numerical_checks=len(result['numerical_checks']),
        failed=[c for c in result['checks']+result['numerical_checks'] if not c['passed']])))
    raise SystemExit(0 if result['qualified'] else 1)

