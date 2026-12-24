"""Independent saved-array reconstruction for the bounded identity continuations.

This reader does not import the producer, its readout code, or its mechanics/
chemistry wrappers. Physical rates, conservative transport, event maps and
profile decisions are reconstructed here from registration and saved arrays.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import hashlib
import json
from functools import lru_cache
from pathlib import Path
import re
import time

import numpy as np


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024*1024), b''):
            digest.update(block)
    return digest.hexdigest()


class Checks:
    def __init__(self):
        self.rows = []

    def bound(self, name, value, limit):
        value, limit = float(value), float(limit)
        passed = bool(np.isfinite(value) and value <= limit)
        self.rows.append(dict(name=str(name), value=value, limit=limit, passed=passed))
        return passed

    def equal(self, name, actual, expected):
        if isinstance(actual, np.ndarray) or isinstance(expected, np.ndarray):
            same = np.array_equal(np.asarray(actual), np.asarray(expected))
        else:
            same = actual == expected
        return self.bound(name, 0 if same else 1, 0)

    @property
    def passed(self):
        return all(row['passed'] for row in self.rows)


def _hill(x, k, power):
    xp = np.asarray(x)**power
    return xp/(k**power+xp)


def independent_rates(cfg, x, signal):
    """Full GNRE production/loss, written directly from the published equations."""
    p = cfg['parameters']; x = np.asarray(x)
    G, N, R, E = np.moveaxis(x, -1, 0)
    signal = np.asarray(signal)
    production = np.stack([
        (p['vsg1']*_hill(E,p['Kag1'],p['r'])+p['vsg2']*_hill(G,p['Kag2'],p['s']))
        *(1-_hill(N,p['Kig'],p['q'])),
        (p['vsn1']*(1-_hill(E,p['Kin1'],p['u']))+p['vsn2']*_hill(N,p['Kan'],p['v']))
        *(1-_hill(G,p['Kin2'],p['w'])),
        p['vsfr2']*_hill(G,p['Kafr'],1)+p['vsfr1']*(1-_hill(N,p['Kifr'],1)),
        p['va']*R*signal/(signal+p['Kd'])*(1-E)/(p['Ka']+1-E)],axis=-1)
    loss = np.stack([p['kdg']*G,p['kdn']*N,p['kdfr']*R,
                     p['vin']*E/(p['Ki']+E)],axis=-1)
    return production, loss


def independent_flow(cfg, state, capacities, context):
    """Paired periodic face fluxes, or conservative finite shared secretion."""
    V = np.asarray(capacities); n = len(V); z = np.asarray(state)
    x = z[..., :4*n].reshape(z.shape[:-1]+(n,4)); F = z[..., 4*n:5*n]
    l = cfg['ligand_parameters']
    q = l['basal']+l['vsf']*_hill(x[...,1],l['Kaf'],l['z'])
    if context == 'shared':
        flow = np.sum(V*q,axis=-1,keepdims=True)/V.sum()-q
    elif context == 'local':
        conductance = cfg['diffusivity']/((V+np.roll(V,-1))/2)
        forward = conductance*(np.roll(F,-1,axis=-1)-F)
        flow = (forward-np.roll(forward,1,axis=-1))/V
    else:
        raise ValueError('Undeclared transport context')
    return flow, q


def independent_rhs(cfg, state, capacities, context, signal):
    V=np.asarray(capacities); n=len(V); z=np.asarray(state)
    if z.shape[-1] != 16*n:
        raise ValueError('A full16n receiver state is required')
    x=z[..., :4*n].reshape(z.shape[:-1]+(n,4)); F=z[...,4*n:5*n]
    P,D=independent_rates(cfg,x,signal); flow,q=independent_flow(cfg,z,V,context)
    out=np.zeros_like(z,dtype=float)
    out[..., :4*n]=(P-D).reshape(z.shape[:-1]+(4*n,))
    out[...,4*n:5*n]=q-cfg['ligand_parameters']['kdf']*F+flow
    out[...,5*n:7*n]=x[...,:2].reshape(z.shape[:-1]+(2*n,))
    out[...,7*n:10*n]=(V[:,None]*P[...,:3]).reshape(z.shape[:-1]+(3*n,))
    out[...,10*n:13*n]=(V[:,None]*D[...,:3]).reshape(z.shape[:-1]+(3*n,))
    out[...,13*n:14*n]=V*q
    out[...,14*n:15*n]=V*cfg['ligand_parameters']['kdf']*F
    out[...,15*n:16*n]=V*flow
    return out


def physical_scales(cfg,n):
    p=cfg['parameters'];l=cfg['ligand_parameters']
    B=np.array([(p['vsg1']+p['vsg2'])/p['kdg'],
                (p['vsn1']+p['vsn2'])/p['kdn'],
                (p['vsfr1']+p['vsfr2'])/p['kdfr'],1.])
    return B, np.r_[np.tile(B,n),np.full(n,cfg.get('initial_ligand',cfg['common_signal']))]


def profile_tags(cfg,GN):
    B,_=physical_scales(cfg,1)
    GN=np.asarray(GN)/B[:2]
    tags=np.full(GN.shape[:-1],'Other',dtype='U5')
    tags[(GN[...,0]>=.25)&(GN[...,1]>=.25)]='C'
    tags[(GN[...,0]>=.8)&(GN[...,1]<=.1)]='G'
    tags[(GN[...,1]>=.8)&(GN[...,0]<=.1)]='N'
    return tags


def _codes(cfg,GN):
    names=profile_tags(cfg,GN)
    return np.select([names=='N',names=='G',names=='C'],[0,1,2],default=3).astype(int)


def _ratio_arrays(case,wi,marker,origins,extra100=False):
    p=f'w{wi}_';n=len(case[p+'capacities'])
    actual=case[p+'state'][7*n:10*n].reshape(n,3)[:,marker]
    output={}
    for origin in origins:
        stock=np.asarray(case[p+f'marker_amount{origin}'])[:,marker]
        if extra100 and origin==150:
            stock=np.maximum(stock,case[p+'marker_amount100'][:,marker])
        new=actual-np.asarray(case[p+f'production_origin{origin}'])[:,marker]
        output[str(origin)]=new/np.maximum(stock,1e-300)
    return output


def _retention(cfg,case,code,marker,windows,origins,extra100=False):
    observed=[];ratios=[];present=True;minimum=float('inf')
    for wi in windows:
        mask=np.asarray(case[f'w{wi}_target'],bool)
        present=present and bool(mask.any())
        observed.append(_codes(cfg,case[f'w{wi}_GN'])[mask].tolist())
        allratios=_ratio_arrays(case,wi,marker,origins,extra100)
        ratios.append({k:v[mask].tolist() for k,v in allratios.items()})
        if mask.any():
            minimum=min([minimum]+[float(a[mask].min()) for a in allratios.values()])
    strict=present and all(all(k==code for k in row) for row in observed)
    regen=present and minimum>=cfg['limits']['new_production_ratio']
    return dict(present=present,strict=bool(strict),regenerated=bool(regen),
                retained_regenerated=bool(strict and regen),codes=observed,
                minimum_production_ratio=minimum if np.isfinite(minimum) else None,
                production_ratios=ratios)


def _identity(row):
    return {name:row[name] for name in ('context','source_clock','pi','solver')}


def reconstruct_replay(cfg,row,G,N):
    g=_retention(cfg,G,1,0,(0,1),(150,));n=_retention(cfg,N,0,1,(0,1),(150,))
    B,_=physical_scales(cfg,1);distance=[]
    for wi in range(2):
        mask=np.asarray(G[f'w{wi}_target'],bool)
        if not np.array_equal(mask,N[f'w{wi}_target']):
            raise ValueError('Compared replay targets disagree')
        separation=(G[f'w{wi}_GN'][mask]-N[f'w{wi}_GN'][mask])/B[:2]
        distance.append(np.sqrt(np.sum(separation**2,axis=1)/2).tolist())
    return dict(_identity(row),donor_origin=row['donor_origin'],G_retention=g,N_retention=n,
                conditional_memory=bool(g['retained_regenerated'] and n['retained_regenerated']),
                selected_GN_distances=distance)


def reconstruct_inheritance(cfg,row,case,undivided):
    marker=1 if row['origin']=='pulse' else 0;code=0 if marker else 1
    pre=_retention(cfg,case,code,marker,(0,),(200,))
    late=_retention(cfg,case,code,marker,(1,2),(200,225))
    B,_=physical_scales(cfg,1);distance=[]
    for wi in (1,2):
        p=f'w{wi}_';mask=np.asarray(case[p+'target'],bool)
        parent=np.arange(len(mask)) if row['arm']=='native_no_birth' else np.asarray(case[p+'parent_index'],int)
        displacement=(case[p+'GNRE']-undivided[p+'GNRE'][parent])/B
        distance.append(np.sqrt(np.sum(displacement[mask]**2,axis=1)/4).tolist())
    fidelity=bool(late['retained_regenerated'] and all(v<=cfg['limits']['return_distance'] for a in distance for v in a))
    return dict(_identity(row),origin=row['origin'],arm=row['arm'],prebirth_established=pre['retained_regenerated'],
                prebirth=pre,late=late,established_inheritance=bool(pre['retained_regenerated'] and late['retained_regenerated']),
                no_birth_profile_fidelity=fidelity,selected_distances_to_no_birth=distance)


def reconstruct_reverse(cfg,row,sham,pulse):
    B,_=physical_scales(cfg,1);mask=np.asarray(pulse['w0_target'],bool);eligible=bool(mask.any())
    pc=np.asarray([_codes(cfg,pulse[f'w{i}_GN']) for i in range(3)])
    sc=np.asarray([_codes(cfg,sham[f'w{i}_GN']) for i in range(3)])
    delta=(pulse['w0_GN']-sham['w0_GN'])/B[:2]
    d=np.sqrt(np.sum(delta**2,axis=1)/2);floor=cfg['limits']['response_floor']
    causal=(pc[0]==1)&(sc[0]==0)&(delta[:,0]>=floor)&(delta[:,1]<=-floor)&(d>=floor)
    effective=bool(eligible and np.all(causal[mask]))
    stable=bool(eligible and np.all(sc[1:,mask]==0))
    g=_retention(cfg,pulse,1,0,(1,2),(150,125),True)
    n=_retention(cfg,pulse,0,1,(1,2),(150,125),True)
    distances=[]
    for wi in (1,2):
        difference=(pulse[f'w{wi}_GNRE']-sham[f'w{wi}_GNRE'])/B
        distances.append(np.sqrt(np.sum(difference[mask]**2,axis=1)/4).tolist())
    near=eligible and all(v<=cfg['limits']['return_distance'] for a in distances for v in a)
    persistent=bool(effective and stable and g['retained_regenerated'])
    recovery=bool(effective and stable and n['retained_regenerated'] and near)
    category=('no_target' if not eligible else 'ineffective_or_noncausal_instruction' if not effective else
              'persistent_regenerated_G' if persistent else 'regenerated_N_recovery' if recovery else 'mixed_or_unresolved')
    return dict(_identity(row),target_parent=int(pulse['target_parent']),eligible=eligible,
                effective_instruction=effective,persistent_G=persistent,recovered_N=recovery,
                sham_N150=bool(eligible and np.all(sc[0,mask]==0)),late_sham_N=stable,
                pulse_codes=pc[:,mask].tolist(),sham_codes=sc[:,mask].tolist(),
                directed_GN_delta150=delta[mask].tolist(),distances_to_sham=distances,
                G_regeneration=g,N_regeneration=n,category=category)


def _task_key(row):
    base=tuple(row[k] for k in ('panel','context','source_clock','pi','solver'))
    if row['panel']=='replay':return base+(row['receiver_origin'],row['donor_origin'])
    if row['panel']=='inheritance':return base+(row['origin'],row['arm'])
    return base+(row['cue'],)


def reconstruct_report(cfg,index,loader):
    """Rebuild every registered count and selected-profile category independently."""
    cases={_task_key(r):r for r in index}
    if len(cases)!=len(index):raise ValueError('Duplicate path in case index')
    replays=[];births=[];reverse=[]
    for row in index:
        key=_task_key(row);base=key[:5]
        if row['panel']=='replay' and row['receiver_origin']=='sham':
            replays.append(reconstruct_replay(cfg,row,loader(row),loader(cases[base+('pulse',row['donor_origin'])])))
        if row['panel']=='inheritance':
            births.append(reconstruct_inheritance(cfg,row,loader(row),loader(cases[base+(row['origin'],'native_no_birth')])))
        if row['panel']=='reverse' and row['cue']=='sham':
            reverse.append(reconstruct_reverse(cfg,row,loader(row),loader(cases[base+('pulse',)])))
    grouped=[];disagreements=[]
    panels=[('replay',replays,('donor_origin',),('conditional_memory',)),
            ('inheritance',births,('origin','arm'),('prebirth_established','established_inheritance','no_birth_profile_fidelity')),
            ('reverse',reverse,(),('eligible','effective_instruction','persistent_G','recovered_N'))]
    for panel,rows,extra,outcomes in panels:
        buckets=defaultdict(list);paired=defaultdict(list)
        for row in rows:
            buckets[tuple(row[k] for k in ('context','source_clock','solver',*extra))].append(row)
            paired[tuple(row[k] for k in ('context','pi',*extra))].append(row)
        for key,values in sorted(buckets.items()):
            item=dict(zip(('context','source_clock','solver',*extra),key));item.update(panel=panel,preparations=len(values))
            for name in outcomes:
                ids=[r['pi'] for r in values if r[name]]
                item[name+'_count']=len(ids);item[name+'_ids']=ids
            grouped.append(item)
        comparison=(*outcomes,'category') if panel=='reverse' else outcomes
        for key,values in paired.items():
            mismatch=[name for name in comparison if len({str(r[name]) for r in values})!=1]
            if len(values)!=4 or mismatch:
                disagreements.append(dict(panel=panel,key=list(key),alternatives=len(values),fields=mismatch))
    return dict(replay_rows=replays,inheritance_rows=births,reverse_rows=reverse,
                grouped=grouped,selected_outcome_disagreements=disagreements)


def compare_report(actual,expected,checks,path='reported'):
    """Compare all independently reconstructed fields; counts/decisions exact."""
    if isinstance(expected,dict):
        if not isinstance(actual,dict):
            checks.equal(path+'/type',type(actual).__name__,'dict');return
        for key,value in expected.items():
            if key not in actual:checks.equal(path+'/'+key+'/present',False,True)
            else:compare_report(actual[key],value,checks,path+'/'+key)
    elif isinstance(expected,list):
        if not isinstance(actual,list):
            checks.equal(path+'/type',type(actual).__name__,'list');return
        checks.equal(path+'/length',len(actual),len(expected))
        for index,(a,e) in enumerate(zip(actual,expected)):
            compare_report(a,e,checks,path+'/'+str(index))
    elif isinstance(expected,float):
        checks.bound(path,abs(float(actual)-expected),1e-10)
    else:
        checks.equal(path,actual,expected)


def independently_divide(state, capacities):
    """Independent algebraic map for a concentration-copy whole-population birth."""
    z=np.asarray(state);V=np.asarray(capacities);n=len(V)
    f=np.tile([.45,.55],n);result=np.empty(32*n)
    for start,width in ((0,4),(4,1),(5,2)):
        block=z[start*n:(start+width)*n].reshape(n,width)
        result[start*2*n:(start+width)*2*n]=np.repeat(block,2,axis=0).ravel()
    for start,width in ((7,3),(10,3),(13,1),(14,1),(15,1)):
        block=z[start*n:(start+width)*n].reshape(n,width)
        result[start*2*n:(start+width)*2*n]=(np.repeat(block,2,axis=0)*f[:,None]).ravel()
    return result,np.repeat(V,2)*f


def audit_phase(cfg,data,prefix,context,checks,case_key):
    """Rebuild receiver equations, all inherited budgets and observation arrays."""
    name=f'{case_key}/{prefix}'
    V=np.asarray(data[prefix+'capacities']);n=len(V)
    z=np.asarray(data[prefix+'state']);times=np.asarray(data[prefix+'times'])
    internal=np.asarray(data[prefix+'internal_state'])
    checks.equal(name+'shape',z.shape,(len(times),16*n))
    checks.equal(name+'accepted_finite',bool(np.isfinite(internal).all()),True)
    checks.equal(name+'sampled_finite',bool(np.isfinite(z).all()),True)
    checks.equal(name+'positive_capacity',bool(np.all(V>0)),True)
    checks.equal(name+'initial',z[0],data[prefix+'initial'])
    checks.equal(name+'accepted_initial',internal[0],z[0])
    checks.equal(name+'accepted_endpoint',internal[-1],z[-1])
    signal=np.asarray(data[prefix+'signal'])
    checks.bound(name+'nonnegative_signal',max(0.,-float(signal.min())),cfg['limits']['physical_box'])
    calculated=independent_rhs(cfg,z,V,context,signal)
    checks.bound(name+'rhs',float(np.max(np.abs(calculated-data[prefix+'rhs']))),cfg['limits']['independent_rhs'])
    flow,_=independent_flow(cfg,z,V,context)
    checks.bound(name+'flow',float(np.max(np.abs(flow-data[prefix+'flow']))),cfg['limits']['independent_rhs'])
    checks.bound(name+'transport_rate',float(np.max(np.abs(V*flow-data[prefix+'transport_rate']))),cfg['limits']['independent_rhs'])
    checks.bound(name+'paired_transport',float(np.max(np.abs(np.sum(V*flow,axis=1)))),cfg['limits']['transport_sum'])
    checks.equal(name+'natural_F',z[:,4*n:5*n],data[prefix+'natural_signal'])
    for which,states in (('sampled',z),('accepted',internal)):
        x=states[:,:4*n].reshape(-1,n,4);F=states[:,4*n:5*n]
        checks.bound(name+'/'+which+'_lower',max(0.,-float(states[:,:5*n].min())),cfg['limits']['physical_box'])
        checks.bound(name+'/'+which+'_E_upper',max(0.,float(x[:,:,3].max())-1),cfg['limits']['physical_box'])
        P=states[:,7*n:10*n].reshape(-1,n,3);D=states[:,10*n:13*n].reshape(-1,n,3)
        origin=np.asarray(data[prefix+'GNR_origin'])
        noise=np.asarray(data[prefix+'noise_amount']);projection=np.asarray(data[prefix+'projection_amount'])
        residual=V[:,None]*x[:,:,:3]-origin-P+D-noise-projection
        scale=np.maximum(1,np.abs(origin)+np.abs(P)+np.abs(D)+np.abs(noise)+np.abs(projection))
        checks.bound(name+'/'+which+'_gene_budget',float(np.max(np.abs(residual)/scale)),cfg['limits']['relative_gene_budget'])
        FP=states[:,13*n:14*n];FD=states[:,14*n:15*n];T=states[:,15*n:16*n]
        FO=np.asarray(data[prefix+'F_origin'])
        fres=V*F-FO-FP+FD-T
        fscale=np.maximum(1,np.abs(FO)+np.abs(FP)+np.abs(FD)+np.abs(T))
        checks.bound(name+'/'+which+'_ligand_budget',float(np.max(np.abs(fres)/fscale)),cfg['limits']['relative_ligand_budget'])
    return n


def audit_boundaries(cfg,data,checks,key):
    phases=sorted(int(m.group(1)) for k in data if (m:=re.fullmatch(r'phase([0-9]+)_times',k)))
    for phase in phases:
        p=f'phase{phase}_';b=f'boundary{phase}_';before=np.asarray(data[b+'state_before']);after=np.asarray(data[b+'state_after'])
        vb=np.asarray(data[b+'capacities_before']);va=np.asarray(data[b+'capacities_after'])
        kind=str(np.asarray(data[b+'kind']))
        expected,V=(independently_divide(before,vb) if kind=='division' else (before,vb))
        checks.equal(f'{key}/{b}map',after,expected)
        checks.equal(f'{key}/{b}capacities',va,V)
        checks.equal(f'{key}/{b}phase_initial',after,data[p+'state'][0])
        checks.bound(f'{key}/{b}total_capacity',abs(float(vb.sum()-va.sum())),cfg['limits']['event_conservation'])
        if phase:
            checks.equal(f'{key}/{b}previous_endpoint',before,data[f'phase{phase-1}_state'][-1])
        if kind=='division':
            paths=np.asarray(data[b+'path_after']);parents=np.asarray(data[b+'path_before'])
            wanted=np.asarray([str(path)+str(bit) for path in parents for bit in range(2)])
            checks.equal(f'{key}/{b}untruncated_paths',paths,wanted)
            checks.equal(f'{key}/{b}ancestor',data[b+'ancestor_after'],np.repeat(data[b+'ancestor_before'],2))
            checks.equal(f'{key}/{b}current_parent',data[b+'parent_index_after'],np.repeat(np.arange(len(vb)),2))
            checks.equal(f'{key}/{b}generation',data[b+'generation_after'],np.repeat(data[b+'generation_before'],2)+1)
            for mk in ('challenge_parent_index','replay_index'):
                if b+mk+'_before' in data:
                    checks.equal(f'{key}/{b}{mk}',data[b+mk+'_after'],np.repeat(data[b+mk+'_before'],2))
            f=np.tile([.45,.55],len(vb))
            for field in ('GNR_origin','F_origin','noise_amount','projection_amount'):
                val=np.asarray(data[b+field+'_before']);wanted=np.repeat(val,2,axis=0)*f.reshape((-1,)+(1,)*(val.ndim-1))
                checks.equal(f'{key}/{b}{field}',data[b+field+'_after'],wanted)
        # Every previously established stock/production origin must survive an
        # identity event or partition with the daughter capacity at a birth.
        for field in sorted(k[len(b):-len('_before')] for k in data
                            if k.startswith(b) and k.endswith('_before')
                            and re.fullmatch(r'(?:marker_amount|production_origin)[0-9]+',k[len(b):-len('_before')])):
            value=np.asarray(data[b+field+'_before'])
            wanted=value if kind!='division' else np.repeat(value,2,axis=0)*np.tile([.45,.55],len(vb))[:,None]
            checks.equal(f'{key}/{b}inherited_{field}',data[b+field+'_after'],wanted)
        for field in sorted(k[len(b):-len('_after')] for k in data
                            if k.startswith(b) and k.endswith('_after')
                            and re.fullmatch(r'(?:marker_amount|production_origin)[0-9]+',k[len(b):-len('_after')])):
            if b+field+'_before' in data:
                continue
            n=len(va)
            wanted=(va[:,None]*after[:4*n].reshape(n,4)[:,:3] if field.startswith('marker_amount')
                    else after[7*n:10*n].reshape(n,3))
            checks.equal(f'{key}/{b}new_{field}',data[b+field+'_after'],wanted)


def audit_windows(cfg,data,checks,key):
    for wi,time_value in enumerate(np.asarray(data['readout_times'])):
        w=f'w{wi}_';phase=int(data[w+'phase_index']);p=f'phase{phase}_'
        V=np.asarray(data[p+'capacities']);n=len(V)
        times=np.asarray(data[p+'times']);z=np.asarray(data[p+'state'])
        lo=np.flatnonzero(times==time_value-10.);hi=np.flatnonzero(times==time_value)
        checks.equal(f'{key}/{w}window_support',(len(lo),len(hi)),(1,1))
        if len(lo)!=1 or len(hi)!=1:
            continue
        GN=((z[hi[0],5*n:7*n]-z[lo[0],5*n:7*n])/10.).reshape(n,2)
        checks.bound(f'{key}/{w}GN_integral',float(np.max(np.abs(GN-data[w+'GN']))),cfg['limits']['window_reconstruction'])
        checks.equal(f'{key}/{w}GNRE',data[w+'GNRE'],z[hi[0],:4*n].reshape(n,4))
        checks.equal(f'{key}/{w}physical_F',data[w+'F'],z[hi[0],4*n:5*n])
        checks.equal(f'{key}/{w}state',data[w+'state'],z[hi[0]])


def audit_file(cfg,path,key,checks):
    with np.load(path,allow_pickle=False) as handle:
        data={k:handle[k] for k in handle.files}
    context=str(np.asarray(data['context']))
    phases=sorted(int(m.group(1)) for k in data if (m:=re.fullmatch(r'phase([0-9]+)_times',k)))
    for phase in phases:
        audit_phase(cfg,data,f'phase{phase}_',context,checks,key)
        p=f'phase{phase}_';V=np.asarray(data[p+'capacities']);n=len(V)
        alpha=np.asarray(data[p+'alpha']);beta=np.asarray(data[p+'beta'])
        checks.equal(f'{key}/{p}alpha',alpha,np.ones(n))
        if str(np.asarray(data['receptor']))=='donor':
            dp='d_'+p
            audit_phase(cfg,data,dp,context,checks,key)
            nd=len(data[dp+'capacities']);indices=np.asarray(data[p+'replay_index'])
            D=np.asarray(data[dp+'state'])
            expected_signal=alpha*D[:,4*nd:5*nd][:,indices]+beta
            checks.bound(f'{key}/{p}oneway_signal',float(np.max(np.abs(expected_signal-data[p+'signal']))),cfg['limits']['independent_rhs'])
            checks.equal(f'{key}/{p}donor_signal',data[dp+'signal'],D[:,4*nd:5*nd])
            checks.equal(f'{key}/{p}donor_times',data[dp+'times'],data[p+'times'])
            if phase:
                checks.equal(f'{key}/{dp}continuity',D[0],data[f'd_phase{phase-1}_state'][-1])
        else:
            expected_signal=alpha*np.asarray(data[p+'natural_signal'])+beta
            checks.bound(f'{key}/{p}native_signal',float(np.max(np.abs(expected_signal-data[p+'signal']))),cfg['limits']['independent_rhs'])
        if bool(data[p+'jacobian_probe_present']):
            probe_jacobian(cfg,data,p,context,checks,key)
    audit_boundaries(cfg,data,checks,key)
    audit_windows(cfg,data,checks,key)
    return data


def probe_jacobian(cfg,data,p,context,checks,key):
    V=np.asarray(data[p+'capacities']);n=len(V);z=np.asarray(data[p+'initial'])
    J=np.asarray(data[p+'physical_jacobian']);_,scale=physical_scales(cfg,n)
    alpha=np.asarray(data[p+'alpha']);beta=np.asarray(data[p+'beta'])
    signal=np.asarray(data[p+'signal'])[0]
    donor=str(np.asarray(data['receptor']))=='donor'
    checks.equal(f'{key}/{p}jac_shape',J.shape,(5*n,5*n))
    if donor:
        checks.bound(f'{key}/{p}recipient_F_reception_block',float(np.max(np.abs(J[:4*n,4*n:5*n]))),0)
    for index in range(3):
        vector=scale*np.sin(np.arange(5*n)*.43+.71*index)
        h=2e-6
        plus=z.copy();minus=z.copy();plus[:5*n]+=h*vector;minus[:5*n]-=h*vector
        sp=signal if donor else alpha*plus[4*n:5*n]+beta
        sm=signal if donor else alpha*minus[4*n:5*n]+beta
        finite=(independent_rhs(cfg,plus,V,context,sp)[:5*n]-independent_rhs(cfg,minus,V,context,sm)[:5*n])/(2*h)
        error=np.max(np.abs(finite-J@vector)/scale)
        checks.bound(f'{key}/{p}jac_direction{index}',error,cfg['limits']['independent_jacobian'])


def _endpoint(data,time_value):
    candidates=[]
    for key in data:
        match=re.fullmatch(r'phase([0-9]+)_internal_times',key)
        if match:
            p=f'phase{match.group(1)}_';times=np.asarray(data[key])
            if times[0]==time_value:candidates.append((int(match.group(1)),p,0))
            if times[-1]==time_value:candidates.append((int(match.group(1)),p,-1))
    if not candidates:raise ValueError('Source is not an exact accepted endpoint')
    _,p,index=max(candidates,key=lambda v:v[0])
    return p,np.asarray(data[p+'internal_state'])[index]


def compare_solver_paths(cfg,first,second,checks,key):
    phases=sorted(int(m.group(1)) for k in first if (m:=re.fullmatch(r'phase([0-9]+)_times',k)))
    for phase in phases:
        p=f'phase{phase}_';n=len(first[p+'capacities']);_,scale=physical_scales(cfg,n)
        checks.equal(f'{key}/{p}solver_times',first[p+'times'],second[p+'times'])
        difference=(first[p+'state'][:,:5*n]-second[p+'state'][:,:5*n])/scale
        checks.bound(f'{key}/{p}solver_path',float(np.max(np.abs(difference))),cfg['limits']['solver_path'])
        if 'd_'+p+'state' in first:
            dp='d_'+p;nd=len(first[dp+'capacities']);_,ds=physical_scales(cfg,nd)
            error=(first[dp+'state'][:,:5*nd]-second[dp+'state'][:,:5*nd])/ds
            checks.bound(f'{key}/{dp}solver_path',float(np.max(np.abs(error))),cfg['limits']['solver_path'])
    B,_=physical_scales(cfg,1)
    for wi,_ in enumerate(first['readout_times']):
        error=(first[f'w{wi}_GN']-second[f'w{wi}_GN'])/B[:2]
        checks.bound(f'{key}/w{wi}_solver_window',float(np.max(np.abs(error))),cfg['limits']['solver_window'])


def audit(root,*,write=False,write_report=None,output=None):
    started=time.perf_counter();root=Path(root)
    cfg=json.loads((root/'registration.json').read_text())
    reported=json.loads((root/'result.json').read_text())
    index=json.loads((root/'case_index.json').read_text())
    checks=Checks();parent=Path(cfg['parent']['root'])
    if write_report is not None:write=bool(write_report)
    checks.equal('case_count',len(index),cfg['maximum_case_paths'])
    for panel in ('replay','inheritance','reverse'):
        checks.equal(f'{panel}/count',sum(row['panel']==panel for row in index),cfg[panel]['paths'])
    for filename,digest in cfg['parent']['hashes'].items():
        checks.equal('parent_pin/'+filename,sha256(parent/filename),digest)
    parent_index=json.loads((parent/'case_index.json').read_text())
    parent_lookup={(r['context'],r['source_clock'],r['pi'],r['cue'],r['solver']):r for r in parent_index if r['population']=='growing'}

    @lru_cache(maxsize=4)
    def source(context,clock,pi,origin,solver):
        row=parent_lookup[context,clock,pi,origin,solver]
        checks.equal('parent_case/'+row['file'],sha256(parent/row['file']),row['sha256'])
        with np.load(parent/row['file'],allow_pickle=False) as handle:
            return {k:handle[k] for k in handle.files}

    def load(row):
        with np.load(root/row['file'],allow_pickle=False) as handle:
            return {k:handle[k] for k in handle.files}

    task_lookup={_task_key(r):r for r in index}
    checks.equal('unique_tasks',len(task_lookup),len(index))
    expected=set()
    for context in cfg['contexts']:
        for clock in cfg['source_clocks']:
            for solver in cfg['solvers']:
                for pi in cfg['preparations']:
                    for receiver in cfg['replay']['receiver_states']:
                        for donor in cfg['replay']['donor_states']:
                            expected.add(('replay',context,clock,pi,solver,receiver,donor))
                    for cue in cfg['reverse']['cues']:
                        expected.add(('reverse',context,clock,pi,solver,cue))
                for pi in cfg['inheritance']['preparations']:
                    for origin in cfg['inheritance']['origins']:
                        for arm in cfg['inheritance']['arms']:
                            expected.add(('inheritance',context,clock,pi,solver,origin,arm))
    checks.equal('exact_task_coverage',set(task_lookup),expected)
    receiver_segments=0
    for number,row in enumerate(index):
        name=row.get('key',str(number));path=root/row['file']
        checks.equal(name+'/file_hash',sha256(path),row['sha256'])
        data=audit_file(cfg,path,name,checks)
        phases=sum(re.fullmatch(r'phase[0-9]+_times',k) is not None for k in data)
        checks.equal(name+'/phase_count',phases,len(cfg[row['panel']]['segments'])-1)
        receiver_segments+=phases
        context,clock,pi,solver=(row[k] for k in ('context','source_clock','pi','solver'))
        origin=(row['receiver_origin'] if row['panel']=='replay' else row['origin'] if row['panel']=='inheritance' else 'sham')
        original=source(context,clock,pi,origin,solver)
        start=cfg[row['panel']]['start'];prefix,expected=_endpoint(original,start)
        checks.equal(name+'/checkpoint_accepted',data['checkpoint_state'],expected)
        checks.equal(name+'/checkpoint_second_copy',data['checkpoint_accepted_state'],expected)
        checks.equal(name+'/source_clock',float(data['checkpoint_time']),start)
        for field in ('capacities','ancestor','path','parent_index','generation','GNR_origin','F_origin','noise_amount','projection_amount','challenge_parent_index'):
            checks.equal(name+'/checkpoint_'+field,data['checkpoint_'+field],original[prefix+field])
        if row['panel']=='replay' or (row['panel']=='inheritance' and row['arm']=='replayed_birth'):
            donor_origin=row['donor_origin'] if row['panel']=='replay' else row['origin']
            donor=source(context,clock,pi,donor_origin,solver)
            dp,donor_expected=_endpoint(donor,start)
            checks.equal(name+'/donor_accepted',data['d_checkpoint_state'],donor_expected)
            for field in ('capacities','ancestor','path','generation','GNR_origin','F_origin','noise_amount','projection_amount'):
                checks.equal(name+'/donor_'+field,data['d_checkpoint_'+field],donor[dp+field])
        if row['panel']=='replay' and row['receiver_origin']==row['donor_origin']:
            p='phase0_';n=len(data[p+'capacities']);_,scale=physical_scales(cfg,n)
            checks.bound(name+'/self_replay_receiver_donor',float(np.max(np.abs(data[p+'state'][:,:5*n]-data['d_'+p+'state'][:,:5*n])/scale)),cfg['limits']['solver_path'])
            parent_times=original['phase2_times'];new_times=data[p+'times']
            checks.equal(name+'/self_replay_old_times',new_times,parent_times)
            error=(data[p+'state'][:,:5*n]-original['phase2_state'][:,:5*n])/scale
            checks.bound(name+'/self_replay_old_source',float(np.max(np.abs(error))),cfg['limits']['solver_path'])
        if row['panel']=='reverse':
            # Prefix-only target selection is evaluated at both inherited
            # clocks, independently of the current target or later outcome.
            common=None
            for inherited_clock in cfg['source_clocks']:
                prior=source(context,inherited_clock,pi,'sham',solver)
                eligible=(_codes(cfg,prior['checkpoint_GN90'])==0)&(_codes(cfg,prior['checkpoint_GN100'])==0)
                common=eligible if common is None else common&eligible
            ids=np.flatnonzero(common);target=int(ids[0]) if len(ids) else -1
            checks.equal(name+'/prefix_only_N_target',int(data['target_parent']),target)
            for phase in range(3):
                p=f'phase{phase}_';parent_ids=np.asarray(data[p+'challenge_parent_index'])
                mask=(parent_ids==target) if target>=0 else np.zeros(len(parent_ids),bool)
                checks.equal(name+'/'+p+'target',data[p+'target'],mask)
                beta=np.zeros(len(mask))
                if row['cue']=='pulse' and phase<2:beta[mask]=cfg['reverse']['cue_offset']
                checks.equal(name+'/'+p+'declared_offset',data[p+'beta'],beta)
        else:
            for phase in range(1 if row['panel']=='replay' else 2):
                checks.equal(name+f'/phase{phase}_no_offset',data[f'phase{phase}_beta'],np.zeros(len(data[f'phase{phase}_capacities'])))
        if solver=='BDF':
            partner=task_lookup[_task_key(row)[:4]+('Radau',)+_task_key(row)[5:]]
            compare_solver_paths(cfg,data,load(partner),checks,name)
        if number%100==0:print(f'audited {number+1}/{len(index)} paths',flush=True)
    checks.equal('receiver_segment_count',receiver_segments,2496)
    reconstructed=reconstruct_report(cfg,index,load)
    compare_report(reported.get('reported',reported),reconstructed,checks)
    checks.equal('selected_outcome_disagreements',reconstructed['selected_outcome_disagreements'],[])
    checks.equal('producer_complete',reported.get('complete'),True)
    producer_checks=reported.get('numerical_checks',reported.get('checks',[]))
    checks.equal('producer_numerical_checks_pass',bool(producer_checks) and all(r['passed'] for r in producer_checks),True)
    checks.equal('producer_numerical_pass',reported.get('numerical_pass'),True)
    result=dict(version='identity-next-independent-audit-v1',passed=checks.passed,
                checks=checks.rows,check_count=len(checks.rows),failures=[r for r in checks.rows if not r['passed']],
                registration_sha256=sha256(root/'registration.json'),result_sha256=sha256(root/'result.json'),
                case_index_sha256=sha256(root/'case_index.json'),reported_reconstructed=reconstructed,
                seconds=time.perf_counter()-started,new_integrations=0,new_root_searches=0,
                scope='Independent saved-array/rate/event/readout reconstruction. Same chemical preparations; no empirical fate or signal-independent autonomy certificate.')
    if write:
        destination=Path(output) if output is not None else root/'independent_audit.json'
        destination.write_text(json.dumps(result,indent=2)+'\n')
    return result


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--root',required=True);parser.add_argument('--output')
    args=parser.parse_args();result=audit(args.root,write=True,output=args.output)
    print(json.dumps({key:result[key] for key in ('passed','check_count','seconds')}))
    if not result['passed']:
        print(json.dumps(result['failures'][:20],indent=2));raise SystemExit(1)


if __name__=='__main__':
    main()
