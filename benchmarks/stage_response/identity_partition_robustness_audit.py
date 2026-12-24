"""Independent saved-array reader for the one biased amount-partition study.

The already qualified independent native-rate/window reader supplies physical
equations. This file reconstructs the new event, exact inherited bookkeeping,
invariant envelope and every grouped claim without importing its producer.
"""
from __future__ import annotations
import argparse
from collections import defaultdict
import json
from pathlib import Path
import re
import time
import numpy as np
from benchmarks.stage_response import identity_next_audit as native


def event_map(state, capacities, arm):
    z=np.asarray(state);V=np.asarray(capacities);n=len(V)
    if arm=='native_no_birth':return z.copy(),V.copy(),np.ones((1,3))
    f=np.array([.45,.55]);left=np.array([.45,.45,.45]) if arm=='copy_birth' else np.array([.35,.55,.45])
    if arm not in ('copy_birth','biased_birth'):raise ValueError('Unknown event arm')
    gene=np.stack([left,1-left]);W=np.repeat(V,2)*np.tile(f,n)
    result=np.empty(32*n);x=z[:4*n].reshape(n,4)
    children=np.repeat(x,2,axis=0)
    amounts=(V[:,None,None]*x[:,None,:3]*gene[None,:,:]).reshape(2*n,3)
    children[:,:3]=amounts/W[:,None]
    result[:8*n]=children.ravel()
    for start,width in ((4,1),(5,2)):
        result[2*start*n:2*(start+width)*n]=np.repeat(z[start*n:(start+width)*n].reshape(n,width),2,axis=0).ravel()
    for start in (7,10):
        result[2*start*n:2*(start+3)*n]=(z[start*n:(start+3)*n].reshape(n,1,3)*gene[None,:,:]).reshape(-1)
    for start in (13,14,15):
        result[2*start*n:2*(start+1)*n]=(z[start*n:(start+1)*n,None]*f).ravel()
    return result,W,gene


def envelope(cfg,z,V):
    n=len(V);B,_=native.physical_scales(cfg,1)
    x=np.asarray(z)[:4*n].reshape(n,4)
    upper=np.maximum(x,B);upper[:,3]=1.
    p=cfg['ligand_parameters'];u=upper[:,1]
    source=p['basal']+p['vsf']*u**p['z']/(p['Kaf']**p['z']+u**p['z'])
    F=max(float(np.max(z[4*n:5*n])),float(np.max(source/p['kdf'])))
    return np.r_[upper.ravel(),np.full(n,F)]


def audit_event(cfg,data,row,checks):
    arm=row['arm'];key=row['key'];lim=cfg['limits']['event_conservation']
    for phase in (0,1):
        b=f'boundary{phase}_';p=f'phase{phase}_'
        before=data[b+'state_before'];after=data[b+'state_after'];V=data[b+'capacities_before']
        use=arm if phase else 'native_no_birth'
        expected,W,gene=event_map(before,V,use)
        checks.bound(key+'/'+b+'independent_map',float(np.max(np.abs(after-expected))),lim)
        checks.equal(key+'/'+b+'capacity_map',data[b+'capacities_after'],W)
        checks.equal(key+'/'+b+'phase_start',data[p+'state'][0],after)
        if phase:checks.equal(key+'/'+b+'previous_endpoint',before,data['phase0_state'][-1])
        born=phase and arm!='native_no_birth';n=len(V)
        if phase:checks.equal(key+'/'+b+'gene_fractions',data[b+'gene_amount_fractions'],gene)
        for name in ('ancestor','path','parent_index','generation','challenge_parent_index','replay_index',
                     'GNR_origin','F_origin','noise_amount','projection_amount'):
            if b+name+'_before' not in data:continue
            old=data[b+name+'_before'];wanted=old
            if born:
                if name=='path':wanted=np.asarray([str(v)+str(i) for v in old for i in (0,1)])
                elif name=='parent_index':wanted=np.repeat(np.arange(n),2)
                elif name=='generation':wanted=np.repeat(old,2)+1
                else:wanted=np.repeat(old,2,axis=0)
                if name in ('GNR_origin','noise_amount','projection_amount'):wanted=wanted*np.tile(gene,(n,1))
                if name=='F_origin':wanted=wanted*np.tile([.45,.55],n)
            checks.equal(key+'/'+b+name,data[b+name+'_after'],wanted)
        for name in [k[len(b):-len('_after')] for k in data if k.startswith(b) and k.endswith('_after')
                     and re.fullmatch(r'(marker_amount|production_origin)[0-9]+',k[len(b):-len('_after')])]:
            if b+name+'_before' in data:
                old=data[b+name+'_before']
                wanted=old if not born else np.repeat(old,2,axis=0)*np.tile(gene,(n,1))
            else:
                m=len(W)
                wanted=W[:,None]*after[:4*m].reshape(m,4)[:,:3] if name.startswith('marker') else after[7*m:10*m].reshape(m,3)
            checks.equal(key+'/'+b+name,data[b+name+'_after'],wanted)


def strict_budgets(cfg,data,p,checks,key):
    V=data[p+'capacities'];n=len(V);upper=envelope(cfg,data[p+'initial'],V)
    checks.bound(key+'/'+p+'derived_envelope',float(np.max(abs(data[p+'physical_upper']-upper))),cfg['limits']['independent_rhs'])
    for which in ('state','internal_state'):
        z=data[p+which];x=z[:,:4*n].reshape(-1,n,4)
        checks.bound(key+'/'+p+which+'/envelope',max(0.,float(np.max(z[:,:5*n]-upper))),cfg['limits']['physical_box'])
        P=z[:,7*n:10*n].reshape(-1,n,3);D=z[:,10*n:13*n].reshape(-1,n,3)
        origin=data[p+'GNR_origin'];noise=data[p+'noise_amount'];projection=data[p+'projection_amount']
        residual=V[:,None]*x[:,:,:3]-origin-P+D-noise-projection
        den=np.maximum.reduce([np.broadcast_to(np.abs(origin),P.shape),np.abs(P),np.abs(D),np.full_like(P,1e-300)])
        checks.bound(key+'/'+p+which+'/exact_gene_budget',float(np.max(abs(residual)/den)),cfg['limits']['relative_gene_budget'])
        FP=z[:,13*n:14*n];FD=z[:,14*n:15*n];T=z[:,15*n:16*n];FO=data[p+'F_origin']
        res=V*z[:,4*n:5*n]-FO-FP+FD-T
        den=np.maximum.reduce([np.broadcast_to(abs(FO),FP.shape),abs(FP),abs(FD),np.full_like(FP,1e-300)])
        checks.bound(key+'/'+p+which+'/exact_ligand_budget',float(np.max(abs(res)/den)),cfg['limits']['relative_ligand_budget'])
        checks.bound(key+'/'+p+which+'/transport_sum',float(np.max(abs(T.sum(1)))),cfg['limits']['transport_sum'])


def metadata_links(data,checks,key):
    """Measurement stocks must be the mapped inherited metadata, not free inputs."""
    fixed={'capacities','ancestor','path','parent_index','generation','challenge_parent_index',
           'replay_index','GNR_origin','F_origin','noise_amount','projection_amount'}
    def is_meta(name):return name in fixed or re.fullmatch(r'(marker_amount|production_origin)[0-9]+',name) is not None
    for phase in (0,1):
        b=f'boundary{phase}_';p=f'phase{phase}_'
        for name in [k[len(b):-len('_after')] for k in data if k.startswith(b) and k.endswith('_after')]:
            if is_meta(name):
                checks.equal(key+'/'+p+name+'/present',p+name in data,True)
                if p+name in data:checks.equal(key+'/'+p+name+'/boundary_link',data[p+name],data[b+name+'_after'])
    for wi in range(3):
        w=f'w{wi}_';p=f"phase{int(data[w+'phase_index'])}_"
        for name in [k[len(p):] for k in data if k.startswith(p) and is_meta(k[len(p):])]:
            checks.equal(key+'/'+w+name+'/present',w+name in data,True)
            if w+name in data:checks.equal(key+'/'+w+name+'/phase_link',data[w+name],data[p+name])


def reconstruct(cfg,index,loader):
    fields=('context','source_clock','pi','origin','arm','solver')
    lookup={tuple(row[k] for k in fields):row for row in index}
    rows=[];groups=defaultdict(list);paired=defaultdict(list)
    for task in index:
        key=tuple(task[k] for k in fields[:4])+('native_no_birth',task['solver'])
        row=native.reconstruct_inheritance(cfg,task,loader(task),loader(lookup[key]))
        row.update(strict_band_retention=row['late']['strict'],regenerated_retention=row['late']['retained_regenerated'])
        rows.append(row)
        groups[tuple(row[k] for k in ('context','source_clock','origin','arm','solver'))].append(row)
        paired[tuple(row[k] for k in ('context','pi','origin','arm'))].append(row)
    outcomes=('prebirth_established','strict_band_retention','regenerated_retention','established_inheritance','no_birth_profile_fidelity')
    grouped=[]
    for key,values in sorted(groups.items()):
        row=dict(zip(('context','source_clock','origin','arm','solver'),key),preparations=len(values))
        for name in outcomes:
            ids=[r['pi'] for r in values if r[name]]
            row[name+'_count']=len(ids);row[name+'_ids']=ids
        grouped.append(row)
    disagreements=[]
    for key,values in paired.items():
        mismatch=[f for f in outcomes if len({str(v[f]) for v in values})!=1]
        if len(values)!=4 or mismatch:disagreements.append(dict(key=list(key),alternatives=len(values),fields=mismatch))
    return dict(rows=rows,grouped=grouped,selected_outcome_disagreements=disagreements)


def audit(root,write=False):
    root=Path(root);started=time.perf_counter();cfg=json.loads((root/'registration.json').read_text())
    result=json.loads((root/'result.json').read_text());index=json.loads((root/'case_index.json').read_text());checks=native.Checks()
    def load(row):
        with np.load(root/row['file'],allow_pickle=False) as z:return {k:z[k] for k in z.files}
    keys=('context','source_clock','pi','origin','arm','solver');lookup={tuple(r[k] for k in keys):r for r in index}
    expected={(c,h,i,o,a,s) for c in cfg['contexts'] for h in cfg['source_clocks'] for i in cfg['preparations'] for o in cfg['origins'] for a in cfg['arms'] for s in cfg['solvers']}
    checks.equal('coverage',set(lookup),expected);checks.equal('path_count',len(index),288)
    checks.equal('producer_complete',result['complete'],True);checks.equal('producer_numeric_pass',result['numerical_pass'],True)
    checks.equal('producer_checks',all(v['passed'] for v in result['checks']),True)
    parent=Path(cfg['parent']['root'])
    for name,pin in cfg['parent']['hashes'].items():checks.equal('parent/'+name,native.sha256(parent/name),pin)
    for number,row in enumerate(index):
        key=row['key'];checks.equal(key+'/hash',native.sha256(root/row['file']),row['sha256']);data=load(row)
        checks.equal(key+'/receipt',json.loads((root/'case_receipts'/f'{key}.json').read_text()),row)
        checks.equal(key+'/source_hash',native.sha256(parent/row['source_file']),row['source_sha256'])
        with np.load(parent/row['source_file'],allow_pickle=False) as z:
            for name in z.files:
                if name.startswith('checkpoint_'):checks.equal(key+'/exact_'+name,data[name],z[name])
        checks.equal(key+'/accepted_start',data['phase0_internal_state'][0],data['checkpoint_accepted_state'])
        for phase in (0,1):
            p=f'phase{phase}_';native.audit_phase(cfg,data,p,row['context'],checks,key);strict_budgets(cfg,data,p,checks,key)
            n=len(data[p+'capacities']);checks.equal(key+'/'+p+'alpha',data[p+'alpha'],np.ones(n));checks.equal(key+'/'+p+'beta',data[p+'beta'],np.zeros(n))
            checks.equal(key+'/'+p+'native_reception',data[p+'signal'],data[p+'natural_signal'])
        audit_event(cfg,data,row,checks);metadata_links(data,checks,key);native.audit_windows(cfg,data,checks,key)
        if row['solver']=='BDF':
            other=lookup[tuple(row[k] for k in keys[:-1])+('Radau',)]
            native.compare_solver_paths(cfg,data,load(other),checks,key)
        if number%50==0:print(f'audited {number+1}/288 partition paths',flush=True)
    report=reconstruct(cfg,index,load);native.compare_report(result,report,checks)
    checks.equal('selected_decisions',report['selected_outcome_disagreements'],[])
    # Falsify an actual count in memory only; the original output stays untouched.
    from copy import deepcopy
    altered=deepcopy(result);field='regenerated_retention_count';v=altered['grouped'][0][field]
    altered['grouped'][0][field]=v-1 if v else 1;tamper=native.Checks();native.compare_report(altered,report,tamper)
    failures=[v for v in tamper.rows if not v['passed']]
    exact=len(failures)==1 and failures[0]['name']=='reported/grouped/0/'+field
    checks.equal('false_count_rejected_at_exact_field',exact,True)
    out=dict(version='identity-partition-robustness-independent-v1',passed=checks.passed,check_count=len(checks.rows),checks=checks.rows,
        failures=[v for v in checks.rows if not v['passed']],reported_reconstructed=report,
        registration_sha256=native.sha256(root/'registration.json'),result_sha256=native.sha256(root/'result.json'),
        case_index_sha256=native.sha256(root/'case_index.json'),false_count_rejected_at_exact_field=exact,
        new_integrations=0,new_root_searches=0,seconds=time.perf_counter()-started)
    if write:(root/'independent_audit.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    return out


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--root',required=True);args=parser.parse_args()
    result=audit(args.root,write=True);print(json.dumps({k:result[k] for k in ('passed','check_count','seconds')}))
    if not result['passed']:print(json.dumps(result['failures'][:20],indent=2));raise SystemExit(1)
