"""Independent saved-array reader for the progenitor assay; no producer imports."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import time

import numpy as np


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def bounds(p):
    return np.array([(p['vsg1']+p['vsg2'])/p['kdg'],(p['vsn1']+p['vsn2'])/p['kdn'],(p['vsfr1']+p['vsfr2'])/p['kdfr'],1.])


def terms(p,x,F):
    G,N,R,E=np.moveaxis(x,-1,0)
    H=lambda v,k,n:v**n/(k**n+v**n)
    pg=(p['vsg1']*H(E,p['Kag1'],p['r'])+p['vsg2']*H(G,p['Kag2'],p['s']))*(1-H(N,p['Kig'],p['q']))
    pn=(p['vsn1']*(1-H(E,p['Kin1'],p['u']))+p['vsn2']*H(N,p['Kan'],p['v']))*(1-H(G,p['Kin2'],p['w']))
    pr=p['vsfr2']*H(G,p['Kafr'],1)+p['vsfr1']*(1-H(N,p['Kifr'],1))
    de=p['va']*R*F/(F+p['Kd'])*(1-E)/(p['Ka']+1-E)-p['vin']*E/(p['Ki']+E)
    return [pg,pn,pr], [p['kdg']*G,p['kdn']*N,p['kdfr']*R],de


def band_codes(GN,B):
    g,n=np.moveaxis(GN/B[:2],-1,0)
    return np.where((n>=.8)&(g<=.1),0,np.where((g>=.8)&(n<=.1),1,np.where((g>=.25)&(n>=.25),2,3)))


def classification(cfg,data):
    codes=band_codes(data['window_GN'],bounds(cfg['parameters']))
    counts=np.stack([(codes==i).sum(-1) for i in range(4)],-1)
    opposing=(counts[...,0]>=2)&(counts[...,1]>=2)
    nearly=opposing&((counts[...,0]+counts[...,1])>=12)
    retained=opposing[:,1:].all(1)
    return codes,counts,opposing,nearly,retained


def contrast(v):
    mean=float(np.mean(v));se=float(np.std(v,ddof=1)/np.sqrt(v.size))
    return dict(mean=mean,standard_error=se,resolved=bool(abs(mean)>=.25 and abs(mean)>2*se))


def sampled_update(cfg,data):
    old,F=data['old_state'],data['old_ligand'];p,l=cfg['parameters'],cfg['ligand_parameters']
    prod,loss,de=terms(p,old,F)
    shape=(2,)+(1,)*6;dt=data['dt'].reshape(shape)
    inv=np.array([0. if w is None else 1/w for w in cfg['omega_levels']])[None,None,None,:,None,None,None]
    active=data['last_noise_on'][:,:,None,None,None,None,None]
    xi=data['last_xi'][:,:,None,None,None]
    new=np.empty_like(old)
    for j in range(3):
        new[...,j]=old[...,j]+dt*(prod[j]-loss[j])+np.sqrt(dt*(prod[j]+loss[j])*inv)*active*xi[...,j]
    new[...,3]=old[...,3]+dt*de
    raw=new.copy();new=np.maximum(new,0.);new[...,3]=np.minimum(new[...,3],1.)
    N=old[...,1]
    q=l['basal']+l['vsf']*N**l['z']/(l['Kaf']**l['z']+N**l['z'])
    dF=np.empty_like(F)
    dF[:,:,:,:,0]=q[:,:,:,:,0].mean(-1,keepdims=True)-l['kdf']*F[:,:,:,:,0]
    for ci,offsets in [(1,[1]),(2,[1,2,3])]:
        field=F[:,:,:,:,ci]
        flow=sum(np.roll(field,o,-1)+np.roll(field,-o,-1)-2*field for o in offsets)*cfg['edge_conductance']/len(offsets)
        dF[:,:,:,:,ci]=q[:,:,:,:,ci]-l['kdf']*field+flow
    return new,F+dt*dF,abs(new-raw)


def audit(path):
    started=time.perf_counter();path=Path(path)
    load=lambda name:json.loads((path/name).read_text())
    cfg,result=load('registration.json'),load('result.json')
    initial=dict(np.load(path/'initial.npz'));data=dict(np.load(path/'arrays.npz'));B=bounds(cfg['parameters']);lim=cfg['limits']
    checks=[];numeric=[]
    def check(name,value,limit=0.):checks.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(value<=limit)))
    def number(name,value,limit):numeric.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(value<=limit)))
    check('registration_hash',sha(path/'registration.json')!=result['protocol_sha256'])
    for name,expected in cfg['parent']['hashes'].items():check('parent/'+name,sha(Path(cfg['parent']['root'])/name)!=expected)
    for name,expected in result['artifact_hashes'].items():check('artifact/'+name,sha(path/name)!=expected)
    for name,expected in load('sources.json').items():check('snapshot/'+name,sha(path/'source'/name)!=expected)
    rng=np.random.Generator(np.random.PCG64(cfg['initial_seed']))
    z=rng.uniform(-1.,1.,(cfg['populations'],cfg['cells'],3));z-=z.mean(1,keepdims=True);z/=abs(z).max(1,keepdims=True)
    x0=np.array(cfg['initial_cell']);x=np.broadcast_to(x0,initial['x'].shape).copy()
    x[...,:3]+=np.array(cfg['initial_amplitudes'])[:,None,None,None]*np.minimum(x0[:3],B[:3]-x0[:3])*z[None]
    check('initial_exact',not np.array_equal(x,initial['x']))
    check('initial_rng',not np.array_equal(z,initial['directions']))
    check('initial_ligand',abs(initial['F']-cfg['initial_ligand']).max(),0.)
    check('population_ids',not np.array_equal(initial['ids'],np.arange(cfg['populations'])))
    number('finite_physical',not bool(data['all_physical'].all()),0)
    check('sampled_physical',not (np.isfinite(data['state']).all() and np.isfinite(data['ligand']).all() and
        (data['state']>=0).all() and (data['state'][...,3]<=1).all() and (data['ligand']>=0).all()))
    number('initial_mean',abs(initial['x'].mean(-2)-x0).max(),lim['initial_mean'])
    initial_codes=band_codes(initial['x'][...,:2],B)
    number('no_initial_opposing_band_cells',((initial_codes==0)|(initial_codes==1)).sum(),0)
    # Full Brownian stream is reproduced in bounded chunks, only retaining mark-end increments.
    for batch in cfg['batches']:
        rg=np.random.Generator(np.random.PCG64(batch['noise_seed']));cursor=0;ids=batch['ids'];P=len(ids)
        for ti,t in enumerate(cfg['readout_times']):
            k=round(t/cfg['fine_step'])
            if t<=cfg['noise_stop']:
                remaining=k-cursor;last=None
                while remaining:
                    amount=min(remaining,1024)
                    last=rg.standard_normal((amount,P,cfg['cells'],3));cursor+=amount;remaining-=amount
                # Mark-end chunks always have >=2 entries for the declared clocks.
                expected=np.stack([last[-1],(last[-2]+last[-1])/np.sqrt(2)])
            else:
                expected=np.zeros((2,P,cfg['cells'],3))
            actual=np.take(data['last_xi'][:,ti],ids,axis=1)
            check('Brownian/'+str((ids[0],t)),not np.array_equal(actual,expected))
    new,F,delta=sampled_update(cfg,data)
    indices=np.array([round(t/cfg['sample_interval'])-1 for t in cfg['readout_times']])
    check('sampled_state_update',abs(new-data['state'][:,indices]).max(),lim['independent_sample_update'])
    check('sampled_ligand_update',abs(F-data['ligand'][:,indices]).max(),lim['independent_sample_update'])
    check('noise_clock',not np.array_equal(data['last_noise_on'],np.broadcast_to(np.array(cfg['readout_times'])<=cfg['noise_stop'],data['last_noise_on'].shape)))
    for ti,k in enumerate(indices+1):
        window=round(cfg['readout_window']/cfg['sample_interval'])
        check('window/'+str(ti),abs(data['window_GN'][:,ti]-data['block_GN'][:,k-window:k].mean(1)).max(),lim['window_reconstruction'])
    initial_total=np.broadcast_to(initial['F'][:,None,None].sum(-1),data['production'].shape[2:])
    mass=data['ligand'].sum(-1)
    scale=np.maximum.reduce([np.broadcast_to(initial_total,mass.shape),abs(data['production']),abs(data['degradation'])])
    residual=abs(mass-initial_total-data['production']+data['degradation'])/scale
    check('sampled_budget',residual.max(),lim['relative_ligand_budget'])
    check('sampled_budget_below_recorded_max',max(0.,float(residual.max()-data['max_budget'].max())),1e-12)
    for key,limit in [('max_uniform',lim['uniform_drift']),('max_shared',lim['shared_spread']),('max_budget',lim['relative_ligand_budget']),('max_transport',lim['transport_sum'])]:number(key,data[key].max(),limit)
    check('sampled_uniform',abs((data['state'][:,:,0,0]-x0)/B).max(),lim['uniform_drift'])
    check('sampled_shared_spread',np.ptp(data['ligand'][:,:,:,:,0],axis=-1).max(),lim['shared_spread'])
    codes,counts,opposing,nearly,retained=classification(cfg,data)
    fractions=counts.mean(-2)/cfg['cells']
    number('timestep_band_fractions',abs(fractions[0]-fractions[1]).max(),lim['fine_coarse_band_fraction'])
    means=(data['window_GN']/B[:2]).mean((-3,-2))
    number('timestep_mean_GN',abs(means[0]-means[1]).max(),lim['fine_coarse_mean_GN'])
    expected_contrasts={};condition_errors=0
    lookup={(r['amplitude'],r['omega'],r['context']):r for r in result['rows']}
    for ai,alpha in enumerate(cfg['initial_amplitudes']):
        for li,omega in enumerate(cfg['omega_levels']):
            for ci,context in enumerate(cfg['contexts']):
                row=lookup[(alpha,omega,context)];resolutions=[]
                for ri in range(2):
                    saved=row['steps'][ri];k=int(retained[ri,ai,li,ci].sum());N=cfg['populations']
                    q=k/N;z95=1.959963984540054;den=1+z95*z95/N
                    center=(q+z95*z95/(2*N))/den;radius=z95*np.sqrt(q*(1-q)/N+z95*z95/(4*N*N))/den
                    prefix=str((ai,li,ci,ri))
                    check('retained_count/'+prefix,saved['retained_count']!=k)
                    check('retained_interval/'+prefix,abs(np.array(saved['retained_wilson95'])-[center-radius,center+radius]).max(),1e-12)
                    check('opposing/'+prefix,saved['opposing_counts']!=opposing[ri,:,ai,li,ci].sum(-1).tolist())
                    check('nearly/'+prefix,saved['nearly_resolved_counts']!=nearly[ri,:,ai,li,ci].sum(-1).tolist())
                    check('fractions/'+prefix,abs(np.array(saved['band_fractions'])-fractions[ri,:,ai,li,ci]).max(),1e-12)
                    transitions=np.zeros((cfg['populations'],4,4),int)
                    for pi in range(N):
                        for before,after in zip(codes[ri,1,ai,li,ci,pi],codes[ri,3,ai,li,ci,pi]):transitions[pi,before,after]+=1
                    check('cell_transitions/'+prefix,not np.array_equal(transitions,saved['transitions_100_to_200']))
                    gn_sd=(data['window_GN'][ri,:,ai,li,ci]/B[:2]).std(-2).mean(-2)
                    check('continuous_sd/'+prefix,abs(gn_sd-saved['mean_cell_GN_sd']).max(),1e-12)
                    resolutions.append(k>=6)
                    check('condition_decision/'+prefix,saved['resolved_condition']!=resolutions[-1])
                condition_errors+=resolutions[0]!=resolutions[1]
                name=f'a{ai}/noise{li}/{context}'
                expected_contrasts[name+'/initial_vs_homogeneous']=[contrast(retained[r,ai,li,ci].astype(float)-retained[r,0,li,ci]) for r in range(2)]
                expected_contrasts[name+'/noise_vs_off']=[contrast(retained[r,ai,li,ci].astype(float)-retained[r,ai,0,ci]) for r in range(2)]
                if ci:expected_contrasts[name+'/shared_minus_local']=[contrast(retained[r,ai,li,0].astype(float)-retained[r,ai,li,ci]) for r in range(2)]
    number('timestep_condition_decisions',condition_errors,0)
    contrast_errors=0
    check('contrast_keys',set(expected_contrasts)!=set(result['contrasts']))
    for key,values in expected_contrasts.items():
        contrast_errors+=values[0]['resolved']!=values[1]['resolved']
        for ri,v in enumerate(values):
            saved=result['contrasts'][key][ri]
            check('contrast/'+key+'/'+str(ri),max(abs(saved['mean']-v['mean']),abs(saved['standard_error']-v['standard_error']),float(saved['resolved']!=v['resolved'])),1e-12)
    number('timestep_contrast_decisions',contrast_errors,0)
    hits=data['hits']/data['steps'][:,None,None,None,None,None]/cfg['cells']
    corrections=data['correction']/cfg['cells']/cfg['duration']/B
    number('projection_hit_fraction',hits.max(),lim['projection_hit_fraction'])
    number('normalized_projection_rate',corrections.max(),lim['normalized_projection_rate'])
    check('sampled_correction_below_totals',max(0.,float((delta.sum((1,-2))-data['correction']).max())),1e-12)
    refs=sum([load(f'reference-{pi}.json') for pi in cfg['references']['population_ids']],[])
    reflookup={(r['population_id'],r['amplitude_index'],r['context_index'],r['method']):r for r in refs}
    expected={(pi,ai,ci,method) for pi in cfg['references']['population_ids'] for ai in range(3) for ci in range(3) for method in cfg['references']['methods']}
    check('reference_case_coverage',set(reflookup)!=expected or len(refs)!=len(expected))
    maxref=maxsolver=0.;n=cfg['cells'];scales=np.r_[np.tile(B,n),np.full(n,cfg['initial_ligand'])]
    for key,row in reflookup.items():
        pi,ai,ci,method=key
        number('reference_success/'+str(key),not row['success'],0)
        for ri in range(2):
            observed=np.concatenate([data['state'][ri,indices,ai,0,ci,pi].reshape(4,4*n),data['ligand'][ri,indices,ai,0,ci,pi]],axis=-1)
            maxref=max(maxref,float(abs((observed-row['state'])/scales).max()))
        other=reflookup[(pi,ai,ci,'Radau' if method=='BDF' else 'BDF')]
        maxsolver=max(maxsolver,float(abs((np.array(row['state'])-other['state'])/scales).max()))
    number('deterministic_reference',maxref,lim['reference_endpoint']);number('reference_solver_difference',maxsolver,lim['reference_solver_difference'])
    produced={c['name']:c for c in result['checks']}
    check('numeric_gate_names',set(produced)!=set(c['name'] for c in numeric))
    for c in numeric:
        other=produced[c['name']]
        check('numeric_gate/'+c['name'],max(abs(c['value']-other['value']),abs(c['limit']-other['limit']),float(c['passed']!=other['passed'])),1e-12)
    numeric_pass=all(c['passed'] for c in numeric)
    check('numeric_pass_flag',numeric_pass!=result['numerical_pass'])
    return dict(version='progenitor-formation-independent-audit-v1',passed=all(c['passed'] for c in checks),
        numerical_pass=numeric_pass,qualified=numeric_pass and all(c['passed'] for c in checks),checks=checks,numerical_checks=numeric,
        result_sha256=sha(path/'result.json'),elapsed_seconds=time.perf_counter()-started,
        limitations='All-step diagnostic maxima and projection totals are producer records, tested in manufactured cases; saved updates/windows/budgets/classifications are reconstructed independently.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root');args=parser.parse_args()
    result=audit(args.root);(Path(args.root)/'independent_audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(passed=result['passed'],numerical_pass=result['numerical_pass'],qualified=result['qualified'],checks=len(result['checks']),failed=[c for c in result['checks'] if not c['passed']])))
    raise SystemExit(0 if result['passed'] else 1)
