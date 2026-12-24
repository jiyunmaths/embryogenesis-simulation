"""Independent saved-array nearness, exposure and mass audit; no assay imports."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def hermite(cfg,d,t):
    """Independent explicit basis, instead of the producer's SciPy spline."""
    times=d['times'];c=d['capacities'];n=len(c);y=d['state'];F=y[:,4*n:5*n]/c
    N=y[:,np.arange(n)*4+1];p=cfg['ligand_parameters'];g=d['conductances']
    K=np.diag(g.sum(1))-g;prod=c*(p['basal']+p['vsf']*N**p['z']/(p['Kaf']**p['z']+N**p['z']))
    slopes=(prod-p['kdf']*y[:,4*n:5*n]-F@K.T)/c
    t=np.atleast_1d(t);assert t.min()>=times[0] and t.max()<=times[-1]
    i=np.clip(np.searchsorted(times,t,side='right')-1,0,len(times)-2);h=times[i+1]-times[i];s=(t-times[i])/h
    return ((2*s**3-3*s**2+1)[:,None]*F[i]+(s**3-2*s**2+s)[:,None]*h[:,None]*slopes[i]
           +(-2*s**3+3*s**2)[:,None]*F[i+1]+(s**3-s**2)[:,None]*h[:,None]*slopes[i+1])


def audit(root):
    root=Path(root);reg=json.loads((root/'registration.json').read_text());cfg=reg['protocol']
    r=json.loads((root/'result.json').read_text());n=cfg['cells'];p=cfg['parameters'];lp=cfg['ligand_parameters'];limits=cfg['limits']
    checks=[];reconstructed={}
    def check(name,ok):checks.append(dict(name=name,passed=bool(ok)))
    def gate(name,value,limit):
        reconstructed[name]=float(value);check(name,np.isfinite(value) and value<=limit)
    def load(folder,key):
        with np.load(Path(folder)/'cases'/f'{key}.npz',allow_pickle=False) as d:return {k:d[k] for k in d.files}
    def fields(y,c):
        y=np.atleast_2d(y)
        return np.concatenate([y[:,:4*n].reshape(len(y),n,4),(y[:,4*n:5*n]/c)[...,None]],axis=2)
    Gmax=(p['vsg1']+p['vsg2'])/p['kdg'];Nmax=(p['vsn1']+p['vsn2'])/p['kdn'];Rmax=(p['vsfr1']+p['vsfr2'])/p['kdfr']
    B=np.array([Gmax,Nmax,Rmax,1.]);source_max=(lp['basal']+lp['vsf']*Nmax**lp['z']/(lp['Kaf']**lp['z']+Nmax**lp['z']))/lp['kdf']
    for i,(path,pin) in enumerate(reg['sources_sha256'].items()):
        check('live-source:'+path,sha(path)==pin);check('archived-source:'+path,sha(root/'source'/f'{i:02d}-{Path(path).name}')==pin)
    for path,pin in {**cfg['parent_receipts'],**cfg['source_files']}.items():check('parent:'+path,sha(path)==pin)
    receipt=json.loads((root/'completion.json').read_text())
    for name in ('result','registration'):check(name+'-receipt',sha(root/(name+'.json'))==receipt[name+'_sha256'])
    tasks=reg['tasks'];records={t['key']:t for t in r['cases']};cache={t['key']:load(root,t['key']) for t in tasks}
    check('bounded-task-set',len(tasks)==32 and set(records)==set(cache))
    check('exact-file-set',{d.stem for d in (root/'cases').glob('*.npz')}==set(cache))
    outcomes={(o['arm'],o['sign'],o['variant']):o for o in r['outcomes']};classified=[]
    for t in tasks:
        key=t['key'];d=cache[key];y=d['state'];source=load(cfg['parent_root'],t['parent']);s=source['state'][-1];c=source['capacities']
        ids=(np.array(cfg['targets_plus'])+(cfg['minus_rotation'] if t['sign']=='minus' else 0))%n
        origin=np.arange(n);expected=s.copy()
        if t['arm'].startswith('crossed'):origin[ids]=origin[ids[::-1]].copy()
        expected[:4*n]=s[:4*n].reshape(n,4)[origin].ravel()
        structure=dict(capacities=c,conductances=source['conductances'],targets=ids,origin=origin,
                       site_family=source['family'],family=source['family'][origin])
        Fmax=max(source_max,float(np.max(s[4*n:5*n]/c)));bounds=np.r_[np.tile(B,n),c*Fmax];size=len(bounds)
        f=fields(y,c);native=cache[t['native']];ref=native['state'][:,:4*n].reshape(-1,n,4);x=y[:,:4*n].reshape(-1,n,4)
        check(key+':hash',sha(root/'cases'/f'{key}.npz')==records[key]['sha256'])
        check(key+':metadata',all(records[key].get(k)==v for k,v in t.items()))
        check(key+':finite',all(np.isfinite(a).all() for a in d.values()))
        check(key+':observations',np.array_equal(d['times'],np.arange(190.,280.125,.25)))
        check(key+':internal-order',np.all(np.diff(d['internal_times'])>0))
        check(key+':max-step',np.max(np.diff(d['internal_times']))<=.25+1e-12)
        gate(key+':initial',float(not all(np.array_equal(expected,a) for a in [d['initial'],y[0],d['internal_state'][0]])),0.)
        gate(key+':structure',float(not all(np.array_equal(v,d[k]) for k,v in structure.items())),0.)
        gate(key+':source',float(not np.array_equal(d['source_initial'],s)),0.)
        gate(key+':interval',max(abs(d['internal_times'][0]-190.),abs(d['internal_times'][-1]-280.)),0.)
        gate(key+':unchanged-ligand-budgets',np.max(abs(y[0,4*n:]-s[4*n:])),0.)
        gate(key+':activity-total',np.max(abs(np.sum(x[0]*c[:,None],0)-np.sum(s[:4*n].reshape(n,4)*c[:,None],0))),limits['partition'])
        for label,z in [('internal',d['internal_state']),('sampled',y)]:
            gate(key+':box-'+label,max(0.,float(np.max(-z[:,:size]/bounds)),float(np.max(z[:,:size]/bounds-1))),limits['physical_box'])
            Q=z[:,4*n:5*n].sum(1);P,D=z[:,-2],z[:,-1];amount0=cfg['parent_families']*cfg['initial_ligand_concentration']
            gate(key+':budget-'+label,np.max(abs(Q-amount0-P+D)/np.maximum.reduce([np.full(len(z),amount0),abs(P),abs(D)])),limits['budget'])
        S=f[...,4].copy()
        if t['arm']=='crossed_replay':S[:,ids]=hermite(cfg,native,d['times'])[:,ids]
        gate(key+':perceived-input',np.max(abs(S-d['perceived_signal']))/Fmax,limits['source_replay'])
        if t['variant']!=cfg['primary_variant']:
            other=cache[f"{t['arm']}-{t['sign']}-{cfg['primary_variant']}"]['state'][:,:size]
            gate(key+':path',np.max(abs(y[:,:size]-other)/bounds),limits['normalized_path'])
            mask=(y[:,:size]>limits['log_floor']*bounds)&(other>limits['log_floor']*bounds)
            gate(key+':positive-log',np.max(abs(np.log(y[:,:size][mask])-np.log(other[mask])),initial=0.),limits['positive_log_path'])
        if t['arm']=='native':
            F=fields(d['internal_state'],c)[...,4]
            gate(key+':reference-interpolation',np.max(abs(hermite(cfg,d,d['internal_times'])-F))/Fmax,limits['reference_interpolation'])
        if t['arm']=='sham':
            gate(key+':sham-exact',float(not all(np.array_equal(d[k],native[k]) for k in ['times','state','internal_times','internal_state','perceived_signal'])),0.)
        if t['sign']=='plus':
            other=cache[f"{t['arm']}-minus-{t['variant']}"]
            gate(key+':rotation',np.max(abs(np.roll(f,cfg['minus_rotation'],axis=1)-fields(other['state'],other['capacities']))/np.r_[B,Fmax]),limits['rotation'])
        if not t['arm'].startswith('crossed'):continue
        actual=outcomes[(t['arm'],t['sign'],t['variant'])];late=d['times']>=260.
        for site in ids:
            k=int(origin[site]);D=np.sqrt(np.mean(((x[:,site]-ref[:,k])/B)**2,axis=1));R=np.sqrt(np.mean(((x[:,site]-ref[:,site])/B)**2,axis=1));margin=R-D
            classification='donor_nearer' if np.all(margin[late]>.01) else 'recipient_nearer' if np.all(margin[late]<-.01) else 'mixed_or_unresolved'
            F0=native['state'][0,4*n:5*n]/c;G,N,R0,E=ref[0,k]
            erk=lambda F:p['va']*R0*F/(p['Kd']+F)*(1-E)/(p['Ka']+1-E)-p['vin']*E/(p['Ki']+E)
            delta=float(erk(F0[site])-erk(F0[k]));neighbors=np.flatnonzero(d['conductances'][site]>0);neighbor=x[0,neighbors].mean(0)
            DN=np.sqrt(np.mean(((neighbor-ref[0,k])/B)**2));RN=np.sqrt(np.mean(((neighbor-ref[0,site])/B)**2))
            separation=np.sqrt(np.mean(((ref[:,site]-ref[:,k])/B)**2,axis=1))
            gate(key+f':reference-separation-{site}',max(0.,limits['reference_separation']-separation.min()),0.)
            gate(key+f':opposite-neighborhood-{site}',max(0.,limits['opposite_neighborhood']-(DN-RN)),0.)
            expected=dict(site=int(site),origin=k,origin_family=int(structure['family'][site]),classification=classification,
                final_donor_distance=D[-1],final_recipient_distance=R[-1],final_margin=margin[-1],
                late_minimum_margin=margin[late].min(),late_maximum_margin=margin[late].max(),
                late_maximum_donor_distance=D[late].max(),late_maximum_recipient_distance=R[late].max(),
                initial_signal_shift_relative_to_donor=d['perceived_signal'][0,site]-F0[k],initial_direct_ERK_rate_shift=delta,
                initial_signal_reinforces_donor_G_direction=bool(delta*(ref[0,k,0]-ref[0,site,0])>0),
                initial_neighbor_margin=DN-RN,final_actual_signal=y[-1,4*n+site]/c[site],
                final_perceived_signal=d['perceived_signal'][-1,site],final_native_recipient_signal=native['state'][-1,4*n+site]/c[site])
            row=next(o for o in actual['cells'] if o['site']==site)
            for name,value in expected.items():
                ok=row[name]==value if isinstance(value,(bool,str,int)) else np.isclose(row[name],value,rtol=1e-11,atol=1e-14)
                check(key+f':cell-{site}-'+name,ok)
            primary=outcomes[(t['arm'],t['sign'],cfg['primary_variant'])]['cells'][int(np.flatnonzero(ids==site)[0])]
            check(key+f':cell-{site}-primary-classification',classification==primary['classification'])
            classified.append(dict(arm=t['arm'],sign=t['sign'],variant=t['variant'],site=int(site),classification=classification))
        others=np.setdiff1d(np.arange(n),ids)
        response=np.sqrt(np.mean(((x[:,others]-ref[:,others])/B)**2,axis=-1)).max()
        check(key+':unexchanged-response',np.isclose(response,actual['maximum_unexchanged_profile_response'],rtol=1e-12,atol=1e-14))
    check('all-gates-reconstructed',set(reconstructed)=={o['name'] for o in r['checks']})
    for original in r['checks']:
        name=original['name']
        check(name+':reported-value',np.isclose(reconstructed[name],original['value'],rtol=1e-10,atol=2e-14))
        check(name+':reported-pass',original['passed']==bool(reconstructed[name]<=original['limit']))
    check('no-expansion',r['integrations']==32 and r['new_prefix_integrations']==r['root_calls']==r['fits']==r['new_developmental_histories']==0)
    check('registered-numerics-pass',r['numerical_checks_passed'] and not r['failed_checks'])
    report=dict(passed=all(o['passed'] for o in checks),check_count=len(checks),checks=checks,failed=[o for o in checks if not o['passed']],
        reconstructed_numerical_checks=len(reconstructed),classifications=classified,additional_integrations=0,
        auditor_sha256=sha(__file__),result_sha256=sha(root/'result.json'))
    with (root/'independent_audit.json').open('x') as f:json.dump(report,f,indent=2);f.write('\n')
    print(json.dumps({k:v for k,v in report.items() if k not in ('checks','classifications')},indent=2));return report

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);args=p.parse_args();audit(args.root)
