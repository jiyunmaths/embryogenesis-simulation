"""Independent block, amount and outcome reconstruction from saved arrays only."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def cell_rhs(x,F,p):
    G,N,R,E=x.T;h=lambda z,k,r:z**r/(k**r+z**r)
    return np.column_stack([
        (p['vsg1']*h(E,p['Kag1'],p['r'])+p['vsg2']*h(G,p['Kag2'],p['s']))/(1+(N/p['Kig'])**p['q'])-p['kdg']*G,
        (p['vsn1']/(1+(E/p['Kin1'])**p['u'])+p['vsn2']*h(N,p['Kan'],p['v']))/(1+(G/p['Kin2'])**p['w'])-p['kdn']*N,
        p['vsfr1']/(1+N/p['Kifr'])+p['vsfr2']*h(G,p['Kafr'],1)-p['kdfr']*R,
        p['va']*R*F/(p['Kd']+F)*(1-E)/(p['Ka']+1-E)-p['vin']*E/(p['Ki']+E)])


def audit(root):
    root=Path(root);reg=json.loads((root/'registration.json').read_text());cfg=reg['protocol']
    r=json.loads((root/'result.json').read_text());n=cfg['cells'];p=cfg['parameters'];lp=cfg['ligand_parameters'];limits=cfg['limits']
    checks=[];reconstructed={}
    def check(name,ok):checks.append(dict(name=name,passed=bool(ok)))
    def gate(name,value,limit):
        reconstructed[name]=float(value);check(name,np.isfinite(value) and value<=limit)
    def load(folder,key):
        with np.load(Path(folder)/'cases'/f'{key}.npz',allow_pickle=False) as d:return {k:d[k] for k in d.files}
    def fields(y):
        y=np.atleast_2d(y)
        return np.concatenate([y[:,:4*n].reshape(len(y),n,4),y[:,4*n:5*n,None]],axis=2)
    Gmax=(p['vsg1']+p['vsg2'])/p['kdg'];Nmax=(p['vsn1']+p['vsn2'])/p['kdn'];Rmax=(p['vsfr1']+p['vsfr2'])/p['kdfr']
    Fmax=max(cfg['initial_ligand_concentration'],(lp['basal']+lp['vsf']*Nmax**lp['z']/(lp['Kaf']**lp['z']+Nmax**lp['z']))/lp['kdf'])
    scale=np.array([Gmax,Nmax,Rmax,1.,Fmax]);bounds=np.r_[np.tile(scale[:4],n),np.full(n,Fmax)];size=len(bounds)
    for i,(path,pin) in enumerate(reg['sources_sha256'].items()):
        check('live-source:'+path,sha(path)==pin)
        check('archived-source:'+path,sha(root/'source'/f'{i:02d}-{Path(path).name}')==pin)
    for path,pin in {**cfg['parent_receipts'],**cfg['source_files']}.items():check('parent:'+path,sha(path)==pin)
    receipt=json.loads((root/'completion.json').read_text())
    for name in ('result','registration'):check(name+'-receipt',sha(root/(name+'.json'))==receipt[name+'_sha256'])
    tasks=reg['tasks'];records={t['key']:t for t in r['cases']};cache={t['key']:load(root,t['key']) for t in tasks}
    check('bounded-exact-task-set',len(tasks)==32 and set(records)==set(cache))
    check('bounded-exact-file-set',{z.stem for z in (root/'cases').glob('*.npz')}==set(cache))
    outcomes={(o['cell_donor'],o['ligand_donor'],o['sign'],o['variant']):o for o in r['outcomes']}
    independent_outcomes={}
    for t in tasks:
        key=t['key'];d=cache[key];y=d['state'];c=t['cell_donor'];l=t['ligand_donor']
        def pair(c2=c,l2=l,sign=t['sign'],variant=t['variant']):return cache[f'C-{c2}-F-{l2}-{sign}-{variant}']
        C=load(cfg['parent_root'],t['cell_parent'])['state'][-1];L=load(cfg['parent_root'],t['ligand_parent'])['state'][-1]
        F=L[4*n:-2] if l=='local' else np.repeat(L[4*n],n)
        expected=np.r_[C[:4*n],F,L[-2:]]
        check(key+':hash',sha(root/'cases'/f'{key}.npz')==records[key]['sha256'])
        check(key+':metadata',all(records[key].get(k)==v for k,v in t.items()))
        check(key+':finite',all(np.isfinite(a).all() for a in d.values()))
        check(key+':observations',np.array_equal(d['times'],np.arange(10.,100.125,.25)))
        check(key+':internal-order',np.all(np.diff(d['internal_times'])>0))
        check(key+':max-step',np.max(np.diff(d['internal_times']))<=.25+1e-12)
        gate(key+':mapping',float(not all(np.array_equal(expected,v) for v in [d['initial'],y[0],d['internal_state'][0]])),0.)
        gate(key+':source-snapshots',float(not(np.array_equal(C,d['cell_source']) and np.array_equal(L,d['ligand_source']))),0.)
        gate(key+':interval',max(abs(d['internal_times'][0]-10.),abs(d['internal_times'][-1]-100.)),0.)
        c2='well_mixed' if c=='local' else 'local';l2='well_mixed' if l=='local' else 'local'
        gate(key+':fixed-ligand-block',np.max(abs(y[0,4*n:]-pair(c2=c2)['state'][0,4*n:])),0.)
        gate(key+':fixed-cell-block',np.max(abs(y[0,:4*n]-pair(l2=l2)['state'][0,:4*n])),0.)
        a=fields(y[0])[0];b=fields(pair(l2=l2)['state'][0])[0]
        gate(key+':fixed-cell-initial-GNR-rhs',np.max(abs(cell_rhs(a[:,:4],a[:,4],p)[:,:3]-cell_rhs(b[:,:4],b[:,4],p)[:,:3])),0.)
        Qdonor=L[4*n:-2].sum() if l=='local' else n*L[4*n]
        check(key+':donor-amount',abs(y[0,4*n:5*n].sum()-Qdonor)<=1e-14)
        check(key+':donor-budgets',np.array_equal(y[0,-2:],L[-2:]))
        for label,z in [('internal',d['internal_state']),('sampled',y)]:
            gate(key+':box-'+label,max(0.,float(np.max(-z[:,:size]/bounds)),float(np.max(z[:,:size]/bounds-1))),limits['physical_box'])
            amount=z[:,4*n:5*n].sum(1);P,D=z[:,-2],z[:,-1];origin=n*cfg['initial_ligand_concentration']
            gate(key+':budget-'+label,np.max(abs(amount-origin-P+D)/np.maximum.reduce([np.full(len(z),origin),abs(P),abs(D)])),limits['budget'])
        if t['variant']!=cfg['primary_variant']:
            other=pair(variant=cfg['primary_variant'])['state'][:,:size]
            gate(key+':path',np.max(abs(y[:,:size]-other)/bounds),limits['normalized_path'])
            mask=(y[:,:size]>limits['log_floor']*bounds)&(other>limits['log_floor']*bounds)
            gate(key+':positive-log',np.max(abs(np.log(y[:,:size][mask])-np.log(other[mask])),initial=0.),limits['positive_log_path'])
        target=None
        if c==l=='local':target=(cfg['parent_root'],f"local-withdrawn_{t['sign']}-{t['variant']}-suffix")
        if c==l=='well_mixed':target=(cfg['common_root'],f"local-{t['sign']}-{t['variant']}")
        if target:
            old=load(*target);gate(key+':replay-times',float(not np.array_equal(d['times'],old['times'])),0.)
            gate(key+':source-replay',np.max(abs(y[:,:size]-old['state'][:,:size])/bounds),limits['source_replay'])
            gate(key+':source-budget-replay',np.max(abs(y[:,-2:]-old['state'][:,-2:]))/max(1.,float(np.max(abs(old['state'][:,-2:])))),limits['source_replay'])
        if t['sign']=='plus':
            other=fields(pair(sign='minus')['state'])
            gate(key+':rotation',np.max(abs(np.roll(fields(y),1,axis=1)-other)/scale),limits['rotation'])
        f=fields(y);x=f[...,:2]/scale[:2];center=x-x.mean(1,keepdims=True);ranges=np.ptp(x,axis=1)
        cov=(center[:,:,0]*center[:,:,1]).mean(1);proj=(center*((-1.)**np.arange(n))[None,:,None]).mean(1)
        resolved=(ranges>.001).all(1)&(cov<0);late=d['times']>=80.
        at=bool(resolved[0]);end=bool(resolved[late].all());same=bool((proj[late]*proj[0]>0).all())
        classification='retained' if at and end and same else 'delayed_formation' if end and not at else 'late_reoriented' if end else 'erased' if at else 'not_established'
        expected=dict(resolved_at_switch=at,sustained_late=end,orientation_preserved=same,classification=classification,
            ranges_at_switch=ranges[0],final_ranges=ranges[-1],late_minimum_ranges=ranges[late].min(0),
            projections_at_switch=proj[0],final_projections=proj[-1],final_ligand_range=np.ptp(f[-1,:,4]),
            final_ligand_mean=f[-1,:,4].mean(),ligand_contrast_projection=np.mean((f[-1,:,4]-f[-1,:,4].mean())*((-1.)**np.arange(n))))
        actual=outcomes[(c,l,t['sign'],t['variant'])]
        for name,value in expected.items():
            ok=actual[name]==value if isinstance(value,(bool,str)) else np.allclose(actual[name],value,rtol=1e-12,atol=1e-14)
            check(key+':outcome-'+name,ok)
        check(key+':classification-primary',classification==outcomes[(c,l,t['sign'],cfg['primary_variant'])]['classification'])
        independent_outcomes[(c,l,t['sign'],t['variant'])]=classification
    rules={('erased','retained'):'follows_intracellular_donor',('retained','erased'):'follows_ligand_donor',('retained','retained'):'either_block_replacement_rescues',('erased','erased'):'both_shared_blocks_required'}
    interpretations=[]
    for v in cfg['variants']:
        for s in cfg['signs']:
            o=lambda c,l:independent_outcomes[(c,l,s,v)]
            conclusion=rules.get((o('local','well_mixed'),o('well_mixed','local')),'unclassified') if o('local','local')=='erased' and o('well_mixed','well_mixed')=='retained' else 'baseline_outcomes_differ'
            actual=next(a for a in r['interpretations'] if a['variant']==v and a['sign']==s)
            check(v+'-'+s+':interpretation',actual['interpretation']==conclusion)
            interpretations.append(dict(variant=v,sign=s,interpretation=conclusion))
    check('all-registered-gates-reconstructed',set(reconstructed)=={c['name'] for c in r['checks']})
    for original in r['checks']:
        name=original['name'];check(name+':reported-value',np.isclose(reconstructed[name],original['value'],rtol=1e-12,atol=1e-15))
        check(name+':reported-pass',original['passed']==bool(reconstructed[name]<=original['limit']))
    check('no-expansion',r['integrations']==32 and r['new_prefix_integrations']==r['fits']==r['root_calls']==r['new_developmental_histories']==0)
    check('registered-numerics-pass',r['numerical_checks_passed'] and not r['failed_checks'])
    report=dict(passed=all(c['passed'] for c in checks),check_count=len(checks),checks=checks,failed=[c for c in checks if not c['passed']],
        reconstructed_numerical_checks=len(reconstructed),interpretations=interpretations,additional_integrations=0,
        auditor_sha256=sha(__file__),result_sha256=sha(root/'result.json'))
    with (root/'independent_audit.json').open('x') as f:json.dump(report,f,indent=2);f.write('\n')
    print(json.dumps({k:v for k,v in report.items() if k!='checks'},indent=2));return report

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);args=p.parse_args();audit(args.root)
