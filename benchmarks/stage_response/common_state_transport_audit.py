"""Independent array reconstruction; no assay imports or additional integration."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def cell_rhs(x,F,p):
    G,N,R,E=x.T
    h=lambda z,k,r:z**r/(k**r+z**r)
    return np.column_stack([
        (p['vsg1']*h(E,p['Kag1'],p['r'])+p['vsg2']*h(G,p['Kag2'],p['s']))/(1+(N/p['Kig'])**p['q'])-p['kdg']*G,
        (p['vsn1']/(1+(E/p['Kin1'])**p['u'])+p['vsn2']*h(N,p['Kan'],p['v']))/(1+(G/p['Kin2'])**p['w'])-p['kdn']*N,
        p['vsfr1']/(1+N/p['Kifr'])+p['vsfr2']*h(G,p['Kafr'],1)-p['kdfr']*R,
        p['va']*R*F/(p['Kd']+F)*(1-E)/(p['Ka']+1-E)-p['vin']*E/(p['Ki']+E)])


def audit(root):
    root=Path(root);reg=json.loads((root/'registration.json').read_text());cfg=reg['protocol']
    r=json.loads((root/'result.json').read_text());parent=Path(cfg['parent_root']);n=cfg['cells']
    limits=cfg['limits'];p=cfg['parameters'];lp=cfg['ligand_parameters'];checks=[];reconstructed={}
    def check(name,ok):checks.append(dict(name=name,passed=bool(ok)))
    def gate(name,value,limit):
        reconstructed[name]=float(value);check(name,np.isfinite(value) and value<=limit)
    def load(folder,key):
        with np.load(folder/'cases'/f'{key}.npz',allow_pickle=False) as z:return {k:z[k] for k in z.files}
    def fields(y,context):
        y=np.atleast_2d(y);cells=y[:,:4*n].reshape(len(y),n,4)
        F=y[:,4*n:5*n] if context=='local' else np.repeat(y[:,4*n:4*n+1],n,axis=1)
        return np.concatenate([cells,F[...,None]],axis=2)
    Gmax=(p['vsg1']+p['vsg2'])/p['kdg'];Nmax=(p['vsn1']+p['vsn2'])/p['kdn'];Rmax=(p['vsfr1']+p['vsfr2'])/p['kdfr']
    Fmax=max(cfg['initial_ligand_concentration'],(lp['basal']+lp['vsf']*Nmax**lp['z']/(lp['Kaf']**lp['z']+Nmax**lp['z']))/lp['kdf'])
    scale=np.array([Gmax,Nmax,Rmax,1.,Fmax])
    for i,(path,pin) in enumerate(reg['sources_sha256'].items()):
        check('source:'+path,sha(path)==pin)
        check('snapshot:'+path,sha(root/'source'/f'{i:02d}-{Path(path).name}')==pin)
    for path,pin in cfg['source_files'].items():check('parent-array:'+path,sha(parent/path)==pin)
    for name in ('registration','result','verification'):
        check('parent-'+name,sha(parent/(name+'.json'))==cfg['parent_'+name+'_sha256'])
    check('parent-audit',sha(parent/'independent_audit.json')==cfg['parent_audit_sha256'])
    receipt=json.loads((root/'completion.json').read_text())
    for name in ('result','registration'):check(name+'-receipt',sha(root/(name+'.json'))==receipt[name+'_sha256'])
    tasks=reg['tasks'];records={t['key']:t for t in r['cases']};cache={t['key']:load(root,t['key']) for t in tasks}
    check('bounded-task-set',len(tasks)==24 and set(records)==set(cache))
    check('exact-output-set',{z.stem for z in (root/'cases').glob('*.npz')}==set(cache))
    outcomes={(o['context'],o['start'],o['variant']):o for o in r['outcomes']}
    classifications=[]
    for t in tasks:
        key=t['key'];context=t['context'];d=cache[key];y=d['state'];z=fields(y,context)
        source=load(parent,t['parent'])['state'][-1]
        expected=source.copy() if context=='well_mixed' else np.r_[source[:4*n],np.repeat(source[4*n],n),source[-2:]]
        bounds=np.r_[np.tile(scale[:4],n),np.repeat(Fmax,n if context=='local' else 1)];size=len(bounds)
        check(key+':hash',sha(root/'cases'/f'{key}.npz')==records[key]['sha256'])
        check(key+':metadata',all(records[key].get(k)==v for k,v in t.items()))
        check(key+':finite',all(np.isfinite(a).all() for a in d.values()))
        check(key+':observations',np.array_equal(d['times'],np.arange(10.,100.125,.25)))
        check(key+':internal-order',np.all(np.diff(d['internal_times'])>0))
        check(key+':max-step',np.max(np.diff(d['internal_times']))<=.25+1e-12)
        gate(key+':source-mapping',float(not all(np.array_equal(expected,a) for a in [d['initial'],y[0],d['internal_state'][0]])),0.)
        gate(key+':source-snapshot',float(not np.array_equal(source,d['source_initial'])),0.)
        gate(key+':interval',max(abs(d['internal_times'][0]-10.),abs(d['internal_times'][-1]-100.)),0.)
        other_context='well_mixed' if context=='local' else 'local'
        pair=cache[f"{other_context}-{t['start']}-{t['variant']}"]
        gate(key+':paired-initial-fields',np.max(abs(z[0]-fields(pair['state'][0],other_context)[0])),0.)
        gate(key+':paired-initial-budgets',np.max(abs(y[0,-2:]-pair['state'][0,-2:])),0.)
        if context=='local':
            localfields=z[0];sharedfields=fields(pair['state'][0],'well_mixed')[0]
            dc=cell_rhs(localfields[:,:4],localfields[:,4],p);ds=cell_rhs(sharedfields[:,:4],sharedfields[:,4],p)
            gate(key+':initial-cell-rhs',np.max(abs(dc-ds)/scale[:4]),1e-12)
            N=localfields[:,1];prod=lp['basal']+lp['vsf']*N**lp['z']/(lp['Kaf']**lp['z']+N**lp['z'])
            # Initial F is uniform, hence the conservative exchange is zero.
            dl=prod-lp['kdf']*localfields[:,4];dm=prod.mean()-lp['kdf']*sharedfields[0,4]
            gate(key+':initial-mean-ligand-rhs',abs(dl.mean()-dm),1e-12)
            budgets_l=np.array([prod.sum(),np.sum(lp['kdf']*localfields[:,4])])
            budgets_m=np.array([prod.sum(),n*lp['kdf']*sharedfields[0,4]])
            gate(key+':initial-budget-rhs',np.max(abs(budgets_l-budgets_m)),1e-12)
        for label,w in [('internal',d['internal_state']),('sampled',y)]:
            gate(key+':box-'+label,max(0.,float(np.max(-w[:,:size]/bounds)),float(np.max(w[:,:size]/bounds-1))),limits['physical_box'])
            amount=w[:,4*n:5*n].sum(1) if context=='local' else n*w[:,4*n]
            P,D=w[:,-2],w[:,-1];origin=n*cfg['initial_ligand_concentration']
            gate(key+':budget-'+label,np.max(abs(amount-origin-P+D)/np.maximum.reduce([np.full(len(w),origin),abs(P),abs(D)])),limits['budget'])
        if t['variant']!=cfg['primary_variant']:
            other=cache[f"{context}-{t['start']}-{cfg['primary_variant']}"]['state'][:,:size]
            gate(key+':path',np.max(abs(y[:,:size]-other)/bounds),limits['normalized_path'])
            eligible=(y[:,:size]>limits['log_floor']*bounds)&(other>limits['log_floor']*bounds)
            gate(key+':positive-log',np.max(abs(np.log(y[:,:size][eligible])-np.log(other[eligible])),initial=0.),limits['positive_log_path'])
        if context=='well_mixed':
            old=load(parent,t['replay']);gate(key+':replay-times',float(not np.array_equal(d['times'],old['times'])),0.)
            gate(key+':source-replay',np.max(abs(y[:,:size]-old['state'][:,:size])/bounds),limits['source_replay'])
            gate(key+':source-budget-replay',np.max(abs(y[:,-2:]-old['state'][:,-2:]))/max(1.,float(np.max(abs(old['state'][:,-2:])))),limits['source_replay'])
        if t['start']=='zero':
            gate(key+':uniformity',np.max(np.ptp(z/scale,axis=1)),limits['uniformity'])
            gate(key+':common-reference',np.max(abs(z-fields(pair['state'],other_context))/scale),limits['uniform_reference'])
        if t['start']=='plus':
            other=cache[key.replace('-plus-','-minus-')]['state']
            gate(key+':rotation',np.max(abs(np.roll(z,1,axis=1)-fields(other,context))/scale),limits['rotation'])
        # Outcome reconstruction for every numerical variant, not just primary.
        x=z[...,:2]/scale[:2];center=x-x.mean(1,keepdims=True);ranges=np.ptp(x,axis=1)
        cov=(center[:,:,0]*center[:,:,1]).mean(1);projections=(center*((-1.)**np.arange(n))[None,:,None]).mean(1)
        resolved=(ranges>.001).all(1)&(cov<0);late=d['times']>=80.
        start=bool(resolved[0]);end=bool(resolved[late].all());same=bool((projections[late]*projections[0]>0).all())
        classification='retained' if start and end and same else 'delayed_formation' if end and not start else 'late_reoriented' if end else 'erased' if start else 'not_established'
        if t['start']=='zero':classification='no_cue_control'
        expected=dict(resolved_at_switch=start,sustained_late=end,orientation_preserved=same,classification=classification,
            ranges_at_switch=ranges[0],final_ranges=ranges[-1],late_minimum_ranges=ranges[late].min(0),
            projections_at_switch=projections[0],final_projections=projections[-1],final_ligand_range=np.ptp(z[-1,:,4]),
            final_ligand_mean=z[-1,:,4].mean(),ligand_contrast_projection=np.mean((z[-1,:,4]-z[-1,:,4].mean())*((-1.)**np.arange(n))))
        actual=outcomes[(context,t['start'],t['variant'])]
        for name,value in expected.items():
            ok=actual[name]==value if isinstance(value,(bool,str)) else np.allclose(actual[name],value,rtol=1e-12,atol=1e-14)
            check(key+':outcome-'+name,ok)
        check(key+':classification-primary',classification==outcomes[(context,t['start'],cfg['primary_variant'])]['classification'])
        classifications.append(dict(context=context,start=t['start'],variant=t['variant'],classification=classification))
    check('all-gates-reconstructed',set(reconstructed)=={c['name'] for c in r['checks']})
    for original in r['checks']:
        name=original['name'];check(name+':reported-value',np.isclose(reconstructed[name],original['value'],rtol=1e-12,atol=1e-15))
        check(name+':reported-pass',original['passed']==bool(reconstructed[name]<=original['limit']))
    check('no-expansion',r['integrations']==24 and r['new_prefix_integrations']==r['fits']==r['root_calls']==r['new_developmental_histories']==0)
    check('registered-numerics-passed',r['numerical_checks_passed'] and not r['failed_checks'])
    report=dict(passed=all(c['passed'] for c in checks),check_count=len(checks),checks=checks,failed=[c for c in checks if not c['passed']],
        reconstructed_numerical_checks=len(reconstructed),outcomes=classifications,additional_integrations=0,
        auditor_sha256=sha(__file__),result_sha256=sha(root/'result.json'))
    with (root/'independent_audit.json').open('x') as f:json.dump(report,f,indent=2);f.write('\n')
    print(json.dumps({k:v for k,v in report.items() if k not in ('checks','outcomes')},indent=2))
    return report

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root',type=Path);args=parser.parse_args();audit(args.root)
