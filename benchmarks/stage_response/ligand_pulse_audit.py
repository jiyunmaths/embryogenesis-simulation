"""Independent saved-array audit. No assay imports, integration or root calls."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def audit(root):
    root=Path(root);reg=json.loads((root/'registration.json').read_text())
    cfg=reg['protocol'];result=json.loads((root/'result.json').read_text());n=cfg['cells']
    p=cfg['parameters'];lp=cfg['ligand_parameters'];limits=cfg['limits'];checks=[];reconstructed={}
    def check(name,condition):checks.append(dict(name=name,passed=bool(condition)))
    def gate(name,value,limit):
        reconstructed[name]=float(value)
        check(name,np.isfinite(value) and value<=limit)
    def load(key):
        with np.load(root/'cases'/f'{key}.npz',allow_pickle=False) as z:return {k:z[k] for k in z.files}
    def fields(y,context):
        x=y[:,:4*n].reshape(len(y),n,4)
        F=y[:,4*n:5*n] if context=='local' else np.repeat(y[:,4*n:4*n+1],n,axis=1)
        return np.concatenate((x,F[...,None]),axis=2)
    Gmax=(p['vsg1']+p['vsg2'])/p['kdg'];Nmax=(p['vsn1']+p['vsn2'])/p['kdn']
    Rmax=(p['vsfr1']+p['vsfr2'])/p['kdfr']
    Fmax=max(cfg['initial_ligand_concentration'],(lp['basal']+lp['vsf']*Nmax**lp['z']/(lp['Kaf']**lp['z']+Nmax**lp['z']))/lp['kdf'])
    scales=np.array([Gmax,Nmax,Rmax,1.,Fmax])
    for i,(path,pin) in enumerate(reg['sources_sha256'].items()):
        check('live-source:'+path,sha(path)==pin)
        check('archived-source:'+path,sha(root/'source'/f'{i:02d}-{Path(path).name}')==pin)
    completion=json.loads((root/'completion.json').read_text())
    for name in ('result','registration'):check(name+'-receipt',completion[name+'_sha256']==sha(root/(name+'.json')))
    expected_tasks=reg['tasks'];metadata={r['key']:r for r in result['cases']}
    check('exact-task-set',set(metadata)=={t['key'] for t in expected_tasks} and len(metadata)==64)
    check('exact-file-set',{z.stem for z in (root/'cases').glob('*.npz')}==set(metadata))
    for t in expected_tasks:
        key=t['key'];d=load(key)
        check(key+':hash',sha(root/'cases'/f'{key}.npz')==metadata[key]['sha256'])
        check(key+':metadata',all(metadata[key].get(k)==v for k,v in t.items()))
        check(key+':finite',all(np.isfinite(a).all() for a in d.values()))
        a,b=(0.,cfg['cue']['end']) if t['stage']=='prefix' else (cfg['cue']['end'],cfg['duration'])
        check(key+':interval',d['internal_times'][0]==a and d['internal_times'][-1]==b and np.all(np.diff(d['internal_times'])>0))
        check(key+':observations',np.array_equal(d['times'],np.arange(a,b+.125,.25)))
        check(key+':accepted-step',np.max(np.diff(d['internal_times']))<=cfg['max_step']+1e-12)
        if t['stage']=='prefix':
            expected=np.r_[np.tile(cfg['initial_cell'],n),np.full(n if t['context']=='local' else 1,cfg['initial_ligand_concentration']),0.,0.]
            check(key+':uniform-initial',np.array_equal(d['initial'],expected) and np.array_equal(d['state'][0],expected))
    paths={}
    for t in expected_tasks:
        if t['stage']!='suffix':continue
        prefix=load(t['parent']);suffix=load(t['key'])
        paths[t['key']]=dict(times=np.r_[prefix['times'],suffix['times'][1:]],state=np.r_[prefix['state'],suffix['state'][1:]],internal_state=np.r_[prefix['internal_state'],suffix['internal_state'][1:]])
    source=np.load(cfg['source_pair']['paths'],allow_pickle=False)
    for k in ('paths','summary'):check('source-pair-'+k,sha(cfg['source_pair'][k])==cfg['source_pair'][k+'_sha256'])
    outcomes={(v['context'],v['arm']):v for v in result['outcomes']}
    for t in expected_tasks:
        if t['stage']!='suffix':continue
        key=t['key'];context=t['context'];d=paths[key];y=d['state'];f=fields(y,context)
        q=load(key);pre=load(t['parent']);size=4*n+(n if context=='local' else 1)
        bounds=np.r_[np.tile(scales[:4],n),np.full(n if context=='local' else 1,Fmax)]
        gate(key+':fork',float(not(np.array_equal(pre['state'][-1],q['initial']) and np.array_equal(q['initial'],q['state'][0]) and np.array_equal(q['initial'],q['internal_state'][0]))),0.)
        gate(key+':switch',max(abs(pre['internal_times'][-1]-cfg['cue']['end']),abs(q['internal_times'][0]-cfg['cue']['end'])),0.)
        check(key+':exact-prefix-endpoint',np.array_equal(pre['state'][-1],pre['internal_state'][-1]))
        for label,z in [('internal',d['internal_state']),('sampled',y)]:
            gate(key+':box-'+label,max(0.,float(np.max(-z[:,:size]/bounds)),float(np.max(z[:,:size]/bounds-1))),limits['physical_box'])
            amount=z[:,4*n:5*n].sum(1) if context=='local' else n*z[:,4*n]
            P,D=z[:,-2],z[:,-1];origin=n*cfg['initial_ligand_concentration']
            gate(key+':budget-'+label,np.max(abs(amount-origin-P+D)/np.maximum.reduce([np.full(len(z),origin),abs(P),abs(D)])),limits['budget'])
        if t['variant']!=cfg['primary_variant']:
            other=paths[f"{context}-{t['arm']}-{cfg['primary_variant']}-suffix"]['state'][:,:size]
            gate(key+':path',np.max(abs(y[:,:size]-other)/bounds),limits['normalized_path'])
            eligible=(y[:,:size]>limits['log_floor']*bounds)&(other>limits['log_floor']*bounds)
            gate(key+':positive-log',np.max(abs(np.log(y[:,:size][eligible])-np.log(other[eligible])),initial=0.),limits['positive_log_path'])
        if t['arm']=='no_cue':
            gate(key+':uniformity',np.max(np.ptp(f/scales,axis=1)),limits['uniformity'])
            context2='well_mixed' if context=='local' else 'local'
            other=fields(paths[f"{context2}-no_cue-{t['variant']}-suffix"]['state'],context2)
            gate(key+':common-reference',np.max(abs(f-other)/scales),limits['uniform_reference'])
        elif t['arm'].endswith('plus'):
            other=fields(paths[key.replace('_plus-','_minus-')]['state'],context)
            gate(key+':rotation',np.max(abs(np.roll(f,1,axis=1)-other)/scales),limits['rotation'])
        if context=='well_mixed' and t['arm'].startswith('maintained'):
            sourcekey='published__gamma_'+('minus' if t['arm'].endswith('plus') else 'plus')+'__'+t['variant']
            old=source[sourcekey+'__sampled_states'];expected=np.empty_like(f)
            for i in range(n):expected[:,i,:4]=old[:,4*(i%2):4*(i%2)+4];expected[:,i,4]=old[:,8]
            gate(key+':source-replay',np.max(abs(f-expected)/scales),limits['source_replay'])
            budgets=source[sourcekey+'__sampled_budgets']*n
            gate(key+':source-budget-replay',np.max(abs(y[:,-2:]-budgets))/max(1.,float(np.max(abs(budgets)))),limits['source_replay'])
        if t['variant']!=cfg['primary_variant']:continue
        # Independent definition, not imports from the assay analysis.
        z=f[...,:2]/scales[:2];center=z-z.mean(1,keepdims=True)
        ranges=z.max(1)-z.min(1);cov=(center[:,:,0]*center[:,:,1]).mean(1)
        proj=(center*((-1.)**np.arange(n))[None,:,None]).mean(1)
        resolved=(ranges>.001).all(1)&(cov<0);idx=np.flatnonzero(d['times']==10.)[0];late=d['times']>=80.
        at=bool(resolved[idx]);end=bool(resolved[late].all());same=bool((proj[late]*proj[idx]>0).all())
        classification='retained' if end and at and same else 'delayed_formation' if end and not at else 'late_reoriented' if end else 'erased' if at else 'not_established'
        if t['arm'].startswith('maintained'):classification='sustained_under_bias' if end else 'not_sustained_under_bias'
        if t['arm']=='no_cue':classification='no_cue_control'
        expected=dict(resolved_at_switch=at,sustained_late=end,orientation_preserved=same,classification=classification,
            ranges_at_switch=ranges[idx],final_ranges=ranges[-1],late_minimum_ranges=ranges[late].min(0),
            projections_at_switch=proj[idx],final_projections=proj[-1],final_ligand_range=np.ptp(f[-1,:,4]),
            final_ligand_mean=f[-1,:,4].mean(),ligand_contrast_projection=np.mean((f[-1,:,4]-f[-1,:,4].mean())*((-1.)**np.arange(n))),
            final_perceived_signal_range=np.ptp(f[-1,:,4]*(1+t['amplitude']*((-1.)**np.arange(n)))))
        actual=outcomes[(context,t['arm'])]
        for name,value in expected.items():
            ok=actual[name]==value if isinstance(value,(bool,str)) else np.allclose(actual[name],value,rtol=1e-12,atol=1e-14)
            check(key+':outcome-'+name,ok)
    source.close()
    check('all-numerical-checks-reconstructed',set(reconstructed)=={c['name'] for c in result['checks']})
    for original in result['checks']:
        name=original['name'];check(name+':reported-value',np.isclose(reconstructed[name],original['value'],rtol=1e-12,atol=1e-15))
        check(name+':reported-pass',original['passed']==bool(reconstructed[name]<=original['limit']))
    check('declared-integration-budget',result['segment_integrations']==64 and result['represented_trajectories']==40)
    check('no-fits-roots-new-histories',result['root_calls']==result['fits']==result['new_developmental_histories']==0)
    check('all-registered-checks-pass',result['numerical_checks_passed'] and not result['failed_checks'])
    report=dict(passed=all(c['passed'] for c in checks),checks=checks,failed=[c for c in checks if not c['passed']],
        check_count=len(checks),reconstructed_numerical_checks=len(reconstructed),additional_integrations=0,
        result_sha256=sha(root/'result.json'),auditor_sha256=sha(__file__))
    with (root/'independent_audit.json').open('x') as f:json.dump(report,f,indent=2);f.write('\n')
    print(json.dumps({k:v for k,v in report.items() if k!='checks'},indent=2))
    return report

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root',type=Path)
    args=parser.parse_args();audit(args.root)
