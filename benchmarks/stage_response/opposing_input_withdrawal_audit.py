"""Independent saved-array withdrawal audit: no producer imports or integrations."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def audit(root):
    root=Path(root);read=lambda p:json.loads(Path(p).read_text());reg=read(root/'registration.json');cfg=reg['protocol'];r=read(root/'result.json')
    p=cfg['parameters'];lp=cfg['ligand_parameters'];n=cfg['cells'];L=cfg['limits'];checks=[];gates={};classified=[]
    def check(name,ok):checks.append(dict(name=name,passed=bool(ok)))
    def gate(name,value,limit):gates[name]=float(value);check(name,np.isfinite(value) and value<=limit)
    def load(folder,key):
        with np.load(Path(folder)/'cases'/f'{key}.npz',allow_pickle=False) as d:return {k:d[k] for k in d.files}
    B=np.array([(p['vsg1']+p['vsg2'])/p['kdg'],(p['vsn1']+p['vsn2'])/p['kdn'],(p['vsfr1']+p['vsfr2'])/p['kdfr'],1.])
    maximum=(lp['basal']+lp['vsf']*B[1]**lp['z']/(lp['Kaf']**lp['z']+B[1]**lp['z']))/lp['kdf']
    def readout(current,original,opposite,late):
        marker=(current[:,:2]-(original[:,:2]+opposite[:,:2])/2)/B[:2]*np.sign(opposite[:,:2]-original[:,:2])
        D0=np.sqrt(np.mean(((current-original)/B)**2,1));D1=np.sqrt(np.mean(((current-opposite)/B)**2,1));margin=D0-D1
        markers=bool(np.all(marker[late]>L['marker_margin']));profile=bool(np.all(margin[late]>L['profile_margin']))
        label='qualified_switch' if markers and profile else 'marker_only' if markers else 'profile_only' if profile else 'not_qualified'
        return dict(classification=label,qualified_switch=markers and profile,marker_inversion=markers,opposite_nearer=profile,
            final_marker_margins=marker[-1],late_minimum_marker_margins=marker[late].min(0),final_original_distance=D0[-1],final_opposite_distance=D1[-1],
            final_profile_margin=margin[-1],late_minimum_profile_margin=margin[late].min())
    def same(a,b):
        if isinstance(b,dict):return set(a)==set(b) and all(same(a[k],v) for k,v in b.items())
        if b is None or isinstance(b,(str,bool,int)):return a==b
        return bool(np.allclose(a,b,rtol=1e-10,atol=2e-14))
    for i,(path,pin) in enumerate(reg['sources_sha256'].items()):
        check('live:'+path,sha(path)==pin);check('archive:'+path,sha(root/'source'/f'{i:02d}-{Path(path).name}')==pin)
    for path,pin in {**cfg['parent_pins'],**cfg['source_files']}.items():check('parent:'+path,sha(path)==pin)
    parent=Path(cfg['parent_root']);old=read(parent/'result.json');oldreg=read(parent/'registration.json')
    check('qualified-parent',old['complete'] and old['numerical_checks_passed'] and read(parent/'independent_audit.json')['passed'])
    for k in ['parameters','ligand_parameters','edge_conductance','limits']:check('unchanged:'+k,cfg[k]==oldreg['protocol'][k])
    for path,v in read(parent/'artifact_manifest.json')['files'].items():check('parent-artifact:'+path,sha(parent/path)==v['sha256'])
    receipt=read(root/'completion.json')
    for name in ['result','registration']:check(name+'-receipt',sha(root/(name+'.json'))==receipt[name+'_sha256'])
    tasks=reg['tasks'];cache={t['key']:load(root,t['key']) for t in tasks};records={v['key']:v for v in r['cases']}
    expected={f'{a}-{s}-{v}' for a in ['native','sham','maintained','withdrawn'] for s in ['plus','minus'] for v in cfg['variants']}
    check('bounded-task-set',len(tasks)==32 and set(cache)==set(records)==expected)
    check('exact-files',{v.stem for v in (root/'cases').glob('*.npz')}==expected)
    outcomes={(o['arm'],o['sign'],o['variant']):o for o in r['outcomes']}
    for t in tasks:
        key=t['key'];d=cache[key];y=d['state'];s=load(parent,t['parent']);initial=s['state'][-1];c=s['capacities'];ids=(np.array(cfg['targets_plus'])+(cfg['minus_rotation'] if t['sign']=='minus' else 0))%n
        source_arm='bounded_opposing' if t['arm'] in ['maintained','withdrawn'] else 'native'
        check(key+':mapping',t['parent']==f"{source_arm}-{t['sign']}-{cfg['parent_variant'][t['variant']]}" and t['native']==f"native-{t['sign']}-{t['variant']}")
        forced=s['forced_sites'] if t['arm']=='maintained' else np.array([],dtype=int);uforced=s['forced_u'] if t['arm']=='maintained' else np.array([],dtype=float)
        Fmax=max(maximum,float(np.max(initial[4*n:5*n]/c)));bounds=np.r_[np.tile(B,n),c*Fmax];size=5*n
        structure=dict(capacities=c,conductances=s['conductances'],family=s['family'],targets=ids,
            source_forced_sites=s['forced_sites'],source_forced_u=s['forced_u'],forced_sites=forced,forced_u=uforced)
        native=cache[t['native']];rx=native['state'][:,:4*n].reshape(-1,n,4);x=y[:,:4*n].reshape(-1,n,4)
        check(key+':hash',sha(root/'cases'/f'{key}.npz')==records[key]['sha256'])
        check(key+':metadata',all(records[key].get(k)==v for k,v in t.items()) and records[key]['solver']==cfg['variants'][t['variant']])
        check(key+':finite',all(np.isfinite(a).all() for a in d.values()))
        check(key+':native-grid',np.array_equal(d['times'],native['times']))
        gate(key+':initial',float(not all(np.array_equal(initial,z) for z in [d['initial'],y[0],d['internal_state'][0],d['source_initial']])),0.)
        gate(key+':structure',float(not all(np.array_equal(v,d[k]) for k,v in structure.items())),0.)
        gate(key+':source-time',abs(s['times'][-1]-280.),0.)
        gate(key+':observation-grid',float(not np.array_equal(d['times'],np.linspace(280,370,361))),0.)
        gate(key+':internal-interval',max(abs(d['internal_times'][0]-280),abs(d['internal_times'][-1]-370)),0.)
        gate(key+':internal-order',float(not np.all(np.diff(d['internal_times'])>0)),0.)
        gate(key+':max-step',max(0.,float(np.diff(d['internal_times']).max()-.25-1e-12)),0.)
        for label,z in [('internal',d['internal_state']),('sampled',y)]:
            gate(key+':box-'+label,max(0.,float(np.max(-z[:,:size]/bounds)),float(np.max(z[:,:size]/bounds-1))),L['physical_box'])
            origin=cfg['parent_families']*cfg['initial_ligand_concentration'];Q=z[:,4*n:5*n].sum(1);P,D=z[:,-2],z[:,-1]
            gate(key+':budget-'+label,np.max(abs(Q-origin-P+D)/np.maximum.reduce([np.full(len(z),origin),abs(P),abs(D)])),L['budget'])
        F=y[:,4*n:5*n]/c;u=F/(p['Kd']+F);u[:,forced]=uforced
        gate(key+':occupancy',np.max(abs(u-d['input_occupancy'])),0.)
        gate(key+':occupancy-box',max(0.,float(-u.min()),float(u.max()-1)),0.)
        if t['variant']!=cfg['primary_variant']:
            other=cache[f"{t['arm']}-{t['sign']}-{cfg['primary_variant']}"]['state'][:,:size]
            gate(key+':path',np.max(abs(y[:,:size]-other)/bounds),L['normalized_path'])
            mask=(y[:,:size]>L['log_floor']*bounds)&(other>L['log_floor']*bounds)
            gate(key+':positive-log',np.max(abs(np.log(y[:,:size][mask])-np.log(other[mask])),initial=0.),L['positive_log_path'])
        if t['arm']=='sham':gate(key+':sham-exact',float(not all(np.array_equal(d[k],native[k]) for k in ['times','state','internal_times','internal_state','input_occupancy'])),0.)
        if t['sign']=='plus':
            other=cache[f"{t['arm']}-minus-{t['variant']}"]
            def fields(z):return np.concatenate([z[:,:4*n].reshape(-1,n,4),(z[:,4*n:5*n]/c)[...,None]],2)
            gate(key+':rotation',np.max(abs(np.roll(fields(y),cfg['minus_rotation'],1)-fields(other['state']))/np.r_[B,Fmax]),L['rotation'])
        if t['arm']=='withdrawn':
            held=cache[f"maintained-{t['sign']}-{t['variant']}"]
            gate(key+':common-state-fork',float(not np.array_equal(d['initial'],held['initial'])),0.)
            # Explicit difference in ERK activation. Amount/G/N/R equations unchanged.
            delta=np.zeros(5*n+2);ix=initial[:4*n].reshape(n,4);F0=initial[4*n:5*n]/c
            for site,uu in zip(s['forced_sites'],s['forced_u']):
                R,E=ix[site,2:];delta[4*site+3]=p['va']*R*(F0[site]/(p['Kd']+F0[site])-uu)*(1-E)/(p['Ka']+1-E)
            mask=np.ones(len(delta),bool);mask[4*ids+3]=False
            gate(key+':withdrawal-locality',np.max(abs(delta[mask])),0.)
        actual=outcomes[(t['arm'],t['sign'],t['variant'])];late=d['times']>=350
        for site,opp in zip(ids,ids[::-1]):
            retained=readout(x[:,site],rx[:,site],rx[:,opp],late);returned=readout(x[:,site],rx[:,opp],rx[:,site],late)
            label='returned_toward_original' if returned['qualified_switch'] else 'retained_reversed_profile' if retained['qualified_switch'] else 'mixed_or_unresolved'
            check(key+f':exclusive-{site}',not(retained['qualified_switch'] and returned['qualified_switch']))
            separation=np.sqrt(np.mean(((rx[:,site]-rx[:,opp])/B)**2,1))
            gate(key+f':reference-separation-{site}',max(0.,L['reference_separation']-separation.min()),0.)
            if t['arm'] in ['maintained','withdrawn']:
                initial_outcome=readout(x[:1,site],rx[:1,site],rx[:1,opp],np.array([True]))
                gate(key+f':initial-reversal-{site}',float(not initial_outcome['qualified_switch']),0.)
            expected_row=dict(site=int(site),opposite_site=int(opp),classification=label,retention=retained,return_to_original=returned,
                final_start_state_distance=np.sqrt(np.mean(((x[-1,site]-x[0,site])/B)**2)),final_actual_signal=F[-1,site],
                initial_input_change=u[0,site]-s['input_occupancy'][-1,site])
            row=next(v for v in actual['cells'] if v['site']==site)
            for name,value in expected_row.items():check(key+f':cell-{site}-'+name,same(row[name],value))
            primary=outcomes[(t['arm'],t['sign'],cfg['primary_variant'])]['cells'][int(np.flatnonzero(ids==site)[0])]
            check(key+f':primary-class-{site}',label==primary['classification'])
            classified.append(dict(arm=t['arm'],sign=t['sign'],variant=t['variant'],site=int(site),classification=label))
        others=np.setdiff1d(np.arange(n),ids);response=np.sqrt(np.mean(((x[:,others]-rx[:,others])/B)**2,-1)).max()
        check(key+':untargeted-response',np.isclose(response,actual['maximum_untargeted_profile_response'],rtol=1e-11,atol=2e-14))
    check('all-gates-reconstructed',set(gates)=={v['name'] for v in r['checks']})
    for v in r['checks']:
        check(v['name']+':value',np.isclose(gates[v['name']],v['value'],rtol=1e-10,atol=2e-14));check(v['name']+':pass',v['passed']==bool(gates[v['name']]<=v['limit']))
    check('bounded-execution',r['integrations']==32 and r['new_prefix_integrations']==r['root_calls']==r['fits']==r['new_developmental_histories']==0 and r['withdrawal_performed'])
    check('reported-numerical-status',r['complete'] and r['numerical_checks_passed']==all(v['passed'] for v in r['checks']) and r['failed_checks']==[v for v in r['checks'] if not v['passed']])
    report=dict(passed=all(v['passed'] for v in checks),numerically_qualified=r['numerical_checks_passed'],check_count=len(checks),checks=checks,failed=[v for v in checks if not v['passed']],
        reconstructed_numerical_checks=len(gates),classifications=classified,additional_integrations=0,auditor_sha256=sha(__file__),result_sha256=sha(root/'result.json'))
    with (root/'independent_audit.json').open('x') as f:json.dump(report,f,indent=2);f.write('\n')
    print(json.dumps({k:v for k,v in report.items() if k not in ['checks','classifications']},indent=2));return report

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root',type=Path);audit(parser.parse_args().root)
