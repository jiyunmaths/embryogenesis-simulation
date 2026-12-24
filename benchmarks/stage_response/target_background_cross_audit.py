"""Independent saved-array factorial composition, transport-budget and profile audit."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def audit(root):
    root=Path(root);read=lambda p:json.loads(Path(p).read_text());reg=read(root/'registration.json');cfg=reg['protocol'];r=read(root/'result.json')
    p=cfg['parameters'];lp=cfg['ligand_parameters'];n=cfg['cells'];L=cfg['limits'];checks=[];gates={};classifications=[]
    def check(name,ok):checks.append(dict(name=name,passed=bool(ok)))
    def gate(name,value,limit):gates[name]=float(value);check(name,np.isfinite(value) and value<=limit)
    def load(folder,key):
        with np.load(Path(folder)/'cases'/f'{key}.npz',allow_pickle=False) as d:return {k:d[k] for k in d.files}
    def same(a,b):
        if isinstance(b,dict):return set(a)==set(b) and all(same(a[k],v) for k,v in b.items())
        if b is None or isinstance(b,(str,bool,int)):return a==b
        return bool(np.allclose(a,b,rtol=1e-10,atol=2e-14))
    B=np.array([(p['vsg1']+p['vsg2'])/p['kdg'],(p['vsn1']+p['vsn2'])/p['kdn'],(p['vsfr1']+p['vsfr2'])/p['kdfr'],1.])
    maximum=(lp['basal']+lp['vsf']*B[1]**lp['z']/(lp['Kaf']**lp['z']+B[1]**lp['z']))/lp['kdf']
    def readout(current,original,opposite,late):
        marker=(current[:,:2]-(original[:,:2]+opposite[:,:2])/2)/B[:2]*np.sign(opposite[:,:2]-original[:,:2]);D0=np.sqrt(np.mean(((current-original)/B)**2,1));D1=np.sqrt(np.mean(((current-opposite)/B)**2,1));margin=D0-D1
        markers=bool(np.all(marker[late]>L['marker_margin']));profile=bool(np.all(margin[late]>L['profile_margin']))
        label='qualified_switch' if markers and profile else 'marker_only' if markers else 'profile_only' if profile else 'not_qualified'
        return dict(classification=label,qualified_switch=markers and profile,marker_inversion=markers,opposite_nearer=profile,
            final_marker_margins=marker[-1],late_minimum_marker_margins=marker[late].min(0),final_original_distance=D0[-1],final_opposite_distance=D1[-1],final_profile_margin=margin[-1],late_minimum_profile_margin=margin[late].min())
    for i,(path,pin) in enumerate(reg['sources_sha256'].items()):
        check('live:'+path,sha(path)==pin);check('archive:'+path,sha(root/'source'/f'{i:02d}-{Path(path).name}')==pin)
    for path,pin in {**cfg['parent_pins'],**cfg['source_files']}.items():check('parent:'+path,sha(path)==pin)
    parent=Path(cfg['parent_root']);old=read(parent/'result.json');oldreg=read(parent/'registration.json')
    check('qualified-parent',old['complete'] and old['numerical_checks_passed'] and read(parent/'independent_audit.json')['passed'])
    for k in ['parameters','ligand_parameters','variants','limits','start_time','duration','samples']:check('fixed:'+k,cfg[k]==oldreg['protocol'][k])
    for path,v in read(parent/'artifact_manifest.json')['files'].items():check('parent-artifact:'+path,sha(parent/path)==v['sha256'])
    receipt=read(root/'completion.json')
    for name in ['result','registration']:check(name+'-receipt',sha(root/(name+'.json'))==receipt[name+'_sha256'])
    tasks=reg['tasks'];cache={t['key']:load(root,t['key']) for t in tasks};records={v['key']:v for v in r['cases']}
    keys={f'{arm}-{sign}-{v}' for arm in ['native_native','switched_native','native_remodeled','switched_remodeled'] for sign in ['plus','minus'] for v in cfg['variants']}
    check('exact-task-set',len(tasks)==32 and set(cache)==set(records)==keys)
    check('exact-case-files',{v.stem for v in (root/'cases').glob('*.npz')}==keys)
    outcomes={(v['arm'],v['sign'],v['variant']):v for v in r['outcomes']}
    for t in tasks:
        key=t['key'];d=cache[key];y=d['state'];target_key=f"{'withdrawn' if t['arm'].startswith('switched_') else 'native'}-{t['sign']}-{t['variant']}";background_key=f"{'withdrawn' if t['arm'].endswith('_remodeled') else 'native'}-{t['sign']}-{t['variant']}"
        check(key+':mapping',t['target_donor']==target_key and t['background_donor']==background_key and t['reused']==(target_key==background_key))
        a=load(parent,target_key);b=load(parent,background_key);ids=(np.array(cfg['targets_plus'])+(cfg['minus_rotation'] if t['sign']=='minus' else 0))%n
        check(key+':source-structure',all(np.array_equal(a[k],b[k]) for k in ['capacities','conductances','family','targets']) and np.array_equal(ids,b['targets']))
        check(key+':source-clock',a['times'][0]==b['times'][0]==280.)
        expected=b['state'][0].copy();expected[:4*n].reshape(n,4)[ids]=a['state'][0,:4*n].reshape(n,4)[ids];c=b['capacities'];Fmax=max(maximum,float(np.max(expected[4*n:5*n]/c)));bounds=np.r_[np.tile(B,n),c*Fmax];size=5*n
        check(key+':hash',sha(root/'cases'/f'{key}.npz')==records[key]['sha256'])
        meta=read(root/'cases'/f'{key}.json');check(key+':receipt',meta==records[key])
        check(key+':metadata',all(records[key].get(k)==v for k,v in t.items()) and records[key]['solver']==cfg['variants'][t['variant']])
        path=root/'cases'/f'{key}.npz'
        if t['reused']:
            check(key+':reused-reference',path.is_symlink() and path.resolve()==(parent/'cases'/f'{background_key}.npz').resolve() and records[key]['source_path']==str(path.resolve()))
            check(key+':reused-receipt',not records[key]['integration_performed'] and records[key]['seconds']==0 and records[key]['source_record_sha256']==sha(parent/'cases'/f'{background_key}.json'))
        else:check(key+':new-hybrid',not path.is_symlink() and records[key]['integration_performed'])
        check(key+':finite',all(np.isfinite(v).all() for v in d.values()))
        gate(key+':initial',float(not all(np.array_equal(expected,z) for z in [d['initial'],y[0],d['internal_state'][0]])),0.)
        structure=dict(capacities=c,conductances=b['conductances'],family=b['family'],targets=ids)
        gate(key+':structure',float(not all(np.array_equal(v,d[k]) for k,v in structure.items())),0.)
        x=y[:,:4*n].reshape(-1,n,4);othercells=np.setdiff1d(np.arange(n),ids)
        gate(key+':target-copy',np.max(abs(x[0,ids]-a['state'][0,:4*n].reshape(n,4)[ids])),0.)
        gate(key+':background-copy',max(float(np.max(abs(x[0,othercells]-b['state'][0,:4*n].reshape(n,4)[othercells]))),float(np.max(abs(y[0,4*n:]-b['state'][0,4*n:])))),0.)
        gate(key+':observation-grid',float(not np.array_equal(d['times'],np.linspace(280,370,361))),0.)
        gate(key+':internal-interval',max(abs(d['internal_times'][0]-280),abs(d['internal_times'][-1]-370)),0.)
        gate(key+':internal-order',float(not np.all(np.diff(d['internal_times'])>0)),0.)
        gate(key+':max-step',max(0.,float(np.diff(d['internal_times']).max()-.25-1e-12)),0.)
        for label,z in [('internal',d['internal_state']),('sampled',y)]:
            gate(key+':box-'+label,max(0.,float(np.max(-z[:,:size]/bounds)),float(np.max(z[:,:size]/bounds-1))),L['physical_box'])
            origin=cfg['parent_families']*cfg['initial_ligand_concentration'];Q=z[:,4*n:5*n].sum(1);P,D=z[:,-2],z[:,-1]
            gate(key+':budget-'+label,np.max(abs(Q-origin-P+D)/np.maximum.reduce([np.full(len(z),origin),abs(P),abs(D)])),L['budget'])
        F=y[:,4*n:5*n]/c;u=F/(p['Kd']+F)
        gate(key+':natural-input',np.max(abs(u-d['input_occupancy'])),0.)
        gate(key+':occupancy-box',max(0.,float(-u.min()),float(u.max()-1)),0.)
        if t['variant']!=cfg['primary_variant']:
            other=cache[f"{t['arm']}-{t['sign']}-{cfg['primary_variant']}"]['state'][:,:size]
            gate(key+':path',np.max(abs(y[:,:size]-other)/bounds),L['normalized_path'])
            eligible=(y[:,:size]>L['log_floor']*bounds)&(other>L['log_floor']*bounds)
            gate(key+':positive-log',np.max(abs(np.log(y[:,:size][eligible])-np.log(other[eligible])),initial=0.),L['positive_log_path'])
        if t['reused']:gate(key+':unchanged-control',float(not all(np.array_equal(d[k],b[k]) for k in ['times','state','internal_times','internal_state','input_occupancy'])),0.)
        else:gate(key+':source-vectors',float(not(np.array_equal(d['target_source_initial'],a['state'][0]) and np.array_equal(d['background_source_initial'],b['state'][0]))),0.)
        if t['sign']=='plus':
            other=cache[f"{t['arm']}-minus-{t['variant']}"]
            def fields(z):return np.concatenate([z[:,:4*n].reshape(-1,n,4),(z[:,4*n:5*n]/c)[...,None]],2)
            gate(key+':rotation',np.max(abs(np.roll(fields(y),cfg['minus_rotation'],1)-fields(other['state']))/np.r_[B,Fmax]),L['rotation'])
        rx=cache[t['native']]['state'][:,:4*n].reshape(-1,n,4);late=d['times']>=350;actual=outcomes[(t['arm'],t['sign'],t['variant'])]
        for site,opp in zip(ids,ids[::-1]):
            retained=readout(x[:,site],rx[:,site],rx[:,opp],late);returned=readout(x[:,site],rx[:,opp],rx[:,site],late)
            label='original_profile' if returned['qualified_switch'] else 'reversed_profile' if retained['qualified_switch'] else 'mixed_or_unresolved'
            check(key+f':exclusive-{site}',not(retained['qualified_switch'] and returned['qualified_switch']))
            separation=np.sqrt(np.mean(((rx[:,site]-rx[:,opp])/B)**2,1));gate(key+f':reference-separation-{site}',max(0.,L['reference_separation']-separation.min()),0.)
            expectedrow=dict(site=int(site),opposite_site=int(opp),classification=label,retention=retained,return_to_original=returned,
                final_start_state_distance=np.sqrt(np.mean(((x[-1,site]-x[0,site])/B)**2)),final_actual_signal=F[-1,site])
            row=next(v for v in actual['cells'] if v['site']==site)
            for name,value in expectedrow.items():check(key+f':cell-{site}-'+name,same(row[name],value))
            primary=outcomes[(t['arm'],t['sign'],cfg['primary_variant'])]['cells'][int(np.flatnonzero(ids==site)[0])]
            check(key+f':primary-class-{site}',label==primary['classification']);classifications.append(dict(arm=t['arm'],sign=t['sign'],variant=t['variant'],site=int(site),classification=label))
    pairs=[('target_at_native_background','switched_native','native_native'),('target_at_remodeled_background','switched_remodeled','native_remodeled'),('background_with_native_target','native_remodeled','native_native'),('background_with_switched_target','switched_remodeled','switched_native')]
    contrasts={(v['name'],v['sign'],v['variant']):v for v in r['contrasts']};check('contrast-count',len(r['contrasts'])==len(contrasts)==32)
    for sign in cfg['signs']:
        for variant in cfg['variants']:
            ref=cache[f'native_native-{sign}-{variant}'];late=ref['times']>=350
            for name,arm_a,arm_b in pairs:
                a=cache[f'{arm_a}-{sign}-{variant}']['state'][:,:4*n].reshape(-1,n,4);b=cache[f'{arm_b}-{sign}-{variant}']['state'][:,:4*n].reshape(-1,n,4);actual=contrasts[(name,sign,variant)]
                check(name+sign+variant+':pair',actual['arm_a']==arm_a and actual['arm_b']==arm_b)
                for site in ref['targets']:
                    distance=np.sqrt(np.mean(((a[:,site]-b[:,site])/B)**2,1));expectedrow=dict(site=int(site),final_distance=float(distance[-1]),late_minimum_distance=float(distance[late].min()),late_maximum_distance=float(distance[late].max()),persistently_resolved=bool(np.all(distance[late]>L['profile_margin'])))
                    row=next(v for v in actual['cells'] if v['site']==site);check(name+sign+variant+f':site-{site}',same(row,expectedrow))
                    primary=next(v for v in contrasts[(name,sign,cfg['primary_variant'])]['cells'] if v['site']==site)
                    check(name+sign+variant+f':resolved-agreement-{site}',row['persistently_resolved']==primary['persistently_resolved'])
    check('all-gates',set(gates)=={v['name'] for v in r['checks']})
    for v in r['checks']:
        check(v['name']+':value',np.isclose(gates[v['name']],v['value'],rtol=1e-10,atol=2e-14));check(v['name']+':pass',v['passed']==bool(gates[v['name']]<=v['limit']))
    check('bounded-execution',r['integrations']==16 and r['reused_trajectories']==16 and r['evaluated_trajectories']==32 and r['new_prefix_integrations']==r['root_calls']==r['fits']==r['new_developmental_histories']==0 and not r['imposed_inputs'])
    check('reported-numerics',r['complete'] and r['numerical_checks_passed']==all(v['passed'] for v in r['checks']) and r['failed_checks']==[v for v in r['checks'] if not v['passed']])
    report=dict(passed=all(v['passed'] for v in checks),numerically_qualified=r['numerical_checks_passed'],check_count=len(checks),checks=checks,failed=[v for v in checks if not v['passed']],reconstructed_numerical_checks=len(gates),classifications=classifications,additional_integrations=0,auditor_sha256=sha(__file__),result_sha256=sha(root/'result.json'))
    with (root/'independent_audit.json').open('x') as f:json.dump(report,f,indent=2);f.write('\n')
    print(json.dumps({k:v for k,v in report.items() if k not in ['checks','classifications']},indent=2));return report

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root',type=Path);audit(parser.parse_args().root)
