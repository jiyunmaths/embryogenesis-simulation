"""Independent removal audit from saved arrays; no model or producer imports."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load(path):
    with np.load(path,allow_pickle=False) as archive:return {k:archive[k] for k in archive.files}


def classes(gn):
    a,b=gn[...,0],gn[...,1]
    return np.select([(b>=.8)&(a<=.1),(a>=.8)&(b<=.1),(a>=.25)&(b>=.25)],[0,1,2],default=3).astype(int)


def expected_fork(task,configuration,spec,preparations):
    n=16;seed=task['seed']
    raw=np.zeros(n) if seed is None else np.array(next(d['raw'] for d in configuration['draws'] if d['seed']==seed));centered=raw-np.mean(raw);gains=1+(0. if seed is None else .03)*centered
    p=configuration['parameters'];B=np.array([(p['vsg1']+p['vsg2'])/p['kdg'],(p['vsn1']+p['vsn2'])/p['kdn'],(p['vsfr1']+p['vsfr2'])/p['kdfr'],1.])
    if task['phase']=='prepare':
        y=np.r_[np.tile(configuration['initial_cell'],16),configuration['initial_ligand_concentration'],0.,0.];keep=np.arange(16);removed=np.array([],dtype=int);old_codes=classes(y[:64].reshape(16,4)[:,:2]/B[:2]);r=0
    elif task['phase']=='source_zero':
        original=load(Path(spec['parent_root'])/'cases'/f"well_mixed-a0000-szero-{task['variant']}-suffix.npz");y=original['state'][-1].copy();keep=np.arange(16);removed=np.array([],dtype=int);old_codes=classes(y[:64].reshape(16,4)[:,:2]/B[:2]);r=0
    else:
        y=preparations[task['prep']]['state'][-1];old_codes=classes(y[:64].reshape(16,4)[:,:2]/B[:2]);high=np.flatnonzero(old_codes==0);coactive=np.flatnonzero(old_codes==2);r=len(high)
        if len(coactive)<r:raise ValueError('Invalid unmatched removal')
        removed=high if task['arm']=='remove_N' else coactive[:r] if task['arm']=='remove_coactive' else np.array([],dtype=int)
        keep=np.array([i for i in range(16) if i not in removed],dtype=int)
    before=y.copy();y0=np.concatenate([before[:64].reshape(16,4)[keep].ravel(),before[64:]])
    weights=np.ones(len(keep)) if task.get('policy')=='withdrawn' else gains[keep].copy()
    return dict(state=y0,active_weights=weights,original_ids=keep,removed_ids=removed,removed_ligand_amount=float(len(removed)*before[64]),initial_codes=old_codes[keep],original_N_count=r,eligible=bool(r),full_weights=gains,raw_draw=raw,centered_draw=centered)


def measure(data,bounds,phase):
    n=len(data['original_ids']);y=data['state'];x=y[:,:4*n].reshape(len(y),n,4);gn=x[...,:2]/bounds[:2];labels=classes(gn);late=data['times']>=(280. if phase=='follow' else 80.);counts=np.stack([(labels==k).sum(1) for k in range(4)],1);steady=np.all(labels[late]==0,axis=0);ids=data['original_ids'];ranges=np.ptp(gn,axis=1);z=gn-np.mean(gn,axis=1)[:,None,:];cov=np.mean(z[...,0]*z[...,1],axis=1)
    basic=dict(final_GNRE=x[-1].tolist(),final_ligand=float(y[-1,4*n]),final_band_codes=labels[-1].tolist(),final_band_counts=counts[-1].tolist(),late_minimum_band_counts=np.min(counts[late],0).tolist(),late_maximum_band_counts=np.max(counts[late],0).tolist(),late_band_stable_cells=np.all(labels[late]==labels[-1],0).tolist(),stable_N_ids=ids[steady].tolist(),opposing_contrast=bool(np.all(np.all(ranges[late]>.001,1)&(cov[late]<0))))
    if phase!='follow':return basic
    old=data['initial_codes'];new=steady&(old!=0);lost=(old==0)&~steady;r=int(data['original_N_count']);number=int(steady.sum());initial_number=int(np.count_nonzero(old==0));target=n*r/16
    basic.update(new_N_ids=ids[new].tolist(),lost_N_ids=ids[lost].tolist(),new_N_count=int(new.sum()),lost_N_count=int(lost.sum()),stable_N_count=number,original_N_count=r,initial_N_count=initial_number,original_N_fraction=r/16,initial_N_fraction=initial_number/n,final_stable_N_fraction=number/n,target_N_count=target,initial_fraction_error=abs(initial_number/n-r/16),final_fraction_error=abs(number/n-r/16),nearest_count_restored=bool(r>0 and abs(number-target)<=.5+1e-12))
    return basic


def audit(root):
    root=Path(root);read=lambda p:json.loads(Path(p).read_text());reg=read(root/'registration.json');spec=reg['protocol'];cfg=reg['configuration'];r=read(root/'result.json');checks=[];gates={}
    def check(name,ok):checks.append(dict(name=name,passed=bool(ok)))
    def gate(name,value,limit):gates[name]=float(value);check(name,np.isfinite(value) and value<=limit)
    def same(actual,expected):
        if isinstance(expected,dict):return set(actual)==set(expected) and all(same(actual[k],v) for k,v in expected.items())
        if expected is None or isinstance(expected,(str,bool,int)):return actual==expected
        if isinstance(expected,(list,tuple)):return len(actual)==len(expected) and all(same(a,b) for a,b in zip(actual,expected))
        return bool(np.allclose(actual,expected,rtol=1e-10,atol=3e-14))
    check('fixed-design',spec['version']=='persistent-removal-v1' and spec['cells']==16 and spec['sigma']==.03 and spec['seeds']==list(range(11001,11013)) and spec['policies']==['retained','withdrawn'] and spec['arms']==['remove_N','remove_coactive','untouched'] and spec['prepare_interval']==[0.,100.] and spec['follow_interval']==[100.,300.] and spec['late_interval']==[280.,300.] and spec['workers']==2 and spec['max_step']==.25)
    check('fixed-methods',spec['variants']=={v:dict(method=v,rtol=1e-13,atol=1e-16) for v in ['BDF','Radau']})
    check('fixed-limits',spec['limits']==dict(normalized_path=1e-7,positive_log_path=1e-5,log_floor=1e-8,physical_box=1e-12,budget=1e-9,uniformity=1e-8))
    for i,(path,pin) in enumerate(reg['sources_sha256'].items()):check('live:'+path,sha(path)==pin);check('archive:'+path,sha(root/'source'/f'{i:02d}-{Path(path).name}')==pin)
    for path,pin in spec['parent_pins'].items():check('parent:'+path,sha(path)==pin)
    old=read(Path(spec['parent_root'])/'registration.json')['protocol']
    for k in ['parameters','ligand_parameters','initial_cell','initial_ligand_concentration','edge_conductance','draws','capacity_per_cell']:check('fixed:'+k,cfg[k]==old[k])
    for draw in cfg['draws']:
        raw=np.random.Generator(np.random.PCG64(draw['seed'])).standard_normal(16);check(f'draw-{draw["seed"]}',np.array_equal(raw,draw['raw']) and np.array_equal(raw-raw.mean(),draw['centered']))
    receipt=read(root/'completion.json')
    for name in ['result','registration']:check(name+'-receipt',sha(root/(name+'.json'))==receipt[name+'_sha256'])
    planned=reg['tasks'];alltasks=planned['prepare']+planned['source_zero']+planned['follow'];records={v['key']:v for v in r['cases']}
    expected={f'prep-s{s}-{v}' for s in spec['seeds'] for v in spec['variants']}|{f'prep-zero-{v}' for v in spec['variants']}|{f'follow-s{s}-{v}-{p}-{a}' for s in spec['seeds'] for v in spec['variants'] for p in spec['policies'] for a in spec['arms']}|{f'follow-zero-{v}' for v in spec['variants']}
    check('task-set',len(alltasks)==172 and len(planned['prepare'])==24 and len(planned['source_zero'])==2 and len(planned['follow'])==146 and {t['key'] for t in alltasks}==set(records)==expected)
    check('exact-files',{p.stem for p in (root/'cases').glob('*.npz')}==expected)
    preps={t['key']:load(root/'cases'/(t['key']+'.npz')) for t in planned['prepare']+planned['source_zero']};measured_prep={};measured_follow={};p=cfg['parameters'];lp=cfg['ligand_parameters'];B=np.array([(p['vsg1']+p['vsg2'])/p['kdg'],(p['vsn1']+p['vsn2'])/p['kdn'],(p['vsfr1']+p['vsfr2'])/p['kdfr'],1.]);Fmax=max(cfg['initial_ligand_concentration'],(lp['basal']+lp['vsf']*B[1]**lp['z']/(lp['Kaf']**lp['z']+B[1]**lp['z']))/lp['kdf']);L=spec['limits']
    for task in alltasks:
        key=task['key'];data=preps[key] if task['phase']!='follow' else load(root/'cases'/(key+'.npz'));fork=expected_fork(task,cfg,spec,preps);y0=fork.pop('state');n=len(fork['original_ids']);bounds=np.r_[np.tile(B,n),Fmax];size=len(bounds)
        check(key+':hash',sha(root/'cases'/(key+'.npz'))==records[key]['sha256']);check(key+':record',read(root/'cases'/(key+'.json'))==records[key] and all(records[key][k]==v for k,v in task.items()) and records[key]['solver']==(None if task['phase']=='source_zero' else spec['variants'][task['variant']]) and records[key]['n_survivors']==n and records[key]['removed_count']==len(fork['removed_ids']))
        check(key+':finite',all(np.isfinite(x).all() for x in data.values()))
        gate(key+':initial',float(not all(np.array_equal(y0,z) for z in [data['initial'],data['state'][0],data['internal_state'][0]])),0.)
        for name,wanted in fork.items():gate(key+':metadata-'+name,float(not np.array_equal(data[name],wanted)),0.)
        grid=np.array([100.]) if task['phase']=='source_zero' else np.linspace(0.,100.,401) if task['phase']=='prepare' else np.linspace(100.,300.,801)
        gate(key+':grid',float(not np.array_equal(data['times'],grid)),0.);gate(key+':endpoints',float(not np.array_equal(data['state'][-1],data['internal_state'][-1])),0.)
        gate(key+':internal-order',float(not np.all(np.diff(data['internal_times'])>0)),0.);gate(key+':step',max(0.,float(np.diff(data['internal_times']).max(initial=0.)-.25-1e-12)),0.)
        for label,values in [('internal',data['internal_state']),('sampled',data['state'])]:
            gate(key+':box-'+label,max(0.,float(np.max(-values[:,:size]/bounds)),float(np.max(values[:,:size]/bounds-1))),L['physical_box'])
            origin=16*cfg['initial_ligand_concentration'];P,D=values[:,-2],values[:,-1];removed=float(data['removed_ligand_amount']);den=np.max(np.stack([np.full(len(values),origin),abs(P),abs(D),np.full(len(values),removed)]),axis=0)
            gate(key+':budget-'+label,np.max(abs(n*values[:,4*n]-origin-P+D+removed)/den),L['budget'])
        outcome=measure(data,B,task['phase'])
        if task['seed'] is None:gate(key+':uniformity',np.max(np.ptp(data['state'][:,:4*n].reshape(-1,n,4)/B,axis=1)),L['uniformity'])
        if task['variant']=='Radau':
            other=load(root/'cases'/(key.replace('-Radau','-BDF')+'.npz'));same_ids=np.array_equal(data['original_ids'],other['original_ids']);gate(key+':method-map',float(not same_ids),0.)
            if same_ids:
                a,b=data['state'][:,:size],other['state'][:,:size];gate(key+':path',np.max(abs(a-b)/bounds),L['normalized_path']);valid=(a>L['log_floor']*bounds)&(b>L['log_floor']*bounds);gate(key+':positive-log',np.max(abs(np.log(a[valid])-np.log(b[valid])),initial=0.),L['positive_log_path'])
            if task['phase']=='follow' and same_ids:
                ref=measure(other,B,'follow');keys=['final_band_codes','late_minimum_band_counts','late_maximum_band_counts','late_band_stable_cells','new_N_ids','lost_N_ids','stable_N_ids','nearest_count_restored','opposing_contrast'];gate(key+':outcome-agreement',float(any(outcome[k]!=ref[k] for k in keys)),0.)
        entry=dict(task,**outcome,original_ids=data['original_ids'].tolist(),removed_ids=data['removed_ids'].tolist(),active_weights=data['active_weights'].tolist(),full_weights=data['full_weights'].tolist(),removed_ligand_amount=float(data['removed_ligand_amount']))
        if task['phase']=='follow':entry['replacement_ratio']=outcome['new_N_count']/outcome['original_N_count'] if task['arm']=='remove_N' and outcome['original_N_count']>0 else None;measured_follow[key]=entry
        else:measured_prep[key]=entry
    for row in measured_follow.values():
        reference=next(o for o in measured_follow.values() if (o['seed'],o['variant'],o['policy'],o['arm'])==(row['seed'],row['variant'],row['policy'],'untouched'));matched=sorted(set(reference['new_N_ids'])&set(row['original_ids']));row['untouched_new_N_on_same_survivors']=matched;row['excess_new_N_count']=row['new_N_count']-len(matched)
    for field,measured in [('preparations',measured_prep),('outcomes',measured_follow)]:
        reported={v['key']:v for v in r[field]};check(field+'-set',set(reported)==set(measured) and len(reported)==len(r[field]))
        for key,row in measured.items():
            for name,value in row.items():check(key+':reported-'+name,same(reported[key][name],value))
    check('all-gates',set(gates)=={v['name'] for v in r['checks']})
    for v in r['checks']:check(v['name']+':value',np.isclose(v['value'],gates[v['name']],rtol=1e-9,atol=3e-14));check(v['name']+':pass',v['passed']==bool(gates[v['name']]<=v['limit']))
    groups=[];pairs=[]
    for variant in spec['variants']:
        for policy in spec['policies']:
            for arm in spec['arms']:
                chosen=[o for o in measured_follow.values() if o['seed'] is not None and (o['variant'],o['policy'],o['arm'])==(variant,policy,arm)];ratios=[o['replacement_ratio'] for o in chosen if o['replacement_ratio'] is not None]
                check(f'{variant}-{policy}-{arm}:seed-set',len(chosen)==12 and {o['seed'] for o in chosen}==set(spec['seeds']))
                groups.append(dict(variant=variant,policy=policy,arm=arm,preparations=len(chosen),eligible_preparations=sum(o['original_N_count']>0 for o in chosen),any_new_N=sum(o['new_N_count']>0 for o in chosen),positive_excess_conversion=sum(o['excess_new_N_count']>0 for o in chosen),nearest_count_restored=sum(o['nearest_count_restored'] for o in chosen),mean_new_N=float(np.mean([o['new_N_count'] for o in chosen])),mean_excess_new_N=float(np.mean([o['excess_new_N_count'] for o in chosen])),mean_replacement_ratio=float(np.mean(ratios)) if ratios else None,mean_final_fraction_error=float(np.mean([o['final_fraction_error'] for o in chosen]))))
        for arm in spec['arms']:
            local=[]
            for seed in spec['seeds']:
                a,b=[next(o for o in measured_follow.values() if (o['variant'],o['policy'],o['arm'],o['seed'])==(variant,policy,arm,seed)) for policy in spec['policies']]
                local.append(dict(seed=seed,new_N_difference=a['new_N_count']-b['new_N_count'],excess_conversion_difference=a['excess_new_N_count']-b['excess_new_N_count'],fraction_error_difference=a['final_fraction_error']-b['final_fraction_error']))
            pairs.append(dict(variant=variant,arm=arm,seed_pairs=local,mean_new_N_difference=float(np.mean([v['new_N_difference'] for v in local])),mean_excess_conversion_difference=float(np.mean([v['excess_conversion_difference'] for v in local]))))
    check('group-summary',same(r['group_summary'],groups));check('paired-policy',same(r['paired_policy'],pairs))
    prep_checks=read(root/'preparation_checks.json');check('preparation-gate',prep_checks['passed'] and all(c['passed'] for c in prep_checks['checks']))
    for seed in spec['seeds']:
        a,b=[measured_prep[f'prep-s{seed}-{v}']['final_band_codes'] for v in ['BDF','Radau']];check(f'seed-{seed}:preparation-map-agreement',a==b)
    check('reported-status',r['complete'] and r['numerical_checks_passed']==all(v['passed'] for v in r['checks']) and r['failed_checks']==[v for v in r['checks'] if not v['passed']])
    check('fixed-budget',r['new_integrations']==170 and r['reused_zero_endpoints']==2 and r['represented_preparations']==26 and r['represented_followups']==146 and r['root_calls']==r['fits']==r['new_developmental_histories']==0)
    result=dict(passed=all(c['passed'] for c in checks),check_count=len(checks),checks=checks,failed=[c for c in checks if not c['passed']],reconstructed_numerical_checks=len(gates),additional_integrations=0,auditor_sha256=sha(__file__),result_sha256=sha(root/'result.json'))
    with (root/'independent_audit.json').open('x') as f:json.dump(result,f,indent=2);f.write('\n')
    print(json.dumps({k:v for k,v in result.items() if k!='checks'},indent=2));return result

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);audit(p.parse_args().root)
