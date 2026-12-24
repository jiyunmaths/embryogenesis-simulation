"""Corrected saved-array timing audit; preserve the original shadowing failure.

Only preparation loading and the report destination differ from the pinned
reader. All numeric gates, observations and comparisons remain unchanged.
"""
import argparse,hashlib,json,math
from pathlib import Path
import numpy as np


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def preparation_state(path):
    with np.load(path,allow_pickle=False) as prepared:return prepared['state'][-1].copy()


def audit_branch(study,timing,destination=None):
    study=Path(study);root=study/timing;read=lambda p:json.loads(Path(p).read_text());reg=read(study/'registration.json');c=reg['configurations'][timing];r=read(root/'result.json');offset=reg['protocol']['start_times'][timing];n=c['cells'];L=c['limits'];p=c['parameters'];lp=c['ligand_parameters'];checks=[];gates={}
    def check(name,ok):checks.append(dict(name=name,passed=bool(ok)))
    def gate(name,value,limit):gates[name]=float(value);check(name,np.isfinite(value) and value<=limit)
    def load(key):
        with np.load(root/'cases'/f'{key}.npz',allow_pickle=False) as d:return {k:d[k] for k in d.files}
    def same(a,b):
        if isinstance(b,dict):return set(a)==set(b) and all(same(a[k],v) for k,v in b.items())
        if b is None or isinstance(b,(str,bool,int)):return a==b
        return bool(np.allclose(a,b,rtol=1e-9,atol=3e-14))
    def fields(y,context):
        cells=y[:,:4*n].reshape(-1,n,4);F=y[:,4*n:5*n] if context=='local' else np.broadcast_to(y[:,4*n,None],(len(y),n))
        return np.concatenate([cells,F[...,None]],2)
    B=np.array([(p['vsg1']+p['vsg2'])/p['kdg'],(p['vsn1']+p['vsn2'])/p['kdn'],(p['vsfr1']+p['vsfr2'])/p['kdfr'],1.])
    Fmax=max(c['initial_ligand_concentration'],(lp['basal']+lp['vsf']*B[1]**lp['z']/(lp['Kaf']**lp['z']+B[1]**lp['z']))/lp['kdf'])
    def band(gn):
        G,N=gn[...,0],gn[...,1]
        return np.select([(N>=.8)&(G<=.1),(G>=.8)&(N<=.1),(G>=.25)&(N>=.25)],[0,1,2],default=3)
    def measure(data,context):
        f=fields(data['state'],context);gn=f[...,:2]/B[:2];ranges=np.ptp(gn,1);center=gn-gn.mean(1,keepdims=True);cov=np.mean(center[...,0]*center[...,1],1);late=data['times']>=offset+80;at=int(np.flatnonzero(data['times']==offset+10)[0]);codes=band(gn);counts=np.stack([(codes==i).sum(1) for i in range(4)],1)
        return dict(formed=bool(np.all((ranges[late]>.001).all(1)&(cov[late]<0))),resolved_at_withdrawal=bool(np.all(ranges[at]>.001) and cov[at]<0),
            final_ranges=ranges[-1],late_minimum_ranges=ranges[late].min(0),late_maximum_covariance=float(cov[late].max()),final_GNRE=f[-1,:,:4],final_ligand=f[-1,:,-1],final_band_codes=codes[-1],final_band_counts=counts[-1],late_minimum_band_counts=counts[late].min(0),late_maximum_band_counts=counts[late].max(0),late_band_stable_cells=np.all(codes[late]==codes[-1],axis=0))
    repo=Path(next(path for path in reg['sources_sha256'] if path.endswith('/embryo/formation_assay.py'))).parents[1]
    old=read(repo/'docs/regulatory_ligand_pulse_protocol.json')
    for k in ['parameters','ligand_parameters','initial_cell','initial_ligand_concentration','edge_conductance','limits']:check('fixed:'+k,c[k]==old[k])
    check('prospective-design',n==16 and c['seeds']==list(range(11001,11013)) and c['amplitudes']==[.03,.1] and c['epsilon']==0.)
    expected=dict(BDF=dict(method='BDF',rtol=1e-11,atol=1e-14),Radau=dict(method='Radau',rtol=1e-12,atol=1e-14)) if timing=='early' else {v:dict(method=v,rtol=1e-13,atol=1e-16) for v in ['BDF','Radau']}
    check('fixed-methods',c['variants']==expected)
    draws={v['seed']:v for v in c['draws']}
    for seed,v in draws.items():
        raw=np.random.Generator(np.random.PCG64(seed)).standard_normal(n)
        check(f'draw-{seed}',np.array_equal(raw,v['raw']) and np.array_equal(raw-raw.mean(),v['centered']))
    records={v['key']:v for v in r['cases']};tasks=reg['tasks'];suffix=[t for t in tasks if t['stage']=='suffix'];cache={};segments={};observations={}
    expected={f"{context}-a{round(sigma*10000):04d}-s{seed if seed is not None else 'zero'}-{variant}-{stage}" for context in c['contexts'] for variant in c['variants'] for sigma,seed in [(0.,None)]+[(a,s) for a in c['amplitudes'] for s in c['seeds']] for stage in ['prefix','suffix']}
    check('task-set',len(tasks)==200 and set(records)=={t['key'] for t in tasks}==expected)
    check('exact-files',{v.stem for v in (root/'cases').glob('*.npz')}==expected)
    for t in tasks:
        key=t['key'];d=load(key);segments[key]=d
        check(key+':hash',sha(root/'cases'/f'{key}.npz')==records[key]['sha256'])
        check(key+':record',read(root/'cases'/f'{key}.json')==records[key] and all(records[key].get(k)==v for k,v in t.items()) and records[key]['solver']==c['variants'][t['variant']])
        check(key+':finite',all(np.isfinite(v).all() for v in d.values()))
        check(key+':sampled-endpoints',np.array_equal(d['state'][0],d['internal_state'][0]) and np.array_equal(d['state'][-1],d['internal_state'][-1]))
    for t in suffix:
        a,b=segments[t['parent']],segments[t['key']]
        cache[t['key']]=dict(times=np.r_[a['times'],b['times'][1:]],state=np.concatenate([a['state'],b['state'][1:]]),internal_times=np.r_[a['internal_times'],b['internal_times'][1:]],internal_state=np.concatenate([a['internal_state'],b['internal_state'][1:]]))
    reported={o['key']:o for o in r['outcomes']};check('outcome-count',len(reported)==len(r['outcomes'])==100)
    for t in suffix:
        key=t['key'];d=cache[key];a,b=segments[t['parent']],segments[key];context=t['context'];size=5*n if context=='local' else 4*n+1;bounds=np.r_[np.tile(B,n),np.full(n if context=='local' else 1,Fmax)]
        raw=np.zeros(n) if t['seed'] is None else np.array(draws[t['seed']]['raw']);z=raw-raw.mean();w=1+t['sigma']*z
        check(key+':gain-valid',np.all(w>0) and abs(w.mean()-1)<1e-14)
        y0=np.r_[np.tile(c['initial_cell'],n),np.full(n if context=='local' else 1,c['initial_ligand_concentration']),0.,0.]
        if timing=='delayed':
            prep=f"{context}-a0000-szero-{t['variant']}-suffix"
            y0=preparation_state(study/'early'/'cases'/(prep+'.npz'))
        gate(key+':initial',float(not all(np.array_equal(y0,x) for x in [a['initial'],a['state'][0],a['internal_state'][0]])),0.)
        gate(key+':fork',float(not all(np.array_equal(a['state'][-1],x) for x in [b['initial'],b['state'][0],b['internal_state'][0]])),0.)
        gate(key+':switch',max(abs(a['internal_times'][-1]-(offset+10)),abs(b['internal_times'][0]-(offset+10))),0.)
        gate(key+':grid',float(not np.array_equal(d['times'],np.linspace(offset,offset+100,401))),0.)
        gate(key+':internal-order',float(not np.all(np.diff(d['internal_times'])>0)),0.)
        gate(key+':step',max(0.,float(np.diff(d['internal_times']).max()-.25-1e-12)),0.)
        for label,y in [('internal',d['internal_state']),('sampled',d['state'])]:
            gate(key+':box-'+label,max(0.,float(np.max(-y[:,:size]/bounds)),float(np.max(y[:,:size]/bounds-1))),L['physical_box'])
            amount=y[:,4*n:5*n].sum(1) if context=='local' else n*y[:,4*n];P,D=y[:,-2],y[:,-1];origin=n*c['initial_ligand_concentration']
            gate(key+':budget-'+label,np.max(abs(amount-origin-P+D)/np.maximum.reduce([np.full(len(y),origin),abs(P),abs(D)])),L['budget'])
        for stage,y in [('prefix',a),('suffix',b)]:
            wanted=dict(weights=w,raw_draw=raw,centered_draw=z,active_weights=w if stage=='prefix' else np.ones(n))
            gate(key+':cue-'+stage,float(not all(np.array_equal(y[k],v) for k,v in wanted.items())),0.)
        other_context='well_mixed' if context=='local' else 'local';other_key=key.replace(context+'-',other_context+'-',1);other_prefix=other_key.removesuffix('-suffix')+'-prefix'
        gate(key+':paired-cue',float(not np.array_equal(w,segments[other_prefix]['weights'])),0.)
        with np.load(study/('delayed' if timing=='early' else 'early')/'cases'/(t['parent']+'.npz'),allow_pickle=False) as opposite:
            gate(key+':matched-timing-cue',float(not np.array_equal(w,opposite['weights'])),0.)
        if t['variant']!=c['primary_variant']:
            primary_key=key.replace('-'+t['variant']+'-','-'+c['primary_variant']+'-');other=cache[primary_key]['state'][:,:size]
            gate(key+':path',np.max(abs(d['state'][:,:size]-other)/bounds),L['normalized_path'])
            eligible=(d['state'][:,:size]>L['log_floor']*bounds)&(other>L['log_floor']*bounds)
            gate(key+':positive-log',np.max(abs(np.log(d['state'][:,:size][eligible])-np.log(other[eligible])),initial=0.),L['positive_log_path'])
        f=fields(d['state'],context)
        if t['seed'] is None:
            gate(key+':uniformity',np.max(np.ptp(f/np.r_[B,Fmax],axis=1)),L['uniformity'])
            gate(key+':common-reference',np.max(abs(f-fields(cache[other_key]['state'],other_context))/np.r_[B,Fmax]),L['uniform_reference'])
        outcome=measure(d,context);o=dict(timing=timing,key=key,context=context,variant=t['variant'],sigma=t['sigma'],seed=t['seed'],**outcome,weights=w,realized_gain_sd=float(w.std()),minimum_gain=float(w.min()),maximum_gain=float(w.max()));observations[key]=o
        for name,value in o.items():check(key+':reported-'+name,same(reported[key][name],value))
        if t['variant']!=c['primary_variant']:
            ref=measure(cache[primary_key],context)
            gate(key+':formation-agreement',float(outcome['formed']!=ref['formed']),0.)
            gate(key+':band-agreement',float(any(not np.array_equal(outcome[k],ref[k]) for k in ['final_band_codes','late_minimum_band_counts','late_maximum_band_counts','late_band_stable_cells'])),0.)
    summaries={(v['variant'],v['sigma'],v['context']):v for v in r['population_summary']};pairs={(v['variant'],v['sigma']):v for v in r['paired_transport']}
    check('summary-count',len(summaries)==len(r['population_summary'])==8 and len(pairs)==len(r['paired_transport'])==4)
    for variant in c['variants']:
        for sigma in c['amplitudes']:
            for context in c['contexts']:
                rows=[o for o in observations.values() if o['variant']==variant and o['sigma']==sigma and o['context']==context];N=len(rows);k=sum(o['formed'] for o in rows)
                check(f'{variant}-{sigma}-{context}:seed-set',{o['seed'] for o in rows}==set(c['seeds']) and N==12)
                z=1.959963984540054;fraction=k/N;den=1+z*z/N;center=(fraction+z*z/(2*N))/den;half=z*math.sqrt(fraction*(1-fraction)/N+z*z/(4*N*N))/den
                fractions=np.array([o['final_band_counts'] for o in rows])/n
                expectedrow=dict(variant=variant,sigma=sigma,context=context,formed_draws=k,total_draws=N,formation_rate=fraction,wilson_95=[max(0.,center-half),min(1.,center+half)],mean_final_band_fractions=fractions.mean(0),minimum_final_band_fractions=fractions.min(0),maximum_final_band_fractions=fractions.max(0))
                check(f'{variant}-{sigma}-{context}:population-summary',same(summaries[(variant,sigma,context)],expectedrow))
            matches=[]
            for seed in c['seeds']:
                local=next(o for o in observations.values() if o['variant']==variant and o['sigma']==sigma and o['seed']==seed and o['context']=='local')
                shared=next(o for o in observations.values() if o['variant']==variant and o['sigma']==sigma and o['seed']==seed and o['context']=='well_mixed')
                matches.append((local['formed'],shared['formed']))
            expectedpair=dict(variant=variant,sigma=sigma,both=sum(a and b for a,b in matches),local_only=sum(a and not b for a,b in matches),shared_only=sum(b and not a for a,b in matches),neither=sum(not a and not b for a,b in matches),local_minus_shared=float(np.mean([int(a)-int(b) for a,b in matches])))
            check(f'{variant}-{sigma}:paired-summary',same(pairs[(variant,sigma)],expectedpair))
    check('all-gates',set(gates)=={v['name'] for v in r['checks']})
    for v in r['checks']:
        check(v['name']+':value',np.isclose(gates[v['name']],v['value'],rtol=1e-9,atol=3e-14));check(v['name']+':pass',v['passed']==bool(gates[v['name']]<=v['limit']))
    check('fixed-budget',r['evaluated_segments']==200 and r['represented_trajectories']==100 and r['start_time']==offset and r['late_interval']==[offset+80,offset+100])
    check('reported-status',r['complete'] and r['numerical_checks_passed']==all(v['passed'] for v in r['checks']) and r['failed_checks']==[v for v in r['checks'] if not v['passed']])
    report=dict(passed=all(v['passed'] for v in checks),numerically_qualified=r['numerical_checks_passed'],check_count=len(checks),checks=checks,failed=[v for v in checks if not v['passed']],reconstructed_numerical_checks=len(gates),additional_integrations=0,auditor_sha256=sha(__file__),result_sha256=sha(root/'result.json'))
    target=(Path(destination)/timing) if destination is not None else root
    with (target/'independent_audit.json').open('x') as f:json.dump(report,f,indent=2);f.write('\n')
    print(json.dumps({k:v for k,v in report.items() if k!='checks'},indent=2));return report

def audit(root,destination=None):
    root=Path(root);read=lambda p:json.loads(Path(p).read_text());reg=read(root/'registration.json');spec=reg['protocol'];r=read(root/'result.json');checks=[]
    def check(name,ok):checks.append(dict(name=name,passed=bool(ok)))
    check('fixed-design',spec['version']=='cue-timing-v1' and spec['start_times']==dict(early=0.,delayed=100.) and spec['cells']==16 and spec['seeds']==list(range(11001,11013)) and spec['amplitudes']==[.03,.1] and spec['pulse_duration']==10. and spec['post_pulse_duration']==90. and spec['late_window']==20. and spec['workers']==2)
    for i,(path,pin) in enumerate(reg['sources_sha256'].items()):
        check('live:'+path,sha(path)==pin);check('archive:'+path,sha(root/'source'/f'{i:02d}-{Path(path).name}')==pin)
    for path,pin in spec['parent_pins'].items():check('parent:'+path,sha(path)==pin)
    receipt=read(root/'completion.json')
    for name in ['result','registration']:check(name+'-receipt',sha(root/(name+'.json'))==receipt[name+'_sha256'])
    delayed=json.loads(json.dumps(reg['configurations']['delayed']));delayed['variants']=reg['configurations']['early']['variants'];check('same-science-config',delayed==reg['configurations']['early'])
    parent=Path(spec['parent_root']);old=read(parent/'result.json');oldcases={v['key']:v for v in old['cases']};children={};audits={}
    for name in ['early','delayed']:
        sub=root/name;children[name]=read(sub/'result.json');audits[name]=audit_branch(root,name,destination);check(name+':audit',audits[name]['passed']);check(name+':result-pin',sha(sub/'result.json')==r['child_hashes'][name])
        for record in children[name]['cases']:
            for ext in ['.json','.npz']:
                p=sub/'cases'/(record['key']+ext)
                check(name+':'+record['key']+':'+ext+':reuse',p.is_symlink() and p.resolve()==(parent/'cases'/(record['key']+ext)).resolve() and record==oldcases[record['key']]) if name=='early' else check(name+':'+record['key']+':'+ext+':new',not p.is_symlink())
    check('aggregate-population',r['population_summary']==[dict(timing=name,**v) for name in ['early','delayed'] for v in children[name]['population_summary']])
    expected={(v,a,c) for v in ['BDF','Radau'] for a in [.03,.1] for c in ['local','well_mixed']};check('paired-key-set',len(r['paired_timing'])==8 and {(v['variant'],v['sigma'],v['context']) for v in r['paired_timing']}==expected)
    for row in r['paired_timing']:
        variant,sigma,context=row['variant'],row['sigma'],row['context'];pairs=[]
        for seed in spec['seeds']:
            early,late=[next(o for o in children[name]['outcomes'] if (o['variant'],o['sigma'],o['context'],o['seed'])==(variant,sigma,context,seed)) for name in ['early','delayed']]
            pairs.append(dict(seed=seed,early_formed=early['formed'],delayed_formed=late['formed'],formation_difference=int(late['formed'])-int(early['formed']),band_fraction_difference=((np.array(late['final_band_counts'])-np.array(early['final_band_counts']))/16).tolist()))
        check(f'{variant}-{sigma}-{context}:pairs',row['seed_pairs']==pairs)
        wanted=dict(variant=variant,sigma=sigma,context=context,seed_pairs=pairs,both=sum(v['early_formed'] and v['delayed_formed'] for v in pairs),early_only=sum(v['early_formed'] and not v['delayed_formed'] for v in pairs),delayed_only=sum(v['delayed_formed'] and not v['early_formed'] for v in pairs),neither=sum(not v['early_formed'] and not v['delayed_formed'] for v in pairs),mean_formation_difference=float(np.mean([v['formation_difference'] for v in pairs])),mean_band_fraction_difference=np.mean([v['band_fraction_difference'] for v in pairs],axis=0).tolist())
        check(f'{variant}-{sigma}-{context}:summary',row==wanted)
    failures=[dict(timing=name,**v) for name in ['early','delayed'] for v in children[name]['failed_checks']]
    check('status',r['complete'] and r['failed_checks']==failures and r['numerical_checks_passed']==all(v['numerical_checks_passed'] for v in children.values()))
    check('fixed-budget',r['new_segments']==200 and r['reused_segments']==200 and r['evaluated_segments']==400 and r['represented_trajectories']==200 and r['root_calls']==r['fits']==r['new_developmental_histories']==0 and not r['experimental_comparison_performed'])
    check('gate-count',r['numerical_gate_count']==sum(len(v['checks']) for v in children.values()))
    report=dict(passed=all(c['passed'] for c in checks),numerically_qualified=r['numerical_checks_passed'],check_count=len(checks)+sum(v['check_count'] for v in audits.values()),aggregate_checks=len(checks),child_check_counts={k:v['check_count'] for k,v in audits.items()},checks=checks,failed=[c for c in checks if not c['passed']],additional_integrations=0,auditor_sha256=sha(__file__),result_sha256=sha(root/'result.json'))
    target=Path(destination) if destination is not None else root
    with (target/'independent_audit.json').open('x') as f:json.dump(report,f,indent=2);f.write('\n')
    print(json.dumps({k:v for k,v in report.items() if k!='checks'},indent=2));return report

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);p.add_argument('--destination',type=Path);args=p.parse_args();audit(args.root,args.destination)
