"""Independent size-study saved-array audit; no model imports or new solves.

Adapted explicitly from random_formation_audit; prior auditor stays unchanged.
"""
import argparse,hashlib,json,math
from pathlib import Path
import numpy as np


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def audit_size(root):
    root=Path(root);read=lambda p:json.loads(Path(p).read_text());reg=read(root/'registration.json');c=reg['protocol'];r=read(root/'result.json');n=c['cells'];L=c['limits'];p=c['parameters'];lp=c['ligand_parameters'];checks=[];gates={}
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
        f=fields(data['state'],context);gn=f[...,:2]/B[:2];ranges=np.ptp(gn,1);center=gn-gn.mean(1,keepdims=True);cov=np.mean(center[...,0]*center[...,1],1);late=data['times']>=80;at=int(np.flatnonzero(data['times']==10)[0]);codes=band(gn);counts=np.stack([(codes==i).sum(1) for i in range(4)],1)
        return dict(formed=bool(np.all((ranges[late]>.001).all(1)&(cov[late]<0))),resolved_at_withdrawal=bool(np.all(ranges[at]>.001) and cov[at]<0),
            final_ranges=ranges[-1],late_minimum_ranges=ranges[late].min(0),late_maximum_covariance=float(cov[late].max()),final_GNRE=f[-1,:,:4],final_ligand=f[-1,:,-1],final_band_codes=codes[-1],final_band_counts=counts[-1],late_minimum_band_counts=counts[late].min(0),late_maximum_band_counts=counts[late].max(0),late_band_stable_cells=np.all(codes[late]==codes[-1],axis=0))
    repo=Path(next(path for path in reg['sources_sha256'] if path.endswith('/embryo/formation_assay.py'))).parents[1]
    for i,(path,pin) in enumerate(reg['sources_sha256'].items()):
        check('live:'+path,sha(path)==pin);check('archive:'+path,sha(root/'source'/f'{i:02d}-{Path(path).name}')==pin)
    for path,pin in c['parent_pins'].items():check('parent:'+path,sha(Path(path) if Path(path).is_absolute() else repo/path)==pin)
    old=read(repo/'docs/regulatory_ligand_pulse_protocol.json')
    for k in ['parameters','ligand_parameters','initial_cell','initial_ligand_concentration','edge_conductance','limits']:check('fixed:'+k,c[k]==old[k])
    check('prospective-design',c['version']=='formation-cell-number-v1' and c['cells'] in [8,16,32] and c['seeds']==list(range(11001,11013)) and c['amplitudes']==[.03,.1] and c['epsilon']==0.)
    check('fixed-methods',c['variants']==dict(BDF=dict(method='BDF',rtol=1e-11,atol=1e-14),Radau=dict(method='Radau',rtol=1e-12,atol=1e-14)))
    draws={v['seed']:v for v in c['draws']}
    for seed,v in draws.items():
        raw=np.random.Generator(np.random.PCG64(seed)).standard_normal(n)
        check(f'draw-{seed}',np.array_equal(raw,v['raw']) and np.array_equal(raw-raw.mean(),v['centered']))
    receipt=read(root/'completion.json')
    for name in ['result','registration']:check(name+'-receipt',sha(root/(name+'.json'))==receipt[name+'_sha256'])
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
        gate(key+':initial',float(not all(np.array_equal(y0,x) for x in [a['initial'],a['state'][0],a['internal_state'][0]])),0.)
        gate(key+':fork',float(not all(np.array_equal(a['state'][-1],x) for x in [b['initial'],b['state'][0],b['internal_state'][0]])),0.)
        gate(key+':switch',max(abs(a['internal_times'][-1]-10),abs(b['internal_times'][0]-10)),0.)
        gate(key+':grid',float(not np.array_equal(d['times'],np.linspace(0,100,401))),0.)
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
        if t['variant']!=c['primary_variant']:
            primary_key=key.replace('-'+t['variant']+'-','-'+c['primary_variant']+'-');other=cache[primary_key]['state'][:,:size]
            gate(key+':path',np.max(abs(d['state'][:,:size]-other)/bounds),L['normalized_path'])
            eligible=(d['state'][:,:size]>L['log_floor']*bounds)&(other>L['log_floor']*bounds)
            gate(key+':positive-log',np.max(abs(np.log(d['state'][:,:size][eligible])-np.log(other[eligible])),initial=0.),L['positive_log_path'])
        f=fields(d['state'],context)
        if t['seed'] is None:
            gate(key+':uniformity',np.max(np.ptp(f/np.r_[B,Fmax],axis=1)),L['uniformity'])
            gate(key+':common-reference',np.max(abs(f-fields(cache[other_key]['state'],other_context))/np.r_[B,Fmax]),L['uniform_reference'])
        outcome=measure(d,context);o=dict(key=key,context=context,variant=t['variant'],sigma=t['sigma'],seed=t['seed'],**outcome,weights=w,realized_gain_sd=float(w.std()),minimum_gain=float(w.min()),maximum_gain=float(w.max()));observations[key]=o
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
    check('fixed-budget',r['segment_integrations']==200 and r['represented_trajectories']==100 and r['root_calls']==r['fits']==r['new_developmental_histories']==0 and not r['experimental_comparison_performed'] and not r['late_outcomes_opened'] and not r['reserved_reporter_outcomes_opened'])
    check('reported-status',r['complete'] and r['numerical_checks_passed']==all(v['passed'] for v in r['checks']) and r['failed_checks']==[v for v in r['checks'] if not v['passed']])
    report=dict(passed=all(v['passed'] for v in checks),numerically_qualified=r['numerical_checks_passed'],check_count=len(checks),checks=checks,failed=[v for v in checks if not v['passed']],reconstructed_numerical_checks=len(gates),additional_integrations=0,auditor_sha256=sha(__file__),result_sha256=sha(root/'result.json'))
    with (root/'independent_audit.json').open('x') as f:json.dump(report,f,indent=2);f.write('\n')
    print(json.dumps({k:v for k,v in report.items() if k!='checks'},indent=2));return report

def audit(root):
    root=Path(root);read=lambda p:json.loads(Path(p).read_text());reg=read(root/'registration.json');spec=reg['protocol'];r=read(root/'result.json');checks=[]
    def check(name,ok):checks.append(dict(name=name,passed=bool(ok)))
    check('registered-design',spec['cell_counts']==[8,16,32] and spec['amplitudes']==[.03,.1] and spec['seeds']==list(range(11001,11013)))
    for i,(path,pin) in enumerate(reg['sources_sha256'].items()):
        check('live:'+path,sha(path)==pin);check('archive:'+path,sha(root/'source'/f'{i:02d}-{Path(path).name}')==pin)
    for path,pin in spec['parent_pins'].items():check('parent:'+path,sha(path)==pin)
    receipt=read(root/'completion.json')
    for name in ['result','registration']:check(name+'-receipt',sha(root/(name+'.json'))==receipt[name+'_sha256'])
    children={};audits={};parent=Path(spec['parent_root']);old=read(parent/'result.json');oldcases={v['key']:v for v in old['cases']}
    for n in [8,16,32]:
        sub=root/f'n{n}';children[n]=read(sub/'result.json');creg=read(sub/'registration.json');audits[n]=audit_size(sub)
        check(f'n{n}:audit',audits[n]['passed']);check(f'n{n}:result-pin',sha(sub/'result.json')==r['children'][str(n)]['result_sha256'])
        check(f'n{n}:configuration',creg['protocol']==reg['configurations'][str(n)])
        check(f'n{n}:registration-pin',sha(sub/'registration.json')==r['children'][str(n)]['registration_sha256'])
        for record in children[n]['cases']:
            for ext in ['.json','.npz']:
                path=sub/'cases'/(record['key']+ext)
                if n==16:
                    expected=(parent/'cases'/(record['key']+ext)).resolve()
                    check(f'n16:{record["key"]}:{ext}:reuse',path.is_symlink() and path.resolve()==expected and record==oldcases[record['key']])
                else:check(f'n{n}:{record["key"]}:{ext}:new',not path.is_symlink())
        check(f'n{n}:new-count',children[n]['new_segment_integrations']==(0 if n==16 else 200) and children[n]['reused_segments']==(200 if n==16 else 0))
    for seed in spec['seeds']:
        raw=np.random.Generator(np.random.PCG64(seed)).standard_normal(32)
        for n in [8,16,32]:
            draw=next(d for d in reg['configurations'][str(n)]['draws'] if d['seed']==seed)
            check(f'n{n}:nested-{seed}',np.array_equal(raw[:n],draw['raw']) and np.array_equal(raw[:n]-raw[:n].mean(),draw['centered']))
    rows=[dict(cells=n,**v) for n in [8,16,32] for v in children[n]['population_summary']]
    check('aggregate-population',rows==r['population_summary'])
    check('paired-count',len(r['paired_size_comparisons'])==16)
    expected_keys={(n,v,a,context) for n in [8,32] for v in ['BDF','Radau'] for a in [.03,.1] for context in ['local','well_mixed']}
    check('paired-key-set',{(v['cells'],v['variant'],v['sigma'],v['context']) for v in r['paired_size_comparisons']}==expected_keys)
    for row in r['paired_size_comparisons']:
        n,variant,sigma,context=row['cells'],row['variant'],row['sigma'],row['context'];pairs=[]
        for seed in spec['seeds']:
            chosen=[next(o for o in children[k]['outcomes'] if (o['variant'],o['sigma'],o['context'],o['seed'])==(variant,sigma,context,seed)) for k in [n,16]]
            a,b=chosen;diff=np.array(a['final_band_counts'])/n-np.array(b['final_band_counts'])/16
            pairs.append(dict(seed=seed,formed_size=a['formed'],formed_n16=b['formed'],formation_difference=int(a['formed'])-int(b['formed']),band_fraction_difference=diff.tolist()))
        check(f'paired-{n}-{variant}-{sigma}-{context}:raw',row['reference_cells']==16 and row['seed_pairs']==pairs)
        check(f'paired-{n}-{variant}-{sigma}-{context}:summary',row['size_only']==sum(v['formed_size'] and not v['formed_n16'] for v in pairs) and row['n16_only']==sum(v['formed_n16'] and not v['formed_size'] for v in pairs) and row['mean_formation_difference']==float(np.mean([v['formation_difference'] for v in pairs])) and np.array_equal(row['mean_band_fraction_difference'],np.mean([v['band_fraction_difference'] for v in pairs],axis=0)))
    check('fixed-budget',r['evaluated_segments']==600 and r['new_segment_integrations']==400 and r['reused_segments']==200 and r['represented_trajectories']==300 and r['root_calls']==r['fits']==r['new_developmental_histories']==0 and not r['experimental_comparison_performed'])
    failed=[dict(cells=n,**v) for n in [8,16,32] for v in children[n]['failed_checks']]
    check('reported-status',r['complete'] and r['failed_checks']==failed and r['numerical_checks_passed']==all(children[n]['numerical_checks_passed'] for n in [8,16,32]))
    check('gate-count',r['numerical_gate_count']==sum(len(children[n]['checks']) for n in [8,16,32]))
    report=dict(passed=all(v['passed'] for v in checks),numerically_qualified=r['numerical_checks_passed'],checks=checks,failed=[v for v in checks if not v['passed']],check_count=len(checks)+sum(v['check_count'] for v in audits.values()),aggregate_check_count=len(checks),child_check_counts={str(n):a['check_count'] for n,a in audits.items()},additional_integrations=0,auditor_sha256=sha(__file__),result_sha256=sha(root/'result.json'))
    with (root/'independent_audit.json').open('x') as f:json.dump(report,f,indent=2);f.write('\n')
    print(json.dumps({k:v for k,v in report.items() if k!='checks'},indent=2));return report

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);audit(p.parse_args().root)
