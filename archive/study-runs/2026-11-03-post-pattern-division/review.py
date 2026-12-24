"""Saved-data numerical audit plus declared family-level delayed readouts."""
import importlib.util
from pathlib import Path
import numpy as np
from run import R,ROOT,BASE,HERE,write
from embryo.post_pattern_assays import retention,no_division_comparison

spec=importlib.util.spec_from_file_location('post_pattern_saved_audit',HERE/'audit.py')
A=importlib.util.module_from_spec(spec);spec.loader.exec_module(A)


def supplemental(branch):
    root=ROOT/branch;p=R.read(root/'protocol.json');c=p['config'];selected={s['address'] for s in c['selection']}
    histories={};records={};controls={};families={}
    for job in p['jobs']:
        folder=root/job['key'];h=R.read(folder/'history.json');histories[job['clock']]=h
        e=R.read(folder/'events.json');m=R.read(folder/'mechanical-events.json');result=R.read(folder/'result.json')
        new=[x for x in m if x['time']>24.]
        assert len(new)==(2 if branch=='division' else 0)
        if new:
            assert {x['parent_address'] for x in new}==selected and max(x['time'] for x in new)<=27.
            assert all(x['time']>=24.3 for x in new)
        expected={'initial','final'}
        if branch=='division':
            expected|={'active','count34'}
            if 33 in result['visited_counts']:expected.add('count33')
        assert set(result['required_probes'])==expected=={Path(x['checkpoint']).stem for x in result['probes']}
        with np.load(folder/'final.npz') as z:
            assert np.isinf(z['due']).all()
        r=retention(h,e,c['chemistry'],c['selection']);assert r==result['late_retention']
        assert len(r)==(8 if branch=='division' else 0)
        # Independently reconstruct maternal/daughter classifications and timing.
        classify=A.classifier(c['chemistry']);address={i:a for row in h for i,a in zip(row['ids'],row['addresses'])}
        for row in r:
            event=next(x for x in e if address[x['parent']]==row['parent'] and x['time']>24.)
            v=np.array(event['volumes_before']);y=np.array(event['paths']['2']['before'])[0]/np.array([v,v,c['chemistry']['eta']*v])
            for t,label in row['mother_labels'].items():assert label==classify(y,t)[event['ids_before'].index(event['parent'])]
            assert row['exclusion'] is None and row['birth_time']+row['lag']-1e-12<=row['observed_time']<row['birth_time']+row['lag']+.15+1e-12
            observed=next(x for x in h if x['time']==row['observed_time']);i=observed['addresses'].index(row['child'])
            np.testing.assert_array_equal(np.array(observed['paths']['2']['concentrations'])[0,:,i],row['concentrations'])
        records[job['clock']]=r
        controls[job['clock']]=no_division_comparison(r,R.read(BASE/f'h1203_no_division_{job["clock"]}/history.json'))
        families[job['clock']]=[]
        for parent in sorted(selected):
            for lag in (1.,3.):
                daughters=[x for x in r if x['parent']==parent and x['lag']==lag]
                if not daughters:continue
                by_threshold={}
                for t in h[-1]['profiles']:
                    label=daughters[0]['mother_labels'][t]
                    retained=sum(x.get('retained',{}).get(t) is True for x in daughters)
                    by_threshold[t]=dict(mother_label=label,retained_daughters=retained,
                        observed_daughters=sum(x['exclusion'] is None for x in daughters),
                        outcome='mother_unresolved' if label==0 else ('neither','one','both')[retained])
                families[job['clock']].append(dict(parent=parent,lag=lag,thresholds=by_threshold))
    err=0.;same=True
    for a,b in zip(histories['fine'],histories['refined']):
        common=sorted(set(a['addresses'])&set(b['addresses']))
        children=[v for v in common if any(v in (s+'0',s+'1') for s in selected)]
        if not children:continue
        ia=[a['addresses'].index(v) for v in children];ib=[b['addresses'].index(v) for v in children]
        err=max(err,R.logerr(np.array(a['paths']['2']['concentrations'])[0][:,ia],np.array(b['paths']['2']['concentrations'])[0][:,ib]))
        for t in a['profiles']:same &= [a['profiles'][t][i] for i in ia]==[b['profiles'][t][i] for i in ib]
    return dict(records=records,families=families,no_division_comparison=controls,selected_daughter_homologous_log=err,
        selected_daughter_labels_agree=bool(same),inheritance_comparison_qualified=bool(branch=='division' and err<.01 and same),
        independent_histories=[1203],new_histories=0,autonomous_identity_established=False)


def review(branch):
    extra=supplemental(branch);previous=R.write;allowed={ROOT/branch/'pairs/clock.json',ROOT/branch/'review.json'}
    def scoped(path,value):
        path=Path(path)
        if path not in allowed or path.exists():raise ValueError('Unregistered/previous audit output: '+str(path))
        if path.name=='review.json':value=dict(value,post_pattern=extra)
        write(path,value)
    R.write=scoped
    try:result=A.review(branch)
    finally:R.write=previous
    return dict(result,post_pattern=extra)
