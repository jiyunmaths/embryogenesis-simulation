"""Unchanged numerical audit, plus registered cleavage/formation timing."""
import importlib.util
from pathlib import Path
import json
import numpy as np
from run import R,ROOT,BASE,HERE,ORIGIN,ENTRY,ADDRESSES,HISTORY,write
from embryo.formation_division_assays import pair_overlap
from embryo.proliferation_assays import whole_generation_overlap as formation_overlap
from embryo.post_pattern_assays import retention,no_division_comparison

spec=importlib.util.spec_from_file_location('formation_saved_audit',HERE/'audit.py')
A=importlib.util.module_from_spec(spec);spec.loader.exec_module(A)


def supplemental(branch):
    root=ROOT/branch;p=R.read(root/'protocol.json');c=p['config'];selection=c['selection']
    selected={r['address'] for r in selection};overlaps={};records={};controls={};histories={}
    source=R.read(ROOT/'source-validation.json');assert source['passed'];R.verify(source)
    original=R.read(BASE/'original-reproduction.json');assert original['passed']
    assert [x['address'] for x in selection]==ADDRESSES
    for clock in ('fine','refined'):
        entry=R.read(ENTRY/clock/'history.json')[-1]
        assert entry['time']==ORIGIN and sorted(entry['addresses'])==ADDRESSES
        assert all(all(x==0 for x in labels) for labels in entry['profiles'].values())
    for job in p['jobs']:
        clock=job['clock'];folder=root/job['key'];h=R.read(folder/'history.json');histories[clock]=h
        e=R.read(folder/'events.json');m=R.read(folder/'mechanical-events.json');result=R.read(folder/'result.json')
        new=[x for x in m if x['time']>ORIGIN]
        assert len(new)==(32 if branch=='division' else 0)
        if new:
            assert {x['parent_address'] for x in new}==selected
            assert all(c['due'][x['parent_address']]<=x['time']<=c['cleavage_deadline'] for x in new)
        expected={'initial','final'}
        if branch=='division':expected|={'active-early','active-mid','active-late','count40','count48','count56','count64'}
        assert set(result['required_probes'])==expected=={Path(x['checkpoint']).stem for x in result['probes']}
        for name in ('active-early','active-mid','active-late'):
            if branch!='division':continue
            with np.load(folder/(name+'.npz')) as z:
                meta=json.loads(str(z['metadata']));addresses=json.loads(str(z['addresses']))
                assert meta['divisions'] and {addresses[str(i)] for i in meta['divisions']}<=selected
        for probe in result['probes']:
            assert probe['serial_validation'] and probe['steps']==8
            assert R.sha(Path(probe['checkpoint']).with_suffix('.live.json'))==probe['live_signature_sha256']
        with np.load(folder/'final.npz') as z:assert np.isinf(z['due']).all()
        overlaps[clock]=formation_overlap(h,m);assert overlaps[clock]==result['formation_overlap']
        assert overlaps[clock]['whole_generation_completed']==(branch=='division')
        # Independently reconstruct whether the sustained interval's endpoints
        # lie inside actual active-furrow observations and before the last birth.
        for t,interval in overlaps[clock]['thresholds'].items():
            for key,flag in (('onset','onset_during_cytokinesis'),('confirmed_at','confirmation_during_cytokinesis')):
                row=next((r for r in h if r['time']==interval[key]),None)
                assert interval[flag]==bool(row and row['dividing_ids'])
            if interval['confirmed_at'] is not None and new:
                assert interval['confirmed_before_final_new_birth']==(interval['confirmed_at']<new[-1]['time'])
        records[clock]=retention(h,e,c['chemistry'],selection,origin=ORIGIN)
        assert records[clock]==result['late_retention'] and len(records[clock])==(128 if branch=='division' else 0)
        controls[clock]=no_division_comparison(records[clock],R.read(BASE/f'h{HISTORY}_no_division_{clock}/history.json'))
    err=0.;labels=True
    for a,b in zip(histories['fine'],histories['refined']):
        children=sorted({v+s for v in selected for s in '01'}&set(a['addresses'])&set(b['addresses']))
        if not children:continue
        ia=[a['addresses'].index(v) for v in children];ib=[b['addresses'].index(v) for v in children]
        err=max(err,R.logerr(np.array(a['paths']['2']['concentrations'])[0][:,ia],np.array(b['paths']['2']['concentrations'])[0][:,ib]))
        for t in a['profiles']:labels &= [a['profiles'][t][i] for i in ia]==[b['profiles'][t][i] for i in ib]
    return dict(overlap=overlaps,pair_overlap=pair_overlap(overlaps['fine'],overlaps['refined']),
        daughter_records=records,no_division_comparison=controls,selected_daughter_homologous_log=err,
        selected_daughter_labels_agree=bool(labels),daughter_trajectories_qualified=bool(branch=='division' and err<.01 and labels),
        source_validation_sha256=R.sha(ROOT/'source-validation.json'),original_reproduction_sha256=R.sha(BASE/'original-reproduction.json'),
        independent_histories=[HISTORY],new_histories=0,autonomous_identity_established=False)


def review(branch):
    extra=supplemental(branch);previous=R.write;allowed={ROOT/branch/'pairs/clock.json',ROOT/branch/'review.json'}
    def scoped(path,value):
        path=Path(path)
        if path not in allowed or path.exists():raise ValueError('Unregistered/previous audit output: '+str(path))
        if path.name=='review.json':value=dict(value,formation_during_division=extra)
        write(path,value)
    R.write=scoped
    try:result=A.review(branch)
    finally:R.write=previous
    return dict(result,formation_during_division=extra)
