"""Read-only integrity and independent reconstruction of formation timing."""
from datetime import datetime,timezone
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent;REPO=HERE.parents[2]
sys.path.insert(0,str(REPO))
STAGE=REPO/'archive/study-runs/2026-11-03-formation-division-1202'
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/formation-during-division-h1202')


def load(path,name):
    spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m


S=load(STAGE/'run.py','formation_review_source')
old=sys.modules.get('run');sys.modules['run']=S
try:A=load(STAGE/'audit.py','formation_review_numerical_audit')
finally:
    if old is None:sys.modules.pop('run')
    else:sys.modules['run']=old


def read(file):return json.loads(Path(file).read_text())


def sha(file):
    value=hashlib.sha256()
    with Path(file).open('rb') as stream:
        for block in iter(lambda:stream.read(8*1024**2),b''):value.update(block)
    return value.hexdigest()


def timing(history,events,threshold,classify):
    flags=[]
    for row in history:
        labels=classify(np.array(row['paths']['2']['concentrations'])[0],threshold)
        flags.append(bool(np.any(labels==1) and np.any(labels==-1)))
    start=confirm=None
    for i,flag in enumerate(flags):
        if not flag:continue
        j=next((j for j in range(i,len(history)) if history[j]['time']>=history[i]['time']+1.-1e-12),None)
        if j is not None and all(flags[i:j+1]):start,confirm=history[i],history[j];break
    new=[e for e in events if e['time']>16.2]
    return dict(onset=None if start is None else start['time'],confirmed_at=None if confirm is None else confirm['time'],
        onset_during_cytokinesis=bool(start and start['dividing_ids']),
        confirmation_during_cytokinesis=bool(confirm and confirm['dividing_ids']),
        confirmed_before_final_new_birth=bool(confirm and new and confirm['time']<new[-1]['time']),
        new_births_in_formation_window=sum(start['time']<=e['time']<=confirm['time'] for e in new) if start else 0,
        final_counts={str(v):history[-1]['profiles'][threshold].count(v) for v in (-1,0,1)})


def main():
    output=HERE/'review.json'
    if output.exists():raise FileExistsError('Preserve completed review')
    p=read(ROOT/'protocol.json');a=read(ROOT/'assessment.json');status=read(ROOT/'status.json')
    assert status['state']=='complete_reviewed' and status['passed'] and a['complete'] and a['aggregate_accepted']
    assert (status['completed_source_preparations'],status['completed_paths'],status['completed_references'])==(2,4,16)
    assert a['independent_histories']==[1202] and a['new_histories']==0 and not list(ROOT.rglob('failure.json'))
    assert sha(ROOT/'protocol.json')==a['protocol_sha256']==read(ROOT/'launch.json')['protocol_sha256']
    sv=read(ROOT/'source-validation.json');original=read(ROOT/'no_division/original-reproduction.json')
    assert sv['passed'] and original['passed']
    assert sha(ROOT/'source-validation.json')==a['source_validation_sha256']
    assert sha(ROOT/'no_division/original-reproduction.json')==a['original_reproduction_sha256']
    pins=dict(p['pinned_sha256']);reports={}
    for collection in [sv['pinned_sha256']]+[read(x['file'])['pinned_sha256'] for x in a['branches'].values()]:
        for f,digest in collection.items():
            if f in pins:assert pins[f]==digest
            pins[f]=digest
    for b,item in a['branches'].items():
        assert sha(item['file'])==item['sha256'];reports[b]=read(item['file']);assert reports[b]['aggregate_accepted']
    size=0
    for f,digest in pins.items():assert sha(f)==digest,f;size+=Path(f).stat().st_size
    print(dict(verified_files=len(pins),verified_bytes=size),flush=True)
    def verify(f,expected=None):
        f=str(f);assert f in pins,f
        if expected is not None:assert pins[f]==expected
    histories={};events={};physical={};timings={};classify=A.classifier(p['config']['chemistry'])
    for job in p['jobs']:
        b,c=job['branch'],job['clock'];folder=ROOT/b/job['key']
        h,summary=A.audit_path(folder,p['config']['chemistry'],p['config']['limits'],verify)
        assert summary==reports[b]['paths'][c];histories[b,c]=h;events[b,c]=read(folder/'mechanical-events.json')
        entry=next(r for r in h if r['time']==16.2)
        assert all(all(x==0 for x in labels) for labels in entry['profiles'].values())
        timings[b,c]={t:timing(h,events[b,c],t,classify) for t in h[0]['profiles']}
        assert timings[b,c]==reports[b]['formation_during_division']['overlap'][c]['thresholds']
        res=read(folder/'result.json');physical[job['key']]={k:res[k] for k in ('max_volume_error','min_radius','required_probes','visited_counts')}
    for c in ('fine','refined'):
        old=read(S.SOURCE/f'h1202_material_{c}/history.json')
        for x,y in zip(old,histories['no_division',c]):
            x,y=dict(x),dict(y);x.pop('due');y.pop('due');assert x==y
    selected={s['address'] for s in p['config']['selection']};delayed={};endpoints={};unselected_changes={}
    for c in ('fine','refined'):
        h=histories['division',c];folder=ROOT/'division'/f'h1202_division_{c}'
        chemical=read(folder/'events.json');new=[(e,m) for e,m in zip(chemical,events['division',c]) if m['time']>16.2]
        assert len(new)==2 and {m['parent_address'] for e,m in new}==selected;delayed[c]=[]
        for e,m in new:
            v=np.array(e['volumes_before']);y=np.array(e['paths']['2']['before'])[0]/np.array([v,v,p['config']['chemistry']['eta']*v]);i=e['ids_before'].index(e['parent'])
            maternal={t:int(classify(y,t)[i]) for t in h[0]['profiles']}
            for address in m['child_addresses']:
                for lag in (1.,3.):
                    row=next(r for r in h if r['time']>=e['time']+lag-1e-12);index=row['addresses'].index(address)
                    labels={t:row['profiles'][t][index] for t in row['profiles']}
                    saved=next(r for r in reports['division']['formation_during_division']['daughter_records'][c] if r['child']==address and r['lag']==lag)
                    assert maternal==saved['mother_labels'] and labels==saved['labels'] and saved['exclusion'] is None
                    state=np.array(row['paths']['2']['concentrations'])[0,:,index];np.testing.assert_array_equal(state,saved['concentrations'])
                    for t,label in maternal.items():assert saved['retained'][t]==(None if label==0 else labels[t]==label)
                    delayed[c].append(dict(parent=m['parent_address'],child=address,birth=e['time'],lag=lag,time=row['time'],
                        mother_labels=maternal,labels=labels,concentrations=state.tolist()))
        baseline=histories['no_division',c][-1];current=h[-1];common=sorted(set(baseline['addresses'])&set(current['addresses']))
        unselected_changes[c]={t:[a for a in common if baseline['profiles'][t][baseline['addresses'].index(a)]!=current['profiles'][t][current['addresses'].index(a)]] for t in baseline['profiles']}
        endpoints[c]={b:{k:histories[b,c][-1][k] for k in ('log_N_sd','axis_ratio','moran','moran_without_sisters')} for b in ('no_division','division')}
    mismatches=[];daughter_error=0.
    for x,y in zip(histories['division','fine'],histories['division','refined']):
        common=sorted(set(x['addresses'])&set(y['addresses']))
        for address in common:
            i,j=x['addresses'].index(address),y['addresses'].index(address)
            for t in x['profiles']:
                if x['profiles'][t][i]!=y['profiles'][t][j]:mismatches.append(dict(time=x['time'],threshold=t,address=address,fine=x['profiles'][t][i],refined=y['profiles'][t][j]))
        daughters=[a for a in common if a in {s+k for s in selected for k in '01'}]
        if daughters:
            states=[np.array(r['paths']['2']['concentrations'])[0][:,[r['addresses'].index(a) for a in daughters]] for r in (x,y)]
            daughter_error=max(daughter_error,float(abs(np.log(states[0]/states[1])).max()))
    branch=reports['division']['formation_during_division']
    assert daughter_error==branch['selected_daughter_homologous_log']
    daughter_mismatches=[m for m in mismatches if m['address'] in {s+k for s in selected for k in '01'}]
    qualified=daughter_error<.01 and not daughter_mismatches
    assert qualified==branch['daughter_trajectories_qualified']
    assert (not daughter_mismatches)==branch['selected_daughter_labels_agree']
    pair=A.clock_pair(histories['division','fine'],histories['division','refined'],p['config']['limits'])
    for k in ('homologous_log','cellwise_profile_agreement','cell_specific_claims_qualified'):
        assert pair[k]==reports['division']['timestep_pair'][k]
    for c in ('fine','refined'):
        t=timings['division',c]['0.2/0.8'];assert all(t[k] for k in ('onset_during_cytokinesis','confirmation_during_cytokinesis','confirmed_before_final_new_birth'))
    answer=dict(reviewed_utc=datetime.now(timezone.utc).isoformat(),complete=True,aggregate_accepted=True,
        primary_overlap_demonstrated=True,history=1202,new_histories=0,source_preparations=2,paths=4,references=16,
        verified_files=len(pins),verified_bytes=size,pinned_sha256=pins,protocol_sha256=a['protocol_sha256'],
        assessment_sha256=sha(ROOT/'assessment.json'),completed_utc=a['completed_utc'],runtime_seconds=status['seconds'],
        timing={b:{c:timings[b,c] for c in ('fine','refined')} for b in ('no_division','division')},
        new_events={c:[{k:v for k,v in e.items() if k in ('time','parent_address','child_addresses','fraction','neck','overlap')} for e in events['division',c] if e['time']>16.2] for c in ('fine','refined')},
        delayed=delayed,endpoints=endpoints,unselected_endpoint_profile_changes=unselected_changes,
        physical=physical,whole_tissue_cellwise_qualified=reports['division']['cell_specific_claims_qualified'],transient_label_mismatches=mismatches,
        selected_daughter_trajectories_qualified=qualified,selected_daughter_homologous_log=daughter_error,
        maximum_solver_log=max(x['max_log'] for r in reports.values() for x in r['comparisons']),
        maximum_online_reference_log=max(x['errors']['online'] for r in reports.values() for x in r['references']),
        descriptive_endpoint_effects={c:reports['division']['descriptive_effects'][c][-1] for c in ('fine','refined')},
        autonomous_identity_established=False,new_simulation_launched=False,script_sha256=sha(__file__))
    output.write_text(json.dumps(answer,indent=2,allow_nan=False)+'\n')
    print(dict(complete=True,primary_overlap_demonstrated=True,verified_files=len(pins),daughter_error=daughter_error,mismatches=mismatches),flush=True)


if __name__=='__main__':main()
