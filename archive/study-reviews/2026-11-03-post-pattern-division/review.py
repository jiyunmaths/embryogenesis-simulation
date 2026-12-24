"""Read-only completion, integrity and delayed-retention reconstruction.

Registered production/solver outputs remain immutable. Only this review folder
receives a summary; no trajectory, reference integration or audit is relaunched.
"""
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
REPO=HERE.parents[2]
sys.path.insert(0,str(REPO))
STAGE=REPO/'archive/study-runs/2026-11-03-post-pattern-division'
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/fresh-regulatory-post-pattern-division')


def load(path,name):
    spec=importlib.util.spec_from_file_location(name,path)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module);return module


S=load(STAGE/'run.py','post_pattern_review_source')
previous=sys.modules.get('run');sys.modules['run']=S
try:A=load(STAGE/'audit.py','post_pattern_review_auditor')
finally:
    if previous is None:sys.modules.pop('run')
    else:sys.modules['run']=previous


def read(path):return json.loads(Path(path).read_text())


def sha(path):
    value=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(8*1024**2),b''):value.update(block)
    return value.hexdigest()


def main():
    output=HERE/'review.json'
    if output.exists():raise FileExistsError('Preserve completed review')
    p=read(ROOT/'protocol.json');status=read(ROOT/'status.json');accepted=read(ROOT/'assessment.json')
    assert status['state']=='complete_reviewed' and status['passed']
    assert accepted['complete'] and accepted['aggregate_accepted']
    assert status['completed_paths']==accepted['completed_gpu_paths']==4
    assert status['completed_references']==accepted['completed_cpu_references']==16
    assert accepted['independent_histories']==[1203] and accepted['new_histories']==0
    assert sha(ROOT/'protocol.json')==accepted['protocol_sha256']==read(ROOT/'launch.json')['protocol_sha256']
    assert not list(ROOT.rglob('failure.json'))
    pins=dict(p['pinned_sha256']);reports={}
    for branch,item in accepted['branches'].items():
        assert sha(item['file'])==item['sha256']
        report=read(item['file']);assert report['aggregate_accepted']
        for f,digest in report['pinned_sha256'].items():
            if f in pins:assert pins[f]==digest
            pins[f]=digest
        reports[branch]=report
    byte_count=0
    for file,digest in pins.items():
        assert sha(file)==digest,file
        byte_count+=Path(file).stat().st_size
    print(dict(integrity_files=len(pins),verified_bytes=byte_count),flush=True)
    histories={};physical={};delayed={};family={};signatures={}
    def verify(file,expected=None):
        file=str(file);assert file in pins,file
        if expected is not None:assert pins[file]==expected
    for job in p['jobs']:
        branch,clock=job['branch'],job['clock'];folder=ROOT/branch/job['key']
        h,summary=A.audit_path(folder,p['config']['chemistry'],p['config']['limits'],verify)
        assert summary==reports[branch]['paths'][clock]
        histories[branch,clock]=h
        signatures[branch,clock]=S.initial_state(read(folder/'initial-signature.json'))
        result=read(folder/'result.json')
        physical[job['key']]={k:result[k] for k in ('max_volume_error','min_radius','substep_log','visited_counts','required_probes')}
    for clock in ('fine','refined'):
        assert signatures['division',clock]==signatures['no_division',clock]
        assert histories['division',clock][:160]==histories['no_division',clock][:160]
        # At the restart observation only the declared future timers differ.
        a=dict(histories['division',clock][160]);b=dict(histories['no_division',clock][160])
        due=a.pop('due');assert all(x is None for x in b.pop('due'))
        assert a==b
        for address,time in zip(a['addresses'],due):
            assert time==(24.3 if address in {x['address'] for x in p['config']['selection']} else None)
    chemistry=p['config']['chemistry'];classify=A.classifier(chemistry)
    selected={x['address']:x['source_label'] for x in p['config']['selection']}
    for clock in ('fine','refined'):
        h=histories['division',clock];control=histories['no_division',clock]
        folder=ROOT/'division'/f'h1203_division_{clock}'
        events=read(folder/'events.json');mechanical=read(folder/'mechanical-events.json')
        new=[(e,m) for e,m in zip(events,mechanical) if m['time']>24.]
        assert len(new)==2 and {m['parent_address'] for e,m in new}==set(selected)
        delayed[clock]=[];family[clock]=[]
        for event,m in new:
            parent=m['parent_address'];birth=event['time'];assert 24.3<=birth<=27.
            def values(side):
                v=np.array(event['volumes_'+side]);return np.array(event['paths']['2'][side])[0]/np.array([v,v,chemistry['eta']*v])
            before,after=values('before'),values('after');pi=event['ids_before'].index(event['parent'])
            maternal={t:int(classify(before,t)[pi]) for t in h[0]['profiles']}
            assert all(v==selected[parent] for v in maternal.values())
            for child,address in zip(m['children'],m['child_addresses']):
                bi=event['ids_after'].index(child);birth_state=after[:,bi]
                np.testing.assert_allclose(birth_state,before[:,pi],rtol=1e-7,atol=0)
                rows=[row for row in h if row['time']>=birth and address in row['addresses']]
                for row in rows:
                    i=row['addresses'].index(address)
                    for threshold,label in maternal.items():assert row['profiles'][threshold][i]==label
                for lag in (1.,3.):
                    row=next(r for r in h if r['time']>=birth+lag-1e-12)
                    assert birth+lag-1e-12<=row['time']<birth+lag+.15+1e-12
                    i=row['addresses'].index(address);y=np.array(row['paths']['2']['concentrations'])[0,:,i]
                    sham=next(r for r in control if r['time']==row['time']);j=sham['addresses'].index(parent)
                    sham_y=np.array(sham['paths']['2']['concentrations'])[0,:,j]
                    for t,label in maternal.items():assert sham['profiles'][t][j]==label
                    saved=next(r for r in reports['division']['post_pattern']['records'][clock] if r['child']==address and r['lag']==lag)
                    np.testing.assert_array_equal(y,saved['concentrations'])
                    np.testing.assert_array_equal(np.log(y/birth_state),saved['log_change_from_birth'])
                    delayed[clock].append(dict(parent=parent,child=address,profile=maternal,birth=birth,lag=lag,
                        observed_time=row['time'],concentrations=y.tolist(),birth_concentrations=birth_state.tolist(),
                        percent_change_from_birth=(100*(y/birth_state-1)).tolist(),
                        percent_change_vs_no_division=(100*(y/sham_y-1)).tolist()))
            family[clock].append(dict(parent=parent,profile=selected[parent],birth=birth,
                retained_at_both_readouts=2,retained_through_endpoint=2))
    daughter_error=0.;daughter_rows=0
    for a,b in zip(histories['division','fine'],histories['division','refined']):
        daughters=sorted({p+s for p in selected for s in '01'}&set(a['addresses'])&set(b['addresses']))
        if not daughters:continue
        daughter_rows+=1
        indices=[[r['addresses'].index(d) for d in daughters] for r in (a,b)]
        states=[np.array(r['paths']['2']['concentrations'])[0][:,i] for r,i in zip((a,b),indices)]
        difference=float(abs(np.log(states[0])-np.log(states[1])).max())
        ratio_error=float(abs(np.log(states[0]/states[1])).max())
        assert abs(difference-ratio_error)<1e-14
        # Preserve the registered ratio arithmetic for its exact saved-value
        # comparison; the alternative expression checks algebraic consistency.
        daughter_error=max(daughter_error,ratio_error)
        for t in a['profiles']:assert [a['profiles'][t][i] for i in indices[0]]==[b['profiles'][t][i] for i in indices[1]]
    observed=reports['division']['post_pattern']
    assert observed['inheritance_comparison_qualified'] and daughter_error==observed['selected_daughter_homologous_log']<.01
    endpoints={}
    for branch in ('no_division','division'):
        row=histories[branch,'refined'][-1]
        endpoints[branch]=dict(cells=len(row['ids']),profiles={t:{str(v):labels.count(v) for v in (-1,0,1)} for t,labels in row['profiles'].items()},
            log_N_sd=row['log_N_sd'],axis_ratio=row['axis_ratio'],moran_without_sisters=row['moran_without_sisters'],
            conductance_sum=float(np.array(row['conductance']).sum()))
    n,d=endpoints['no_division'],endpoints['division']
    answer=dict(reviewed_utc=datetime.now(timezone.utc).isoformat(),complete=True,registered_aggregate_accepted=True,
        registered_inheritance_comparison_qualified=True,history=1203,new_histories=0,families=2,daughters=4,
        integrity=dict(files=len(pins),bytes=byte_count,pinned_sha256=pins),
        protocol_sha256=accepted['protocol_sha256'],assessment_sha256=sha(ROOT/'assessment.json'),
        branch_report_sha256={b:sha(ROOT/b/'review.json') for b in reports},physical=physical,
        completed_utc=accepted['completed_utc'],runtime_seconds=status['seconds'],
        solver_comparisons=sum(len(r['comparisons']) for r in reports.values()),
        maximum_solver_log=max(x['max_log'] for r in reports.values() for x in r['comparisons']),
        maximum_online_reference_log=max(x['errors']['online'] for r in reports.values() for x in r['references']),
        daughter_homologous_log=daughter_error,daughter_observations_per_clock=daughter_rows,
        delayed=delayed,family=family,endpoints=endpoints,
        division_effects=dict(axis_percent=100*(d['axis_ratio']/n['axis_ratio']-1),
            log_N_sd_difference=d['log_N_sd']-n['log_N_sd'],
            moran_without_sisters_difference=d['moran_without_sisters']-n['moran_without_sisters'],
            conductance_percent=100*(d['conductance_sum']/n['conductance_sum']-1)),
        autonomous_identity_established=False,new_simulation_launched=False,script_sha256=sha(__file__))
    output.write_text(json.dumps(answer,indent=2,allow_nan=False)+'\n')
    print({k:v for k,v in answer.items() if k not in ('integrity','delayed','family','physical','endpoints')},flush=True)


if __name__=='__main__':main()
