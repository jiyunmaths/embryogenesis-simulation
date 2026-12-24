"""Bounded 3D tension audit, with preflight and saved-endpoint CPU/GPU checks."""
from dataclasses import asdict
from datetime import datetime,timezone
import argparse
import fcntl
import hashlib
import json
from pathlib import Path
import sys
import time
import traceback
HERE=Path(__file__).resolve().parent
REPO=HERE.parents[2]
sys.path.insert(0,str(REPO))
import numpy as np
from embryo import surface_contact_3d as model
from embryo.surface_contact_screen import Settings
CONFIG=REPO/'docs/surface_contact_3d_config.json'


def now(): return datetime.now(timezone.utc).isoformat()


def native(value):
    if isinstance(value,np.generic): return native(value.item())
    if isinstance(value,np.ndarray): return native(value.tolist())
    if isinstance(value,dict): return {k:native(v) for k,v in value.items()}
    if isinstance(value,(tuple,list)): return [native(v) for v in value]
    return value


def read(path):
    def invalid(value): raise ValueError('Invalid JSON constant '+value)
    return json.loads(Path(path).read_text(),parse_constant=invalid)


def write(path,value,replace=False):
    path=Path(path)
    payload=json.dumps(native(value),indent=2,allow_nan=False)+'\n'
    if path.exists() and not replace: raise FileExistsError(path)
    temporary=path.with_suffix(path.suffix+'.tmp')
    with temporary.open('x') as stream:stream.write(payload)
    temporary.replace(path)


def sha(path):
    with Path(path).open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()


def steps(duration,dt):
    if duration<=0 or dt<=0 or abs(duration/dt-round(duration/dt))>1e-8:
        raise ValueError('Positive integer number of steps required')
    return round(duration/dt)


def sources():
    return [REPO/'embryo/surface_contact_3d.py',REPO/'embryo/surface_contact_3d.cu',
        REPO/'embryo/surface_contact_screen.py',HERE/'run.py',CONFIG,
        REPO/'docs/surface_contact_3d.md',REPO/'tests/test_surface_contact_3d.py',
        REPO/'tests/test_surface_contact_3d_workflow.py']


def verify(p):
    for name,wanted in p['pins'].items():
        if sha(name)!=wanted:raise ValueError('Pinned input changed: '+name)


def jobs(c):
    if c['gains']!=[1.,2.] or c['stretches']!=[1.,1.08] or c['dx']!=.014 or c['clocks']!={'coarse':.0009375,'fine':.00046875}:
        raise ValueError('Registered 3D panel changed')
    result=[]
    for gain in c['gains']:
        for stretch in c['stretches']:
            for clock,dt in c['clocks'].items():
                settings=Settings(dx=c['dx'],free_gain=gain)
                if dt*settings.mobility*max(settings.coefficients)*settings.epsilon**2/c['dx']**2>1/6:
                    raise ValueError('3D diffusion restriction exceeded')
                for duration in [c['end'],c['interval'],c['late_window']]:steps(duration,dt)
                result.append(dict(key=f'f{gain:g}_s{stretch:g}_{clock}',gain=gain,stretch=stretch,
                    clock=clock,dt=dt,settings=asdict(settings),source_key=f'f{gain:g}_cap_dx0.014_{clock}'))
    return result


def reference_probe(p,c,dt,count):
    """Independent CPU continuation and exact restarted-GPU continuation."""
    gpu=model.GpuDoublet(p,c);gpu.advance(count,dt);actual=gpu.host()
    cpu=p.copy()
    for _ in range(count):cpu=model.step(cpu,c,dt)
    error=float(np.max(abs(cpu-actual)))
    # Continue an existing object and reconstruct a new object at the same state.
    restart=model.GpuDoublet(actual,c)
    gpu.advance(count,dt);restart.advance(count,dt)
    restart_error=float(np.max(abs(gpu.host()-restart.host())))
    return dict(field_error=error,restart_error=restart_error,
        relative_volume_error=float(np.max(abs(model.volumes(cpu,c)/model.volumes(actual,c)-1))))


def qualify():
    import torch
    c=read(CONFIG);tests=read(HERE/'tests.json')
    if not tests['passed']:raise ValueError('Tests must pass first')
    for name,wanted in tests['source_sha256'].items():
        if sha(name)!=wanted:raise ValueError('Tested input changed')
    torch.set_num_threads(1)
    records=[];start=time.monotonic()
    for gain in c['gains']:
        for stretch in c['stretches']:
            settings=Settings(free_gain=gain);p=model.initialize(settings,stretch)
            probe=reference_probe(p,settings,c['clocks']['coarse'],c['cpu_gpu_steps'])
            gpu=model.GpuDoublet(p,settings);gpu.advance(4,c['clocks']['coarse'])
            torch.cuda.synchronize();begin=time.monotonic()
            gpu.advance(c['benchmark_steps'],c['clocks']['coarse']);torch.cuda.synchronize()
            rate=(time.monotonic()-begin)/c['benchmark_steps']
            begin=time.monotonic();observation=model.observe(p,settings,0.)
            serialized=json.loads(json.dumps(native(observation),allow_nan=False))
            if serialized!=native(observation):raise ValueError('Observation serialization changed values')
            record=dict(gain=gain,stretch=stretch,**probe,seconds_per_gpu_step=rate,
                observation_seconds=time.monotonic()-begin)
            records.append(record);print(record,flush=True)
    passed=all(r['field_error']<=c['limits']['cpu_gpu_field'] and r['restart_error']==0 for r in records)
    binary=Path(model.library()._name)
    record=dict(passed=passed,cases=records,seconds=time.monotonic()-start,completed_utc=now(),
        source_sha256={str(p):sha(p) for p in sources()},binary=str(binary),binary_sha256=sha(binary),
        torch=torch.__version__,cuda=torch.version.cuda,device=torch.cuda.get_device_name(0),
        tests_sha256=sha(HERE/'tests.json'))
    write(HERE/'qualification.json',record)
    if not passed:raise ValueError('CUDA qualification failed')
    return record


def prepare(root):
    c=read(CONFIG);qualification=read(HERE/'qualification.json')
    if not qualification['passed']:raise ValueError('Passing CUDA qualification required')
    for name,wanted in qualification['source_sha256'].items():
        if sha(name)!=wanted:raise ValueError('Qualified input changed: '+name)
    manifest_path=REPO/c['source_manifest'];manifest=read(manifest_path);source=Path(c['source_root'])
    pins={str(p):sha(p) for p in [*sources(),HERE/'tests.json',HERE/'qualification.json',manifest_path]}
    for name,wanted in manifest['files'].items():
        path=source/name
        if sha(path)!=wanted:raise ValueError('Axisymmetric source changed')
        pins[str(path)]=wanted
    prior=read(source/'protocol.json')
    for name,wanted in prior['pins'].items():
        if sha(name)!=wanted:raise ValueError('Axisymmetric implementation changed')
        pins[name]=wanted
    report=read(source/'report-recovery/review.json')
    if not report['numerical_passed']:raise ValueError('Axisymmetric source not accepted')
    for job in jobs(c):
        folder=source/'cases'/job['source_key']
        recovered=read(source/'report-recovery'/(job['source_key']+'.json'))
        for name,wanted in recovered['artifacts'].items():
            path=folder/name
            if sha(path)!=wanted:raise ValueError('Axisymmetric trajectory changed')
            pins[str(path)]=wanted
    pins[qualification['binary']]=qualification['binary_sha256']
    root.mkdir(parents=True,exist_ok=False);(root/'cases').mkdir()
    write(root/'protocol.json',dict(schema=c['schema'],created_utc=now(),config=c,jobs=jobs(c),pins=pins,
        qualification=qualification,new_developmental_histories=0))
    write(root/'status.json',dict(state='prepared',completed=[],total=8,updated_utc=now()))


def checks(history,limits):
    return dict(volume=max(o['volume_error'] for o in history)<=limits['volume'],
        boundary=max(o['boundary_occupancy'] for o in history)<=limits['boundary'],
        simplex=max(o['simplex_error'] for o in history)<=limits['simplex'],
        nonnegative=min(o['minimum_phase'] for o in history)>=-limits['negative_phase'],
        energy=bool(max(np.diff([o['energy'] for o in history]),default=0)<=limits['sampled_energy_increase']))


def physical(history,c,stretch):
    late=[o for o in history if o['time']>=c['end']-c['late_window']-1e-9];lim=c['limits']
    intact=all(o['core_components']==[1,1] and min(o['core_fraction'])>=lim['core_fraction'] and o['core_overlap']==0 for o in history)
    result=dict(intact=intact,stationary=max(o['projected_rate'] for o in late)<=lim['stationary_rate'],
        late_max_rate=max(o['projected_rate'] for o in late),
        late_max_ellipticity=max(max(o['ellipticity']) for o in late),
        angle_resolved=all(o['cap']['resolved'] for o in late))
    if stretch>1:
        initial=np.array(history[0]['ellipticity'])
        final=np.max([o['ellipticity'] for o in late],axis=0)
        resolved=bool(np.min(initial)>=lim['perturbation_initial_ellipticity'])
        result.update(challenge_resolved=resolved,ellipticity_contraction=(1-final/initial).tolist(),
            ellipticity_return=bool(resolved and np.max(final)<=lim['perturbation_final_ellipticity'] and
                np.min(1-final/initial)>=lim['perturbation_contraction']),
            angle_spread_return=all(o['cap']['resolved'] and o['cap']['angle_spread']<=lim['restoration_angle_spread'] for o in late))
    return native(result)


def worker(root,job,c):
    root=Path(root);protocol=read(root/'protocol.json');verify(protocol)
    out=root/'cases'/job['key'];out.mkdir(exist_ok=False)
    settings=Settings(**job['settings']);state=model.initialize(settings,job['stretch'])
    gpu=model.GpuDoublet(state,settings);history=[];saved={};start=time.monotonic()
    n=steps(c['end'],c['interval']);chunk=steps(c['interval'],job['dt'])
    for sample in range(n+1):
        t=sample*c['interval'];state=gpu.host() if sample else state
        observation=model.observe(state,settings,t);history.append(observation)
        gates=checks(history,c['limits'])
        write(out/'progress.json',dict(time=t,end=c['end'],seconds=time.monotonic()-start,
            updated_utc=now(),stage='integration'),replace=True)
        if not all(gates.values()):
            write(out/'history.json',history);write(out/'failure.json',dict(time=t,checks=gates))
            raise ValueError('Numerical path failed: '+job['key'])
        if t>=c['end']-c['late_window']-1e-9:saved[f'p{sample:04d}']=state.copy()
        if sample<n:gpu.advance(chunk,job['dt'])
    write(out/'history.json',history)
    np.savez_compressed(out/'late_fields.npz',**saved)
    write(out/'progress.json',dict(time=c['end'],end=c['end'],seconds=time.monotonic()-start,
        stage='endpoint_reference',updated_utc=now()),replace=True)
    # Reload actual saved endpoint rather than trusting the live object's state.
    with np.load(out/'late_fields.npz',allow_pickle=False) as data: endpoint=data[f'p{n:04d}'].copy()
    probe=reference_probe(endpoint,settings,job['dt'],c['cpu_gpu_steps'])
    reference_pass=probe['field_error']<=c['limits']['cpu_gpu_field'] and probe['restart_error']<=c['limits']['restart_field']
    result=dict(key=job['key'],job=job,complete=True,numerical_passed=all(gates.values()) and reference_pass,
        checks=gates,endpoint_reference=probe,physical=physical(history,c,job['stretch']),
        seconds=time.monotonic()-start,artifacts={name:sha(out/name) for name in ['history.json','late_fields.npz']})
    verify(protocol);write(out/'result.json',result)
    if not result['numerical_passed']:raise ValueError('Saved-endpoint reference failed')
    return result


def compare(a,b,limits,prefix):
    sep=max(abs(x['separation_over_radius']-y['separation_over_radius']) for x,y in zip(a,b))
    vol=max(float(np.max(abs(np.array(x['volumes'])/y['volumes']-1))) for x,y in zip(a,b))
    resolution=all(x['cap']['resolved']==y['cap']['resolved'] for x,y in zip(a,b))
    resolved=all(x['cap']['resolved'] and y['cap']['resolved'] for x,y in zip(a,b))
    angle=max(abs(x['cap']['angle_degrees']-y['cap']['angle_degrees']) for x,y in zip(a,b)) if resolved else None
    passed=sep<=limits[prefix+'_separation'] and resolution and (angle is None or angle<=limits[prefix+'_angle'])
    if prefix!='restoration':passed=passed and vol<=limits[prefix+'_volume']
    return dict(passed=bool(passed),separation_difference=sep,relative_volume_difference=vol,
        angle_difference=angle,angle_qualified=resolved,resolution_agrees=resolution)


def assess(root):
    root=Path(root);p=read(root/'protocol.json');verify(p);c=p['config'];limits=c['limits']
    histories={};fields={};path_results=[];reference=[];axisymmetric=[]
    expected_times=np.arange(steps(c['end'],c['interval'])+1)*c['interval']
    late_index=[k for k,t in enumerate(expected_times) if t>=c['end']-c['late_window']-1e-9]
    keys={f'p{k:04d}' for k in late_index}
    for job in p['jobs']:
        out=root/'cases'/job['key'];result=read(out/'result.json')
        for name,digest in result['artifacts'].items():
            if sha(out/name)!=digest:raise ValueError('Output changed')
        history=read(out/'history.json');settings=Settings(**job['settings'])
        if len(history)!=len(expected_times) or not np.allclose([o['time'] for o in history],expected_times,atol=1e-12,rtol=0):
            raise ValueError('Incomplete history')
        with np.load(out/'late_fields.npz',allow_pickle=False) as data:
            if set(data.files)!=keys:raise ValueError('Incomplete late fields')
            fields[job['key']]={k:data[k].copy() for k in data.files}
        late=[]
        for k in late_index:
            obs=model.observe(fields[job['key']][f'p{k:04d}'],settings,expected_times[k])
            if obs!=history[k]:raise ValueError('Saved-field reconstruction differs')
            late.append(obs)
        gates=checks(history,limits);phys=physical(history,c,job['stretch'])
        if gates!=result['checks'] or phys!=result['physical']:raise ValueError('Worker assessment differs')
        probe=result['endpoint_reference']
        ref_pass=probe['field_error']<=limits['cpu_gpu_field'] and probe['restart_error']<=limits['restart_field']
        reference.append(dict(key=job['key'],passed=ref_pass,**probe))
        path_results.append(dict(key=job['key'],numerical_passed=bool(all(gates.values()) and ref_pass),physical=phys))
        histories[job['key']]=late
        if job['stretch']==1:
            source=Path(c['source_root'])/'cases'/job['source_key']
            prior=read(source/'history.json')
            if not np.allclose([o['time'] for o in prior],expected_times,atol=1e-12,rtol=0):raise ValueError('Source clock mismatch')
            comparison=compare(late,[prior[k] for k in late_index],limits,'axisymmetric')
            with np.load(source/'late_fields.npz',allow_pickle=False) as data:
                error=max(float(np.max(abs(fields[job['key']][k]-model.revolve(data[k],settings)))) for k in sorted(keys))
            comparison.update(key=job['key'],source_key=job['source_key'],field_difference=error)
            comparison['passed']=comparison['passed'] and error<=limits['axisymmetric_field']
            axisymmetric.append(comparison)
    paired=[];restoration=[];compaction=[]
    for a in p['jobs']:
        for b in p['jobs']:
            kind=None
            if a['gain']==b['gain'] and a['stretch']==b['stretch'] and a['clock']=='coarse' and b['clock']=='fine':kind='paired'
            elif a['gain']==b['gain'] and a['clock']==b['clock'] and a['stretch']==1 and b['stretch']>1:kind='restoration'
            if kind:
                result=compare(histories[a['key']],histories[b['key']],limits,kind)
                error=max(float(np.max(abs(fields[a['key']][k]-fields[b['key']][k]))) for k in keys)
                result.update(left=a['key'],right=b['key'],field_difference=error)
                result['passed']=result['passed'] and error<=limits[kind+'_field']
                (paired if kind=='paired' else restoration).append(result)
            if a['gain']==1 and b['gain']==2 and a['stretch']==b['stretch'] and a['clock']==b['clock']:
                left=histories[a['key']][-1];right=histories[b['key']][-1]
                delta=right['cap']['angle_degrees']-left['cap']['angle_degrees'] if left['cap']['resolved'] and right['cap']['resolved'] else None
                sep=right['separation_over_radius']-left['separation_over_radius']
                compaction.append(dict(left=a['key'],right=b['key'],angle_increase=delta,separation_change=sep,
                    passed=delta is not None and delta>=limits['compaction_angle_increase'] and sep<0))
    if tuple(map(len,[path_results,paired,axisymmetric,restoration,compaction]))!=(8,4,4,4,4):raise ValueError('Panel incomplete')
    numerical=all(x['numerical_passed'] for x in path_results) and all(x['passed'] for x in paired)
    candidate=[x for x in path_results if x['key'].startswith('f2_')]
    restored=all(x['passed'] and x['angle_qualified'] for x in restoration if x['left'].startswith('f2_')) and all(
        x['physical'].get('ellipticity_return',True) and x['physical'].get('angle_spread_return',True) for x in candidate)
    capability=numerical and all(x['passed'] and x['angle_qualified'] for x in axisymmetric if x['key'].startswith('f2_')) and restored and all(
        x['physical']['stationary'] and x['physical']['intact'] for x in candidate) and all(x['passed'] for x in compaction)
    report=dict(complete=True,numerical_passed=numerical,paths=path_results,paired=paired,
        axisymmetric=axisymmetric,restoration=restoration,compaction=compaction,endpoint_references=reference,
        physical=dict(candidate_restored=restored,candidate_qualified=capability),
        protocol_sha256=sha(root/'protocol.json'),new_developmental_histories=0,reviewed_utc=now())
    verify(p);return native(report)


def run(root):
    import torch
    torch.set_num_threads(1);root=Path(root);start=time.monotonic();completed=[]
    with (root/'coordinator.lock').open('a+') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        p=read(root/'protocol.json');verify(p)
        if read(root/'status.json')['state']!='prepared':raise ValueError('No implicit restart')
        q=p['qualification']
        if torch.cuda.get_device_name(0)!=q['device'] or torch.__version__!=q['torch'] or torch.version.cuda!=q['cuda']:
            raise ValueError('GPU environment differs from qualification')
        if sha(model.library()._name)!=q['binary_sha256']:raise ValueError('Kernel binary differs')
        try:
            for job in p['jobs']:
                write(root/'status.json',dict(state='running',active=job['key'],completed=completed,total=8,
                    seconds=time.monotonic()-start,updated_utc=now()),replace=True)
                result=worker(root,job,p['config']);completed.append(job['key'])
                print(job['key'],result['seconds'],result['numerical_passed'],flush=True)
            write(root/'status.json',dict(state='auditing',completed=completed,total=8,updated_utc=now()),replace=True)
            review=assess(root);write(root/'review.json',review)
            write(root/'status.json',dict(state='complete',completed=completed,total=8,
                numerical_passed=review['numerical_passed'],physical=review['physical'],
                seconds=time.monotonic()-start,updated_utc=now()),replace=True)
        except Exception:
            write(root/'failure.json',dict(traceback=traceback.format_exc(),updated_utc=now()))
            write(root/'status.json',dict(state='failed',completed=completed,total=8,updated_utc=now()),replace=True)
            raise


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=['qualify','prepare','run','assess'])
    parser.add_argument('--root',type=Path,default=Path(read(CONFIG)['root']))
    args=parser.parse_args()
    if args.action=='qualify':print(json.dumps(qualify(),indent=2))
    elif args.action=='prepare':prepare(args.root)
    elif args.action=='run':run(args.root)
    else:print(json.dumps(assess(args.root),indent=2))
