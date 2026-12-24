"""Registered Cartesian mesh audit; reuse the pinned 3D mechanics and worker."""
from dataclasses import asdict, replace
import argparse
import fcntl
import importlib.util
import json
from pathlib import Path
import sys
import time
import traceback
HERE=Path(__file__).resolve().parent
REPO=HERE.parents[2]
sys.path.insert(0,str(REPO))
import numpy as np
from scipy.ndimage import map_coordinates
from embryo import surface_contact_3d as model
from embryo.surface_contact_screen import Settings
OLD=REPO/'archive/study-runs/2026-11-08-surface-contact-3d/run.py'
spec=importlib.util.spec_from_file_location('mesh_prior_runner',OLD)
prior=importlib.util.module_from_spec(spec);spec.loader.exec_module(prior)
read,write,sha,verify,now,steps=prior.read,prior.write,prior.sha,prior.verify,prior.now,prior.steps
CONFIG=REPO/'docs/surface_contact_mesh_config.json'


def sources():
    return [*prior.sources(),Path(__file__).resolve(),CONFIG,
        REPO/'docs/surface_contact_mesh.md',REPO/'tests/test_surface_contact_mesh.py']


def jobs(c):
    if c['gains']!=[2.] or c['stretches']!=[1.,1.08] or c['dx']!=.0105 or c['clocks']!={'coarse':.0009375,'fine':.00046875}:
        raise ValueError('Registered mesh panel changed')
    result=[]
    for stretch in c['stretches']:
        for clock,dt in c['clocks'].items():
            settings=Settings(dx=c['dx'],free_gain=2.)
            settings.validate()
            if dt*settings.mobility*max(settings.coefficients)*settings.epsilon**2/settings.dx**2>1/6:
                raise ValueError('Explicit 3D diffusion restriction exceeded')
            for duration in [c['end'],c['interval'],c['late_window']]:steps(duration,dt)
            key=f'f2_s{stretch:g}_{clock}'
            result.append(dict(key=key,source_key=key,gain=2.,stretch=stretch,clock=clock,dt=dt,settings=asdict(settings)))
    return result


def coarse_sample(field,fine,coarse):
    """Sample finer fields at coarse voxel centers without fitting/extrapolation."""
    a,b=asdict(fine),asdict(coarse)
    a.pop('dx');b.pop('dx')
    if a!=b or fine.dx>coarse.dx:raise ValueError('Only mesh spacing may differ')
    fc=model.coordinates(fine);cc=model.coordinates(coarse)
    if field.shape!=(3,*map(len,fc)):raise ValueError('Field/grid shape mismatch')
    indices=[(v-w[0])/fine.dx for v,w in zip(cc,fc)]
    if any(v.min()<-1e-10 or v.max()>len(w)-1+1e-10 for v,w in zip(indices,fc)):
        raise ValueError('Interpolation would extrapolate')
    points=np.array(np.meshgrid(*indices,indexing='ij'))
    return np.stack([map_coordinates(x,points,order=1,mode='nearest',prefilter=False) for x in field])


def late_history(folder,c):
    history=read(folder/'history.json')
    expected=np.arange(steps(c['end'],c['interval'])+1)*c['interval']
    if len(history)!=len(expected) or not np.allclose([o['time'] for o in history],expected,atol=1e-12,rtol=0):
        raise ValueError('Incomplete/mismatched history clock')
    return history,[o for o in history if o['time']>=c['end']-c['late_window']-1e-9]


def field_difference(left,right,keys,transform=None):
    error=0.
    with np.load(left,allow_pickle=False) as a,np.load(right,allow_pickle=False) as b:
        if set(a.files)!=keys or set(b.files)!=keys:raise ValueError('Incomplete late fields')
        for k in sorted(keys):
            x=a[k]
            if transform is not None:x=transform(x)
            y=b[k]
            if x.shape!=y.shape or not np.isfinite(x).all() or not np.isfinite(y).all():
                raise ValueError('Invalid paired field')
            error=max(error,float(np.max(abs(x-y))))
    return error


def qualify():
    import torch
    torch.set_num_threads(1);c=read(CONFIG);tests=read(HERE/'tests.json')
    if not tests['passed']:raise ValueError('Tests required')
    verify(dict(pins=tests['source_sha256']))
    records=[];begin=time.monotonic()
    for job in jobs(c):
        settings=Settings(**job['settings']);state=model.initialize(settings,job['stretch'])
        probe=prior.reference_probe(state,settings,job['dt'],c['cpu_gpu_steps'])
        gpu=model.GpuDoublet(state,settings);gpu.advance(4,job['dt']);torch.cuda.synchronize()
        start=time.monotonic();gpu.advance(c['benchmark_steps'],job['dt']);torch.cuda.synchronize()
        rate=(time.monotonic()-start)/c['benchmark_steps']
        start=time.monotonic();observation=model.observe(state,settings,0.)
        json.dumps(prior.native(observation),allow_nan=False)
        records.append(dict(key=job['key'],shape=list(state.shape),**probe,
            seconds_per_gpu_step=rate,observation_seconds=time.monotonic()-start))
        print(records[-1],flush=True)
        del gpu,state
    passed=all(x['field_error']<=c['limits']['cpu_gpu_field'] and x['restart_error']==0 for x in records)
    binary=Path(model.library()._name)
    result=dict(passed=passed,cases=records,seconds=time.monotonic()-begin,completed_utc=now(),
        source_sha256={str(p):sha(p) for p in sources()},binary=str(binary),binary_sha256=sha(binary),
        torch=torch.__version__,cuda=torch.version.cuda,device=torch.cuda.get_device_name(0),tests_sha256=sha(HERE/'tests.json'))
    write(HERE/'qualification.json',result)
    if not passed:raise ValueError('Refined-grid qualification failed')
    return result


def prepare(root):
    c=read(CONFIG);panel=jobs(c);q=read(HERE/'qualification.json');tests=read(HERE/'tests.json')
    if not q['passed'] or not tests['passed'] or q['tests_sha256']!=sha(HERE/'tests.json'):raise ValueError('Qualification required')
    verify(dict(pins=q['source_sha256']));verify(dict(pins=tests['source_sha256']))
    source=Path(c['source_root']);manifest_path=REPO/c['source_manifest'];manifest=read(manifest_path)
    pins={str(p):sha(p) for p in [*sources(),HERE/'tests.json',HERE/'qualification.json',manifest_path]}
    for name,wanted in manifest['files'].items():
        path=source/name
        if sha(path)!=wanted:raise ValueError('Accepted source changed: '+name)
        pins[str(path)]=wanted
    old=read(source/'protocol.json');verify(old);report=read(source/'review.json')
    if not report['complete'] or not report['numerical_passed'] or not report['physical']['candidate_qualified']:
        raise ValueError('Coarse source must be accepted')
    old_jobs={x['key']:x for x in old['jobs']}
    for job in panel:
        settings=dict(job['settings']);settings['dx']=.014
        previous=old_jobs[job['source_key']]
        if settings!=previous['settings'] or job['dt']!=previous['dt'] or job['stretch']!=previous['stretch']:
            raise ValueError('Physical controls differ')
        folder=source/'cases'/job['source_key'];r=read(folder/'result.json')
        if not r['complete'] or not r['numerical_passed']:raise ValueError('Source case unaccepted')
        for name,digest in r['artifacts'].items():
            if sha(folder/name)!=digest:raise ValueError('Source artifact changed')
            pins[str(folder/name)]=digest
    # Existing pins are frozen; no old file is modified or relabelled.
    pins.update(old['pins']);pins[q['binary']]=q['binary_sha256'];verify(dict(pins=pins))
    root.mkdir(parents=True,exist_ok=False);(root/'cases').mkdir()
    write(root/'protocol.json',dict(schema=c['schema'],created_utc=now(),config=c,jobs=panel,pins=pins,
        qualification=q,new_developmental_histories=0))
    write(root/'status.json',dict(state='prepared',completed=[],total=len(panel),updated_utc=now()))


def assess(root):
    p=read(root/'protocol.json');verify(p);c=p['config'];limits=c['limits'];panel=jobs(c)
    if panel!=p['jobs']:raise ValueError('Job manifest differs')
    times=np.arange(steps(c['end'],c['interval'])+1)*c['interval']
    keys={f'p{k:04d}' for k,t in enumerate(times) if t>=c['end']-c['late_window']-1e-9}
    paths=[];meshes=[];histories={};source_physical=[]
    for job in panel:
        folder=root/'cases'/job['key'];result=read(folder/'result.json');settings=Settings(**job['settings'])
        if result['job']!=job or not result['complete']:raise ValueError('Incomplete/mismatched case')
        for name,digest in result['artifacts'].items():
            if sha(folder/name)!=digest:raise ValueError('Output hash changed')
        history,late=late_history(folder,c);histories[job['key']]=late
        with np.load(folder/'late_fields.npz',allow_pickle=False) as data:
            if set(data.files)!=keys:raise ValueError('Incomplete field clock')
            for k in sorted(keys):
                i=int(k[1:]);obs=model.observe(data[k],settings,times[i])
                if obs!=history[i]:raise ValueError('Saved-field reconstruction differs')
        gates=prior.checks(history,limits);phys=prior.physical(history,c,job['stretch'])
        if gates!=result['checks'] or phys!=result['physical']:raise ValueError('Worker assessment differs')
        probe=result['endpoint_reference']
        numerical=all(gates.values()) and probe['field_error']<=limits['cpu_gpu_field'] and probe['restart_error']<=limits['restart_field']
        paths.append(dict(key=job['key'],numerical_passed=numerical,physical=phys,endpoint_reference=probe))
        source=Path(c['source_root'])/'cases'/job['source_key'];old_history,old_late=late_history(source,c)
        source_physical.append(prior.physical(old_history,c,job['stretch']))
        comp=prior.compare(late,old_late,limits,'mesh')
        ell=max(float(np.max(abs(np.array(a['ellipticity'])-b['ellipticity']))) for a,b in zip(late,old_late))
        error=field_difference(folder/'late_fields.npz',source/'late_fields.npz',keys,
            lambda x:coarse_sample(x,settings,replace(settings,dx=.014)))
        comp.update(key=job['key'],field_difference=error,ellipticity_difference=ell)
        comp['passed']=bool(comp['passed'] and comp['angle_qualified'] and error<=limits['mesh_field'] and ell<=limits['mesh_ellipticity'])
        meshes.append(comp)
    paired=[];restoration=[]
    for a in panel:
        for b in panel:
            kind=None
            if a['stretch']==b['stretch'] and a['clock']=='coarse' and b['clock']=='fine':kind='paired'
            elif a['clock']==b['clock'] and a['stretch']==1 and b['stretch']>1:kind='restoration'
            if kind:
                result=prior.compare(histories[a['key']],histories[b['key']],limits,kind)
                error=field_difference(root/'cases'/a['key']/'late_fields.npz',root/'cases'/b['key']/'late_fields.npz',keys)
                result.update(left=a['key'],right=b['key'],field_difference=error)
                result['passed']=bool(result['passed'] and result['angle_qualified'] and error<=limits[kind+'_field'])
                (paired if kind=='paired' else restoration).append(result)
    if tuple(map(len,[paths,meshes,paired,restoration]))!=(4,4,2,2):raise ValueError('Panel incomplete')
    numerical=all(x['numerical_passed'] for x in paths) and all(x['passed'] for x in paired)
    physical=all(x['stationary'] and x['intact'] and x['angle_resolved'] and x.get('ellipticity_return',True)
        and x.get('angle_spread_return',True) for x in [*[r['physical'] for r in paths],*source_physical])
    restored=all(x['passed'] for x in restoration)
    report=dict(complete=True,numerical_passed=numerical,mesh_passed=all(x['passed'] for x in meshes),
        physical_passed=physical,restoration_passed=restored,paths=paths,mesh=meshes,paired=paired,restoration=restoration,
        mesh_qualified=bool(numerical and physical and restored and all(x['passed'] for x in meshes)),
        protocol_sha256=sha(root/'protocol.json'),new_developmental_histories=0,reviewed_utc=now())
    verify(p);return prior.native(report)


def run(root):
    import torch
    torch.set_num_threads(1);start=time.monotonic();completed=[]
    with (root/'coordinator.lock').open('a+') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        p=read(root/'protocol.json');verify(p);q=p['qualification'];total=len(p['jobs'])
        if read(root/'status.json')['state']!='prepared':raise ValueError('No implicit restart')
        if torch.cuda.get_device_name(0)!=q['device'] or torch.__version__!=q['torch'] or torch.version.cuda!=q['cuda'] or sha(model.library()._name)!=q['binary_sha256']:
            raise ValueError('Qualified GPU environment changed')
        try:
            for job in p['jobs']:
                write(root/'status.json',dict(state='running',active=job['key'],completed=completed,total=total,updated_utc=now()),replace=True)
                result=prior.worker(root,job,p['config']);completed.append(job['key'])
                print(job['key'],result['seconds'],result['numerical_passed'],flush=True)
            write(root/'status.json',dict(state='auditing',completed=completed,total=total,updated_utc=now()),replace=True)
            report=assess(root);write(root/'review.json',report)
            write(root/'status.json',dict(state='complete',completed=completed,total=total,numerical_passed=report['numerical_passed'],
                mesh_qualified=report['mesh_qualified'],seconds=time.monotonic()-start,updated_utc=now()),replace=True)
        except Exception:
            write(root/'failure.json',dict(traceback=traceback.format_exc(),updated_utc=now()))
            write(root/'status.json',dict(state='failed',completed=completed,total=total,updated_utc=now()),replace=True)
            raise


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('action',choices=['qualify','prepare','run','assess'])
    parser.add_argument('--root',type=Path,default=Path(read(CONFIG)['root']));args=parser.parse_args()
    if args.action=='qualify':qualify()
    elif args.action=='prepare':prepare(args.root)
    elif args.action=='run':run(args.root)
    else:print(json.dumps(assess(args.root),indent=2))
