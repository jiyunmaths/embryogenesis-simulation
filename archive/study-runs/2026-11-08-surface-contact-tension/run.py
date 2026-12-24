"""Pinned, bounded CPU screen of independently controlled interfacial costs."""
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict
from datetime import datetime, timezone
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import sys
import time
import traceback

HERE=Path(__file__).resolve().parent
REPO=HERE.parents[2]
sys.path.insert(0,str(REPO))
import numpy as np
from embryo.surface_contact_screen import Settings, initialize, advance, arguments, observe, planar_check

CONFIG=REPO/'docs/surface_contact_tension_config.json'


def now(): return datetime.now(timezone.utc).isoformat()


def read(path):
    def bad(value): raise ValueError('Nonfinite JSON: '+value)
    return json.loads(Path(path).read_text(),parse_constant=bad)


def write(path,value):
    path=Path(path)
    temporary=path.with_suffix(path.suffix+'.tmp')
    with temporary.open('x') as stream:
        stream.write(json.dumps(value,indent=2,allow_nan=False)+'\n')
    temporary.replace(path)


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()


def verify(p):
    for name,wanted in p['pins'].items():
        if sha(name)!=wanted: raise ValueError('Pinned input changed: '+name)


def steps(duration,dt):
    value=duration/dt
    if duration<=0 or abs(value-round(value))>1e-8:
        raise ValueError('Duration must land on the physical clock')
    return round(value)


def jobs(c):
    if (c['gains']!=[1.,2.,4.] or c['preparations']!=['tangent','cap'] or
        c['spacings']!=[.014,.0105] or c['clocks']!={'coarse':.0009375,'fine':.00046875}):
        raise ValueError('Registered panel changed')
    result=[]
    for gain in c['gains']:
        for preparation in c['preparations']:
            for dx in c['spacings']:
                for clock,dt in c['clocks'].items():
                    settings=Settings(dx=dx,free_gain=gain,**{name:c[name] for name in
                        ('radius','epsilon','radial_extent','axial_half_extent','volume_stiffness','mobility')})
                    settings.validate()
                    if dt*settings.mobility*max(settings.coefficients)*settings.epsilon**2/dx**2 > .25:
                        raise ValueError('Explicit diffusion bound exceeded')
                    steps(c['end'],dt); steps(c['interval'],dt); steps(c['late_window'],c['interval'])
                    result.append(dict(key=f'f{gain:g}_{preparation}_dx{dx:g}_{clock}',
                        preparation=preparation,clock=clock,dt=dt,settings=asdict(settings)))
    return result


def path_checks(history,limits):
    return dict(finite=all(np.isfinite([o['energy'],o['projected_rate'],o['volume_error']]).all() for o in history),
        volume=max(o['volume_error'] for o in history)<=limits['volume'],
        boundary=max(o['boundary_occupancy'] for o in history)<=limits['boundary_occupancy'],
        simplex=max(o['simplex_error'] for o in history)<=limits['simplex'],
        nonnegative=min(o['minimum_phase'] for o in history)>=-limits['negative_phase'],
        energy=max(np.diff([o['energy'] for o in history]),default=0)<=limits['sampled_energy_increase'])


def physical(history,c):
    limits=c['limits']
    late=[o for o in history if o['time']>=c['end']-c['late_window']-1e-9]
    intact=all(o['core_components']==[1,1] and min(o['core_fraction'])>=limits['minimum_core_fraction']
               and o['core_overlap']==0 for o in history)
    stationary=max(o['projected_rate'] for o in late)<=limits['stationary_projected_rate']
    return dict(intact_interiors=intact,stationary=stationary,
                late_max_projected_rate=max(o['projected_rate'] for o in late),
                angle_resolved=all(o['cap']['resolved'] for o in late))


def prepare(root):
    c=read(CONFIG)
    tests=read(HERE/'tests.json')
    if not tests['passed']: raise ValueError('Passing tests required')
    for path,digest in tests['source_sha256'].items():
        if sha(path)!=digest: raise ValueError('Tested source changed: '+path)
    root.mkdir(parents=True,exist_ok=False)
    (root/'cases').mkdir()
    files=[CONFIG,REPO/'docs/surface_contact_tension.md',REPO/'embryo/surface_contact_screen.py',
        REPO/'tests/test_surface_contact_screen.py',REPO/'tests/test_surface_contact_workflow.py',
        HERE/'run.py',HERE/'tests.json']
    p=dict(schema=c['schema'],created_utc=now(),config=c,jobs=jobs(c),
        pins={str(path):sha(path) for path in files},
        environment=dict(python=sys.version,numpy=np.__version__),new_developmental_histories=0)
    write(root/'protocol.json',p)
    write(root/'status.json',dict(state='prepared',completed=[],total=len(p['jobs']),updated_utc=now()))
    return p


def worker(root,job,c):
    root=Path(root); start=time.monotonic()
    p=read(root/'protocol.json'); verify(p)
    out=root/'cases'/job['key']; out.mkdir(exist_ok=False)
    settings=Settings(**job['settings'])
    state=initialize(settings,job['preparation'])
    observations=[]; saved={}
    n=steps(c['end'],c['interval'])
    chunk=steps(c['interval'],job['dt'])
    for sample in range(n+1):
        t=sample*c['interval']
        observations.append(observe(state,settings,t))
        if t>=c['end']-c['late_window']-1e-9:
            saved[f'p{sample:04d}']=state.copy()
        write(out/'progress.json',dict(time=t,end=c['end'],seconds=time.monotonic()-start,
            key=job['key'],updated_utc=now()))
        # Preserve the failing history if a numerical gate fails; no adaptive rescue.
        gates=path_checks(observations,c['limits'])
        if not all(gates.values()):
            write(out/'history.json',observations)
            write(out/'failure.json',dict(time=t,checks=gates))
            raise ValueError('Numerical path failed: '+job['key']+' '+str(gates))
        if sample<n: state=advance(state,chunk,job['dt'],*arguments(settings))
    write(out/'history.json',observations)
    np.savez_compressed(out/'late_fields.npz',**saved)
    verify(p)
    result=dict(key=job['key'],complete=True,numerical_passed=all(gates.values()),checks=gates,
        physical=physical(observations,c),seconds=time.monotonic()-start,job=job,
        artifacts={name:sha(out/name) for name in ('history.json','late_fields.npz')})
    write(out/'result.json',result)
    return result


def compare(left,right,limits,kind):
    separation=max(abs(a['separation_over_radius']-b['separation_over_radius']) for a,b in zip(left,right))
    volume=max(float(np.max(abs(np.array(a['volumes'])/b['volumes']-1))) for a,b in zip(left,right))
    agreement=all(a['cap']['resolved']==b['cap']['resolved'] for a,b in zip(left,right))
    both=all(a['cap']['resolved'] and b['cap']['resolved'] for a,b in zip(left,right))
    angle=max(abs(a['cap']['angle_degrees']-b['cap']['angle_degrees']) for a,b in zip(left,right)) if both else None
    if kind=='clock': sl,al=limits['paired_separation_over_radius'],limits['paired_angle_degrees']
    elif kind=='mesh': sl,al=limits['mesh_separation_over_radius'],limits['mesh_angle_degrees']
    else: sl,al=limits['common_separation_over_radius'],limits['paired_angle_degrees']
    passed=separation<=sl and agreement and (angle is None or angle<=al)
    if kind=='clock': passed=passed and volume<=limits['paired_volume_relative']
    return dict(passed=bool(passed),separation_difference_over_radius=separation,
        relative_volume_difference=volume,angle_difference_degrees=angle,
        angle_resolution_agrees=agreement,angle_qualified=both)


def assess(root):
    root=Path(root); p=read(root/'protocol.json'); verify(p)
    c=p['config']; limits=c['limits']; histories={}; states={}; results={}
    late_start=c['end']-c['late_window']; paths=[]
    for job in p['jobs']:
        out=root/'cases'/job['key']; result=read(out/'result.json')
        for name,wanted in result['artifacts'].items():
            if sha(out/name)!=wanted: raise ValueError('Saved output changed')
        history=read(out/'history.json'); settings=Settings(**job['settings'])
        expected_times=np.arange(steps(c['end'],c['interval'])+1)*c['interval']
        if len(history)!=len(expected_times) or not np.allclose([o['time'] for o in history],expected_times,rtol=0,atol=1e-12):
            raise ValueError('Incomplete observation clock')
        with np.load(out/'late_fields.npz',allow_pickle=False) as data:
            fields={name:data[name].copy() for name in data.files}
        expected_keys={f'p{k:04d}' for k,t in enumerate(expected_times) if t>=late_start-1e-9}
        if set(fields)!=expected_keys: raise ValueError('Incomplete late fields')
        reconstructed=[]
        for key,state in sorted(fields.items()):
            index=int(key[1:]); obs=observe(state,settings,expected_times[index])
            # Same deterministic float64 operations must reproduce saved metrics.
            if obs!=history[index]: raise ValueError('Saved-field observation mismatch: '+job['key'])
            reconstructed.append(obs)
        checks=path_checks(history,limits)
        phys=physical(history,c)
        if result['checks']!=checks or result['physical']!=phys:
            raise ValueError('Worker gate mismatch')
        paths.append(dict(key=job['key'],numerical_passed=all(checks.values()),physical=phys))
        histories[job['key']]=reconstructed; states[job['key']]=fields; results[job['key']]=result
    clock=[]; spatial=[]; common=[]
    for a in p['jobs']:
        for b in p['jobs']:
            sa,sb=a['settings'],b['settings']
            kind=None
            if sa==sb and a['preparation']==b['preparation'] and a['clock']=='coarse' and b['clock']=='fine': kind='clock'
            elif a['clock']==b['clock']=='fine' and a['preparation']==b['preparation'] and sa['free_gain']==sb['free_gain'] and sa['dx']>sb['dx']: kind='mesh'
            elif sa==sb and a['clock']==b['clock']=='fine' and a['preparation']=='tangent' and b['preparation']=='cap': kind='common'
            if kind is None: continue
            comparison=compare(histories[a['key']],histories[b['key']],limits,kind)
            comparison.update(left=a['key'],right=b['key'])
            if kind in ('clock','common'):
                error=max(float(np.max(abs(states[a['key']][k]-states[b['key']][k]))) for k in states[a['key']])
                comparison['field_difference']=error
                bound=limits['paired_field'] if kind=='clock' else limits['common_field']
                comparison['passed']=comparison['passed'] and error<=bound
            {'clock':clock,'mesh':spatial,'common':common}[kind].append(comparison)
    if (len(paths),len(clock),len(spatial),len(common))!=(24,12,6,6):
        raise ValueError('Comparison counts changed')
    trends=[]; angle_targets=[]
    for job in p['jobs']:
        if job['clock']!='fine': continue
        cset=Settings(**job['settings']); obs=histories[job['key']][-1]
        expected=float(2*np.degrees(np.arccos(cset.tensions['alpha'])))
        measured=obs['cap']['angle_degrees']
        error=abs(measured-expected) if measured is not None else None
        angle_targets.append(dict(key=job['key'],expected=expected,measured=measured,
            error_degrees=error,passed=error is not None and error<=limits['angle_vs_sharp_limit_degrees']))
        if cset.free_gain!=1: continue
        partner=next(b for b in p['jobs'] if b['clock']=='fine' and b['preparation']==job['preparation']
            and b['settings']['dx']==cset.dx and b['settings']['free_gain']==4)
        other=histories[partner['key']][-1]
        delta=other['cap']['angle_degrees']-measured if measured is not None and other['cap']['angle_degrees'] is not None else None
        separation=other['separation_over_radius']-obs['separation_over_radius']
        trends.append(dict(left=job['key'],right=partner['key'],angle_increase=delta,
            separation_change_over_radius=separation,passed=delta is not None and delta>=limits['compaction_angle_increase_degrees'] and separation<0))
    numerical=all(x['numerical_passed'] for x in paths) and all(x['passed'] for x in clock+spatial)
    intact=all(x['physical']['intact_interiors'] for x in paths)
    report=dict(complete=True,numerical_passed=numerical,paths=paths,clock_comparisons=clock,
        mesh_comparisons=spatial,common_preparations=common,angle_targets=angle_targets,trends=trends,
        physical=dict(intact_interiors=intact,all_stationary=all(x['physical']['stationary'] for x in paths),
            all_common_preparations=all(x['passed'] for x in common),
            all_sharp_angle_agreement=all(x['passed'] for x in angle_targets),
            qualified_compaction_direction=numerical and intact and all(x['passed'] for x in trends)),
        new_developmental_histories=0,reviewed_utc=now(),protocol_sha256=sha(root/'protocol.json'))
    verify(p)
    return report


def run(root):
    root=Path(root); start=time.monotonic()
    with (root/'coordinator.lock').open('a+') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        p=read(root/'protocol.json'); verify(p); c=p['config']; completed=[]
        if read(root/'status.json')['state']!='prepared': raise ValueError('Refuse implicit restart')
        try:
            write(root/'status.json',dict(state='planar_checks',completed=[],total=24,updated_utc=now()))
            planar=[dict(gain=gain,**planar_check(Settings(free_gain=gain),dx,pair))
                for gain in c['gains'] for dx in c['spacings'] for pair in ((0,1),(0,2))]
            passed=all(x['relative_error']<=c['limits']['planar_energy_relative'] and
                x['third_phase_peak']<=c['limits']['planar_third_phase'] for x in planar)
            write(root/'planar.json',dict(passed=passed,cases=planar))
            if not passed: raise ValueError('Planar material gate failed')
            write(root/'status.json',dict(state='running',completed=[],total=24,updated_utc=now()))
            with ProcessPoolExecutor(max_workers=c['workers']) as pool:
                futures={pool.submit(worker,str(root),job,c):job for job in p['jobs']}
                for future in as_completed(futures):
                    result=future.result(); completed.append(result['key'])
                    print(result['key'],round(result['seconds'],2),'seconds',flush=True)
                    write(root/'status.json',dict(state='running',completed=completed,total=24,
                        elapsed_seconds=time.monotonic()-start,updated_utc=now()))
            write(root/'status.json',dict(state='auditing',completed=completed,total=24,updated_utc=now()))
            review=assess(root); write(root/'review.json',review)
            write(root/'status.json',dict(state='complete',completed=completed,total=24,
                numerical_passed=review['numerical_passed'],physical=review['physical'],
                elapsed_seconds=time.monotonic()-start,updated_utc=now()))
        except Exception:
            write(root/'failure.json',dict(traceback=traceback.format_exc(),updated_utc=now()))
            write(root/'status.json',dict(state='failed',completed=completed,total=24,updated_utc=now()))
            raise


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=['prepare','run','assess'])
    parser.add_argument('--root',type=Path,default=Path(read(CONFIG)['root']))
    args=parser.parse_args()
    if args.action=='prepare': prepare(args.root)
    elif args.action=='run': run(args.root)
    else: print(json.dumps(assess(args.root),indent=2))
