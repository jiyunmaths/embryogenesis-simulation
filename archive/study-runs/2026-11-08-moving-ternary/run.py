"""Registered alpha=1 moving-junction panel; original sources remain pinned."""
import argparse,json,hashlib,os,sys,time,traceback,platform
from concurrent.futures import ProcessPoolExecutor,as_completed
from datetime import datetime,timezone
from pathlib import Path
HERE=Path(__file__).resolve().parent;REPO=HERE.parents[2];sys.path.insert(0,str(REPO))
import numpy as np
from scipy.ndimage import map_coordinates
from embryo import moving_ternary as model
from embryo import junction_ternary as material
from embryo import interface_contact_reference as reference
CONFIG=REPO/'docs/moving_ternary_config.json'
PRIOR=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/junction-ternary-20261108/local-precision')


def now():return datetime.now(timezone.utc).isoformat()
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,data):
    p=Path(p);tmp=p.with_suffix(p.suffix+'.tmp');tmp.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n');tmp.replace(p)
def verify(pins):
    for p,h in pins.items():
        if sha(p)!=h:raise ValueError('Source changed: '+p)
def count(duration,dt):
    n=round(duration/dt)
    if abs(n*dt-duration)>1e-10:raise ValueError('Nonintegral clock')
    return n

def jobs(c):
    return [dict(key=f'dx{dx:g}_seed{seed:g}_dt{dt:g}',dx=dx,seed=seed,dt=dt) for dx in c['spacings'] for seed in c['seeds'] for dt in c['clocks']]

def sources():
    prior=read(PRIOR/'protocol.json');verify(prior['pins'])
    if not read(PRIOR/'report.json')['all_passed'] or read(PRIOR/'status.json')['state']!='complete':
        raise ValueError('Passing ternary precision audit required')
    for name,digest in read(PRIOR/'artifacts.json').items():
        if sha(PRIOR/name)!=digest:raise ValueError('Prior precision artifact changed')
    paths=[Path(p) for p in prior['pins']]
    paths += [PRIOR/name for name in ['protocol.json','report.json','artifacts.json','status.json']]
    paths += [Path(__file__).resolve(),CONFIG,REPO/'docs/moving_ternary.md',
              REPO/'embryo/moving_ternary.py',REPO/'tests/test_moving_ternary.py',
              REPO/'tests/test_moving_ternary_workflow.py']
    return sorted(set(paths))


def probe(u,j,c):
    s=model.tensions();x,y=model.coordinates(j['dx']);fixed=x*x+y*y>=c['radius']**2
    actual,_=model.advance(u,s,j['dx'],c['delta'],j['dt'],8,fixed)
    expected=u.copy()
    for _ in range(8):
        _,f=material.energy_force(expected,s,j['dx'],c['delta'],1.);v=reference.rate(expected,f);v[:,fixed]=0
        expected+=j['dt']*v
    half,_=model.advance(u,s,j['dx'],c['delta'],j['dt'],4,fixed)
    restarted,_=model.advance(half.copy(),s,j['dx'],c['delta'],j['dt'],4,fixed)
    en,fn=model.energy_force(u,s,j['dx'],c['delta'])
    er,fr=material.energy_force(u,s,j['dx'],c['delta'],1.)
    return dict(energy_error=abs(en-er),force_error=float(np.max(abs(fn-fr))),field_error=float(np.max(abs(actual-expected))),restart_error=float(np.max(abs(actual-restarted))))


def qualify():
    import numba
    c=read(CONFIG);records=[]
    for j in jobs(c):
        u,fixed,_=model.initialize(j['dx'],c['delta'],j['seed'],c['radius']);r=probe(u,j,c)
        start=time.monotonic();model.advance(u,model.tensions(),j['dx'],c['delta'],j['dt'],200,fixed)
        records.append(dict(key=j['key'],**r,seconds_per_step=(time.monotonic()-start)/200))
    passed=all(max(x['energy_error'],x['force_error'],x['field_error'])<=c['limits']['reference'] and x['restart_error']==0 for x in records)
    q=dict(passed=passed,cases=records,source_sha256={str(p):sha(p) for p in sources()},created_utc=now(),python=platform.python_version(),numpy=np.__version__,numba=numba.__version__)
    if (HERE/'qualification.json').exists():raise ValueError('Preserve existing qualification')
    write(HERE/'qualification.json',q)
    print(json.dumps({k:v for k,v in q.items() if k!='source_sha256'},indent=2))
    if not passed:raise ValueError('Reference qualification failed')


def prepare(root):
    c=read(CONFIG);q=read(HERE/'qualification.json');verify(q['source_sha256'])
    if not q['passed']:raise ValueError('Passing qualification required')
    for j in jobs(c):
        count(c['interval'],j['dt']);count(c['end'],j['dt'])
    root.mkdir(parents=True,exist_ok=False);(root/'cases').mkdir()
    pins={**q['source_sha256'],str(HERE/'qualification.json'):sha(HERE/'qualification.json')}
    write(root/'protocol.json',dict(config=c,jobs=jobs(c),pins=pins,qualification=q,created_utc=now()))
    write(root/'status.json',dict(state='prepared',completed=[],failed=[],total=8,updated_utc=now()))


def physical(history,c,initial_peak,maximum_peak,dx):
    lim=c['limits'];late=[x for x in history if x['time']>=5.-1e-10];first,last=history[0],history[-1]
    bands=[0,1] if dx==min(c['spacings']) else [0]
    resolved=all(x['center_resolved'] and all(x['tangents'][i]['resolved'] for i in bands) for x in late)
    angle=max(float(np.max(abs(np.array(x['tangents'][i]['angles'])-x['expected_angles']))) for x in late for i in bands) if resolved else None
    band_difference=max(float(np.max(abs(np.array(x['tangents'][0]['angles'])-x['tangents'][1]['angles']))) for x in late) if resolved and len(bands)==2 else None
    displacement=float(np.linalg.norm(np.array(last['center'])-first['center']))
    ratio=last['distance_to_sharp']/first['distance_to_sharp']
    seed=initial_peak>0
    peak_ratio=maximum_peak/initial_peak if seed else None
    final_peak_ratio=last['extra_phase_peak']/initial_peak if seed else None
    initial_integral=first['extra_phase_integral']
    final_integral_ratio=last['extra_phase_integral']/initial_integral if seed else None
    integral_growth=max(x['extra_phase_integral'] for x in history)/initial_integral if seed else None
    local_energy=(True if seed else all(x['local']['applicable'] and x['local']['minimum_slope_density']>=lim['local_slope'] for x in late))
    local_growth=(True if seed else all(x['local']['applicable'] and x['local']['growth_resolved'] and x['local']['maximum_growth_coefficient']<=lim['local_growth'] for x in late))
    extra=(maximum_peak<=lim['absent_phase'] if not seed else
           peak_ratio<=lim['seed_growth'] and integral_growth<=lim['seed_growth'] and
           final_peak_ratio<=lim['seed_final_ratio'] and final_integral_ratio<=lim['seed_final_ratio'])
    gates=dict(resolved=resolved,moved=displacement>=lim['minimum_displacement'],
               position=last['distance_to_sharp']<=lim['sharp_position'] and ratio<=lim['position_error_ratio'],
               stationary=max(x['phase_rate'] for x in late)<=lim['late_rate'],
               angles=bool(resolved and angle<=lim['sharp_angle']),
               tangent_bands=bool(resolved and (len(bands)==1 or band_difference<=lim['tangent_band_difference'])),
               extra_phase=bool(extra),local_energy=bool(local_energy),local_growth=bool(local_growth))
    return dict(gates=gates,passed=all(gates.values()),displacement=displacement,position_error_ratio=ratio,
                final_distance=last['distance_to_sharp'],late_max_rate=max(x['phase_rate'] for x in late),
                late_max_angle_error=angle,late_max_band_difference=band_difference,
                peak_growth_ratio=peak_ratio,final_peak_ratio=final_peak_ratio,
                recorded_integral_growth_ratio=integral_growth,final_integral_ratio=final_integral_ratio,
                local_applicable=not seed,required_bands=bands)


def worker(root,j,c):
    import numba
    numba.set_num_threads(1);start=time.monotonic();folder=root/'cases'/j['key'];folder.mkdir(exist_ok=False)
    p=read(root/'protocol.json');verify(p['pins'])
    try:
        u,fixed,_=model.initialize(j['dx'],c['delta'],j['seed'],c['radius']);original=u[:,fixed].copy();initial_peak=float(u[3].max());maximum_peak=initial_peak
        initial_energy=model.energy_force(u,model.tensions(),j['dx'],c['delta'])[0]
        history=[dict(time=0.,energy=initial_energy,**model.observe(u,j['dx'],c['delta'],c['radius']))];fields={'p0000':u.copy()};maximum_simplex=0.;maximum_increase=0.;minimum=float(u.min())
        write(folder/'status.json',dict(state='running',time=0.,seconds=0.,updated_utc=now()))
        for k in range(1,count(c['end'],c['interval'])+1):
            u,stats=model.advance(u,model.tensions(),j['dx'],c['delta'],j['dt'],count(c['interval'],j['dt']),fixed)
            t=k*c['interval'];maximum_increase=max(maximum_increase,float(stats[1]));maximum_simplex=max(maximum_simplex,float(stats[2]));minimum=min(minimum,float(stats[3]));maximum_peak=max(maximum_peak,float(stats[4]))
            if not np.array_equal(u[:,fixed],original):raise ValueError('Boundary changed')
            row=dict(time=t,energy=float(stats[0]),**model.observe(u,j['dx'],c['delta'],c['radius']));history.append(row)
            if abs(t-round(t))<1e-10 or t>=5:fields[f'p{k:04d}']=u.copy()
            write(folder/'status.json',dict(state='running',time=t,end=c['end'],energy=row['energy'],extra_phase_peak=row['extra_phase_peak'],phase_rate=row['phase_rate'],seconds=time.monotonic()-start,updated_utc=now()))
        endpoint=probe(u,j,c);verify(p['pins'])
        gates=dict(simplex=maximum_simplex<=c['limits']['simplex'],bounds=minimum>=0,energy=maximum_increase<=c['limits']['energy_increase']*max(1.,initial_energy),reference=max(endpoint['energy_error'],endpoint['force_error'],endpoint['field_error'])<=c['limits']['reference'],restart=endpoint['restart_error']==0)
        result=dict(complete=True,job=j,numerical_gates=gates,numerical_passed=all(gates.values()),physical=physical(history,c,initial_peak,maximum_peak,j['dx']),endpoint_reference=endpoint,
            initial_extra_peak=initial_peak,maximum_extra_peak=maximum_peak,maximum_simplex_error=maximum_simplex,maximum_energy_increase=maximum_increase,minimum_phase=minimum,seconds=time.monotonic()-start)
        write(folder/'history.json',history);np.savez_compressed(folder/'fields.npz',**fields)
        result['artifacts']={name:sha(folder/name) for name in ['history.json','fields.npz']};write(folder/'result.json',result)
        write(folder/'status.json',dict(state='complete',time=c['end'],seconds=time.monotonic()-start,updated_utc=now()))
        return j['key'],True
    except Exception:
        if 'u' in locals():np.savez_compressed(folder/'failure_last_completed_interval.npz',u=u)
        if 'history' in locals():write(folder/'partial_history.json',history)
        write(folder/'failure.json',dict(traceback=traceback.format_exc(),updated_utc=now()))
        write(folder/'status.json',dict(state='failed',seconds=time.monotonic()-start,updated_utc=now()))
        return j['key'],False


def compare(a,b,ha,hb,root,c,kind):
    lim=c['limits'];late_a=[x for x in ha if x['time']>=5];late_b=[x for x in hb if x['time']>=5]
    bands=[0,1] if kind=='paired' and a['dx']==min(c['spacings']) else [0]
    resolved=all(x['center_resolved'] and all(x['tangents'][i]['resolved'] for i in bands) for x in late_a+late_b)
    position=max(float(np.linalg.norm(np.array(x['center'])-y['center'])) for x,y in zip(late_a,late_b))
    angle=max(float(np.max(abs(np.array(x['tangents'][i]['angles'])-y['tangents'][i]['angles']))) for x,y in zip(late_a,late_b) for i in bands) if resolved else None
    with np.load(root/'cases'/a['key']/'fields.npz') as aa,np.load(root/'cases'/b['key']/'fields.npz') as bb:
        error=0.
        for k in range(20,25):
            left=aa[f'p{k:04d}'];right=bb[f'p{k:04d}']
            if kind=='mesh':
                x,y=model.coordinates(b['dx']);coords=np.array([(x+.5)/a['dx']-.5,(y+.5)/a['dx']-.5])
                if coords.min()<0 or coords.max()>left.shape[1]-1:raise ValueError('Extrapolation forbidden')
                left=np.array([map_coordinates(p,coords,order=1,mode='nearest') for p in left])
            error=max(error,float(np.max(abs(left-right))))
    passed=resolved and error<=lim[kind+'_field'] and position<=lim[kind+'_position'] and angle<=lim[kind+'_angle']
    return dict(left=a['key'],right=b['key'],kind=kind,field_error=error,position_difference=position,angle_difference=angle,passed=bool(passed))


def precision_probe(u,j,c,obs):
    import importlib.util
    path=REPO/'archive/study-reviews/2026-11-08-junction-ternary/precision_audit.py'
    spec=importlib.util.spec_from_file_location('moving_ternary_precision',path)
    audit_module=importlib.util.module_from_spec(spec);spec.loader.exec_module(audit_module)
    index=tuple(obs['local']['worst_index']);measure=j['dx']**2
    _,force=material.energy_force(u,model.tensions(),j['dx'],c['delta'],1.)
    expected=float((force[3,index[0],index[1]]-np.sum(u[:3,index[0],index[1]]*force[:3,index[0],index[1]]))*measure)
    mp,energy=audit_module.local_energy(u,index,model.tensions(),j['dx'],c['delta'],1.)
    fractions=u[:3,index[0],index[1]]
    scale=min(1.,float(np.min(fractions[fractions>0])))
    mp.dps=max(70,60+2*int(mp.ceil(-mp.log10(mp.mpf(scale)))))
    e0=energy(mp.mpf(0));direct=mp.diff(energy,mp.mpf(0));probes=[];estimates=[]
    for exponent in range(5,12):
        eta=mp.mpf(scale)*mp.mpf(10)**(-exponent);e=energy(eta);e2=energy(2*eta)
        estimate=(-3*e0+4*e-e2)/(2*eta);estimates.append(estimate)
        probes.append(dict(relative_exponent=exponent,amplitude=mp.nstr(eta,24),
                           derivative=float(estimate),derivative_mp=mp.nstr(estimate,30),
                           energy_change=float(e-e0),energy_change_mp=mp.nstr(e-e0,30)))
    tolerance=mp.mpf(1e-12)*measure+mp.mpf(1e-4)*abs(expected);floor=-mp.mpf(1e-8)*measure
    checks=[direct]+estimates[-2:]
    passed=all(x>=floor and abs(x-expected)<=tolerance for x in checks) and abs(checks[-1]-checks[-2])<=tolerance
    return dict(index=list(index),expected_slope=expected,mp_derivative=float(direct),
                mp_derivative_string=mp.nstr(direct,30),amplitude_scale=scale,digits=mp.dps,
                tolerance=float(tolerance),probes=probes,passed=bool(passed))


def audit(root):
    p=read(root/'protocol.json');verify(p['pins']);c=p['config'];panel=p['jobs'];histories={};paths=[];precision=[]
    for j in panel:
        folder=root/'cases'/j['key'];r=read(folder/'result.json');h=read(folder/'history.json')
        if not r['complete'] or r['job']!=j or len(h)!=25 or [x['time'] for x in h]!=[k*.25 for k in range(25)]:raise ValueError('Incomplete path')
        for name,digest in r['artifacts'].items():
            if sha(folder/name)!=digest:raise ValueError('Artifact changed')
        with np.load(folder/'fields.npz',allow_pickle=False) as data:
            if set(data.files)!={f'p{k:04d}' for k in [0,4,8,12,16,20,21,22,23,24]}:raise ValueError('Saved clock incomplete')
            for key in data.files:
                obs=model.observe(data[key],j['dx'],c['delta'],c['radius']);index=int(key[1:])
                if any(obs[k]!=h[index][k] for k in obs):raise ValueError('Saved readout mismatch')
                if j['seed']==0 and index>=20:
                    precision.append(dict(job=j,time=index*.25,**precision_probe(data[key],j,c,obs)))
        if physical(h,c,r['initial_extra_peak'],r['maximum_extra_peak'],j['dx'])!=r['physical']:raise ValueError('Physical gate mismatch')
        paths.append(dict(key=j['key'],numerical_passed=r['numerical_passed'],physical=r['physical']));histories[j['key']]=h
    comparisons=[]
    for a in panel:
        for b in panel:
            if a['seed']!=b['seed']:continue
            if a['dx']==b['dx'] and a['dt']==2*b['dt']:kind='paired'
            elif a['dt']==b['dt'] and a['dx']*2==b['dx']:kind='mesh'
            else:continue
            comparisons.append(compare(a,b,histories[a['key']],histories[b['key']],root,c,kind))
    if len(paths)!=8 or len(comparisons)!=8:raise ValueError('Incomplete comparisons')
    if len(precision)!=20:raise ValueError('Incomplete precision panel')
    numerical=all(x['numerical_passed'] for x in paths) and all(x['passed'] for x in comparisons)
    precision_passed=all(x['passed'] for x in precision)
    return dict(complete=True,paths=paths,comparisons=comparisons,precision_checks=precision,precision_passed=precision_passed,numerical_passed=numerical,physical_passed=all(x['physical']['passed'] for x in paths),
        moving_junction_qualified=numerical and precision_passed and all(x['physical']['passed'] for x in paths),developmental_integration_allowed=False,new_developmental_histories=0,reviewed_utc=now())


def run(root):
    import fcntl
    start=time.monotonic();p=read(root/'protocol.json');verify(p['pins']);done=[];failed=[]
    with (root/'coordinator.lock').open('a+') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if read(root/'status.json')['state']!='prepared':raise ValueError('No implicit restart')
        write(root/'status.json',dict(state='running',completed=done,failed=failed,total=8,updated_utc=now()))
        with ProcessPoolExecutor(max_workers=p['config']['workers']) as pool:
            futures=[pool.submit(worker,root,j,p['config']) for j in p['jobs']]
            for f in as_completed(futures):
                key,okay=f.result();(done if okay else failed).append(key)
                write(root/'status.json',dict(state='running',completed=done,failed=failed,total=8,seconds=time.monotonic()-start,updated_utc=now()))
                print(key,'complete' if okay else 'FAILED',flush=True)
        if failed:
            write(root/'status.json',dict(state='failed',completed=done,failed=failed,total=8,seconds=time.monotonic()-start,updated_utc=now()));return
        write(root/'status.json',dict(state='auditing',completed=done,failed=[],total=8,updated_utc=now()))
        review=audit(root);write(root/'review.json',review)
        write(root/'status.json',dict(state='complete',completed=done,failed=[],total=8,seconds=time.monotonic()-start,numerical_passed=review['numerical_passed'],physical_passed=review['physical_passed'],precision_passed=review['precision_passed'],moving_junction_qualified=review['moving_junction_qualified'],updated_utc=now()))
        print(json.dumps(read(root/'status.json'),indent=2),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['qualify','prepare','run','audit']);parser.add_argument('--root',type=Path,default=Path(read(CONFIG)['root']));a=parser.parse_args()
    if a.action=='qualify':qualify()
    elif a.action=='prepare':prepare(a.root)
    elif a.action=='run':
        try:run(a.root)
        except Exception:
            write(a.root/'failure.json',dict(traceback=traceback.format_exc(),updated_utc=now()))
            write(a.root/'status.json',dict(state='failed',updated_utc=now()));raise
    else:print(json.dumps(audit(a.root),indent=2))
