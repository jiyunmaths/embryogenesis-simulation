"""Experimental target realization, then additive contact-transport calibration."""
from dataclasses import asdict,replace
import argparse,fcntl,importlib.util,json,sys,time,traceback
from pathlib import Path
HERE=Path(__file__).resolve().parent;REPO=HERE.parents[2];sys.path.insert(0,str(REPO))
import numpy as np
from embryo import doublet_calibration as cal
from embryo.surface_contact_screen import Settings
from embryo import surface_contact_3d as model

def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path);mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod);return mod
base=load('calibration_base',REPO/'archive/study-runs/2026-11-08-surface-contact-3d/run.py')
mesh=load('calibration_mesh',REPO/'archive/study-runs/2026-11-08-surface-contact-mesh/run.py')
read,write,sha,verify,now,steps=base.read,base.write,base.sha,base.verify,base.now,base.steps
CONFIG=REPO/'docs/doublet_calibration_config.json'


def sources():return list(dict.fromkeys([*mesh.sources(),Path(__file__).resolve(),REPO/'embryo/doublet_calibration.py',REPO/'tests/test_doublet_calibration.py',REPO/'docs/doublet_calibration.md',CONFIG]))


def jobs(c):
    if c['spacings']!=[.014,.0105] or c['clocks']!={'coarse':.00046875,'fine':.000234375} or c['end']!=30.:raise ValueError('Registered panel changed')
    target=read(HERE/'experimental_target.json');result=[]
    for dx in c['spacings']:
        for clock,dt in c['clocks'].items():
            s=Settings(dx=dx,free_gain=target['free_gain']);s.validate()
            if dt*s.mobility*max(s.coefficients)*s.epsilon**2/dx**2>1/6:raise ValueError('Diffusion bound')
            for duration in [c['end'],c['interval'],c['late_window']]:steps(duration,dt)
            result.append(dict(key=f'target_dx{dx:g}_{clock}',gain=s.free_gain,stretch=1.,clock=clock,dt=dt,settings=asdict(s)))
    return result


def inputs():
    c=read(CONFIG);folder=Path(c['experimental_root']);manifest=read(folder/'download_manifest.json')
    for x in manifest['files']:
        if sha(x['file'])!=x['sha256']:raise ValueError('Experimental input changed')
    target=cal.experimental_target(folder/'41586_2024_7351_MOESM13_ESM.xlsx')
    target['source_manifest']=manifest;target['created_utc']=now()
    book=cal.workbook(folder/'41586_2024_7351_MOESM10_ESM.xlsx')
    target['published_pooled_endpoints']={label:{k:book['Fig1g'][i][k] for k in ['B','F','E','I']} for label,i in [('human_5_10h',3),('human_30_35h',4),('mouse_0_2h',8),('mouse_8_10h',9)]}
    volumes=cal.workbook(folder/'41586_2024_7351_MOESM15_ESM.xlsx')['ExtendedDataFig3e']
    target['length_scale_status']=dict(calibrated=False,header=volumes[1]['D'],min_numeric_volume=min(x['D'] for i,x in volumes.items() if i>1 and isinstance(x.get('D'),float)),
        reason='Literal x10^5 header puts every listed cell above published 49850 um^3 classification threshold despite both size classes; do not silently rescale. Curvature/volume pairing and stage-matched scale remain unresolved.')
    write(HERE/'experimental_target.json',target)
    print(json.dumps({k:target[k] for k in ['n_embryos','n_sessions','alpha','free_gain','alpha_bootstrap95','gain_bootstrap95','symmetric_angle','median_session_mean_angle','length_scale_status']},indent=2))


def qualify():
    import torch
    torch.set_num_threads(1);c=read(CONFIG);tests=read(HERE/'tests.json');verify(dict(pins=tests['source_sha256']))
    if not tests['passed']:raise ValueError('Passing tests required')
    records=[]
    for j in jobs(c):
        s=Settings(**j['settings']);p=model.initialize(s);probe=base.reference_probe(p,s,j['dt'],c['cpu_gpu_steps'])
        gpu=model.GpuDoublet(p,s);gpu.advance(4,j['dt']);torch.cuda.synchronize();start=time.monotonic()
        gpu.advance(100,j['dt']);torch.cuda.synchronize()
        records.append(dict(key=j['key'],**probe,seconds_per_step=(time.monotonic()-start)/100))
        print(records[-1],flush=True);del gpu,p
    passed=all(x['field_error']<=1e-10 and x['restart_error']==0 for x in records);binary=Path(model.library()._name)
    q=dict(passed=passed,cases=records,created_utc=now(),source_sha256={str(x):sha(x) for x in sources()},
        target_sha256=sha(HERE/'experimental_target.json'),tests_sha256=sha(HERE/'tests.json'),binary=str(binary),binary_sha256=sha(binary),
        torch=torch.__version__,cuda=torch.version.cuda,device=torch.cuda.get_device_name(0))
    write(HERE/'qualification.json',q)
    if not passed:raise ValueError('Actual-target qualification failed')


def prepare(root):
    c=read(CONFIG);q=read(HERE/'qualification.json');verify(dict(pins=q['source_sha256']))
    if not q['passed'] or q['target_sha256']!=sha(HERE/'experimental_target.json') or q['tests_sha256']!=sha(HERE/'tests.json'):raise ValueError('Qualification mismatch')
    pins={str(x):sha(x) for x in [*sources(),HERE/'experimental_target.json',HERE/'tests.json',HERE/'qualification.json']}
    target=read(HERE/'experimental_target.json')
    for x in target['source_manifest']['files']:pins[x['file']]=x['sha256']
    for source in map(Path,c['accepted_roots']):
        p=read(source/'protocol.json');verify(p);pins.update(p['pins'])
        report=read(source/'review.json')
        if not report['numerical_passed'] or not (report.get('mesh_qualified') or report.get('physical',{}).get('candidate_qualified')):raise ValueError('Source unaccepted')
        for name in ['protocol.json','review.json','status.json']:pins[str(source/name)]=sha(source/name)
        for folder in sorted((source/'cases').glob('f2_*')):
            for name in ['result.json','history.json','late_fields.npz']:pins[str(folder/name)]=sha(folder/name)
    pins[q['binary']]=q['binary_sha256'];verify(dict(pins=pins))
    root.mkdir(parents=True,exist_ok=False);(root/'cases').mkdir()
    write(root/'protocol.json',dict(config=c,jobs=jobs(c),pins=pins,qualification=q,target=target,created_utc=now()))
    write(root/'status.json',dict(state='prepared',completed=[],total=4,updated_utc=now()))


def mechanical_audit(root):
    p=read(root/'protocol.json');verify(p);c=p['config'];lim=c['limits'];panel=jobs(c)
    if p['jobs']!=panel:raise ValueError('Panel mismatch')
    times=np.arange(steps(c['end'],c['interval'])+1)*c['interval'];keys={f'p{i:04d}' for i,t in enumerate(times) if t>=27-1e-9}
    histories={};paths=[];paired=[];grids=[]
    for j in panel:
        folder=root/'cases'/j['key'];r=read(folder/'result.json');s=Settings(**j['settings'])
        if r['job']!=j or not r['complete']:raise ValueError('Case mismatch')
        for name,digest in r['artifacts'].items():
            if sha(folder/name)!=digest:raise ValueError('Saved artifact changed')
        history,late=mesh.late_history(folder,c);histories[j['key']]=late
        with np.load(folder/'late_fields.npz',allow_pickle=False) as data:
            if set(data.files)!=keys:raise ValueError('Late clock incomplete')
            for key in sorted(keys):
                i=int(key[1:])
                if model.observe(data[key],s,times[i])!=history[i]:raise ValueError('Saved observation mismatch')
        gates=base.checks(history,lim);physical=base.physical(history,c,1.);probe=r['endpoint_reference']
        if gates!=r['checks'] or physical!=r['physical']:raise ValueError('Worker gate mismatch')
        residual=max(abs(x['cap']['angle_degrees']-p['target']['symmetric_angle']) for x in late) if physical['angle_resolved'] else None
        paths.append(dict(key=j['key'],numerical_passed=bool(all(gates.values()) and probe['field_error']<=1e-10 and probe['restart_error']==0),
            physical=physical,sharp_angle_max_residual=residual,sharp_angle_passed=residual is not None and residual<=8.,endpoint_angle=late[-1]['cap']['angle_degrees'],endpoint_reference=probe))
    for a in panel:
        for b in panel:
            kind=None
            if a['settings']['dx']==b['settings']['dx'] and a['clock']=='coarse' and b['clock']=='fine':kind='paired'
            if a['settings']['dx']==.0105 and b['settings']['dx']==.014 and a['clock']==b['clock']:kind='mesh'
            if kind:
                result=base.compare(histories[a['key']],histories[b['key']],lim,kind)
                transform=(lambda x:mesh.coarse_sample(x,Settings(**a['settings']),Settings(**b['settings']))) if kind=='mesh' else None
                error=mesh.field_difference(root/'cases'/a['key']/'late_fields.npz',root/'cases'/b['key']/'late_fields.npz',keys,transform)
                ell=max(float(np.max(abs(np.array(x['ellipticity'])-y['ellipticity']))) for x,y in zip(histories[a['key']],histories[b['key']]))
                result.update(left=a['key'],right=b['key'],field_difference=error,ellipticity_difference=ell)
                result['passed']=bool(result['passed'] and result['angle_qualified'] and error<=lim[kind+'_field'] and (kind!='mesh' or ell<=lim['mesh_ellipticity']))
                (grids if kind=='mesh' else paired).append(result)
    if list(map(len,[paths,paired,grids]))!=[4,2,2]:raise ValueError('Comparison panel incomplete')
    numerical=all(x['numerical_passed'] for x in paths) and all(x['passed'] for x in paired+grids)
    realized=numerical and all(x['sharp_angle_passed'] and x['physical']['stationary'] and x['physical']['intact'] for x in paths)
    return base.native(dict(numerical_passed=numerical,mechanical_realization_passed=realized,paths=paths,paired=paired,mesh=grids,
        independent_experimental_validation=False,reviewed_utc=now()))


def contact_audit(root):
    p=read(root/'protocol.json');verify(p);c=p['config'];screen=cal.manufactured_screen();cases=[]
    sources=[*map(Path,c['accepted_roots']),root]
    keys={f'p{i:04d}' for i in range(90,101)}
    for source in sources:
        protocol=read(source/'protocol.json')
        for j in protocol['jobs']:
            if source!=root and j['gain']!=2:continue
            folder=source/'cases'/j['key'];rows=[];s=Settings(**j['settings'])
            with np.load(folder/'late_fields.npz',allow_pickle=False) as fields:
                if set(fields.files)!=keys:raise ValueError('Contact field clock mismatch')
                for key in sorted(keys):
                    r=cal.contact_readout(fields[key],s);r['key']=key
                    r['azimuth_passed']=all(r[name]['resolved'] and r[name+'_128']['resolved'] and r[name]['area']>0 and abs(r[name+'_128']['area']/r[name]['area']-1)<=.01 for name in ['rim_half','dominance'])
                    r['exchange']=cal.exchange_check(r['overlap_area'],r['volumes'],r['separation'])
                    rows.append(r)
            cases.append(dict(source=str(source),key=j['key'],gain=j['gain'],stretch=j['stretch'],dx=s.dx,dt=j['dt'],rows=rows))
            print('contact',source.name,j['key'],flush=True)
    comparisons=[]
    for a in cases:
        for b in cases:
            if a['gain']!=b['gain'] or a['stretch']!=b['stretch']:continue
            kind=None
            if a['dx']==b['dx'] and abs(a['dt']/b['dt']-2)<1e-10:kind='clock'
            if a['dx']==.0105 and b['dx']==.014 and a['dt']==b['dt']:kind='mesh'
            if kind:
                errors={}
                for name in ['overlap_area','rim_half','dominance','cap_area']:
                    values=[]
                    for x,y in zip(a['rows'],b['rows']):
                        v=x[name]['area'] if isinstance(x[name],dict) else x[name];u=y[name]['area'] if isinstance(y[name],dict) else y[name]
                        if v is None or u is None or u<=0:values.append(None)
                        else:values.append(abs(v/u-1))
                    errors[name]=max(values) if all(x is not None for x in values) else None
                limit=.005 if kind=='clock' else .05
                comparisons.append(dict(left=a['source']+'/'+a['key'],right=b['source']+'/'+b['key'],kind=kind,relative_errors=errors,
                    passed={k:v is not None and v<=limit for k,v in errors.items()}))
    if len(cases)!=12 or len(comparisons)!=12:raise ValueError('Contact comparison panel incomplete')
    sharp=all(screen['sharp_area_passed'].values()) and all(screen['gap_passed'].values())
    numerical=screen['planar_passed'] and screen['exchange_passed'] and all(all(x['passed'].values()) for x in comparisons) and all(x['azimuth_passed'] and all(y['passed'] for y in x['exchange'].values()) for c in cases for x in c['rows'])
    verify(p)
    return base.native(dict(complete=True,manufactured=screen,cases=cases,comparisons=comparisons,numerical_reproducibility_passed=numerical,
        sharp_contact_calibration_passed=sharp,physical_permeability_calibrated=False,developmental_integration_allowed=False,reviewed_utc=now()))


def run(root):
    import torch
    torch.set_num_threads(1);start=time.monotonic();done=[]
    with (root/'coordinator.lock').open('a+') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);p=read(root/'protocol.json');verify(p);q=p['qualification']
        if read(root/'status.json')['state']!='prepared':raise ValueError('No implicit restart')
        if torch.__version__!=q['torch'] or torch.version.cuda!=q['cuda'] or torch.cuda.get_device_name(0)!=q['device'] or sha(model.library()._name)!=q['binary_sha256']:raise ValueError('Qualified environment changed')
        try:
            for j in p['jobs']:
                write(root/'status.json',dict(state='running',stage='mechanics',active=j['key'],completed=done,total=4,updated_utc=now()),replace=True)
                r=base.worker(root,j,p['config']);done.append(j['key']);print(j['key'],r['seconds'],flush=True)
            write(root/'status.json',dict(state='auditing',stage='mechanics',completed=done,total=4,updated_utc=now()),replace=True)
            mechanical=mechanical_audit(root);write(root/'mechanical_review.json',mechanical)
            if not mechanical['numerical_passed']:raise ValueError('Mechanical numerical qualification failed')
            write(root/'status.json',dict(state='auditing',stage='contact_transport',completed=done,total=4,updated_utc=now()),replace=True)
            contact=contact_audit(root);write(root/'contact_review.json',contact)
            write(root/'status.json',dict(state='complete',completed=done,total=4,mechanical_realization_passed=mechanical['mechanical_realization_passed'],
                contact_numerical_passed=contact['numerical_reproducibility_passed'],sharp_contact_passed=contact['sharp_contact_calibration_passed'],
                developmental_integration_allowed=False,seconds=time.monotonic()-start,updated_utc=now()),replace=True)
        except Exception:
            write(root/'failure.json',dict(traceback=traceback.format_exc(),updated_utc=now()))
            write(root/'status.json',dict(state='failed',completed=done,total=4,updated_utc=now()),replace=True);raise


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['inputs','qualify','prepare','run','mechanics','contact']);parser.add_argument('--root',type=Path,default=Path(read(CONFIG)['root']));a=parser.parse_args()
    if a.action=='inputs':inputs()
    elif a.action=='qualify':qualify()
    elif a.action=='prepare':prepare(a.root)
    elif a.action=='run':run(a.root)
    else:print(json.dumps(mechanical_audit(a.root) if a.action=='mechanics' else contact_audit(a.root),indent=2))
