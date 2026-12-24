"""Low-priority CPU review follow-up alongside the intact GPU cue study."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import fcntl
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import traceback

HERE=Path(__file__).resolve().parent
REPO=HERE.parents[2]
sys.path.insert(0,str(REPO))
CONFIG=REPO/'docs/review_followup_config.json'


def now(): return datetime.now(timezone.utc).isoformat()


def read(path): return json.loads(Path(path).read_text())


def write(path,value):
    import numpy as np
    def convert(x):
        if isinstance(x,np.ndarray):return convert(x.tolist())
        if isinstance(x,np.generic):return convert(x.item())
        if isinstance(x,dict):return {str(k):convert(v) for k,v in x.items()}
        if isinstance(x,(list,tuple)):return [convert(v) for v in x]
        return x
    path=Path(path);tmp=path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(convert(value),indent=2,allow_nan=False)+'\n');tmp.replace(path)


def sha(path):
    with Path(path).open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()


def verify(protocol):
    for path,digest in protocol['pinned_sha256'].items():
        if sha(path)!=digest:raise ValueError('Registered input changed: '+path)


def previous_code():
    launch=read(REPO/'docs/moving_identity_cue_launch.json')
    path=Path(launch['root'])/'protocol.json'
    if sha(path)!=launch['protocol_sha256']:raise ValueError('Previous protocol changed')
    p=read(path);checked=0
    for name,digest in p['pinned_sha256'].items():
        if Path(name).is_relative_to(REPO):
            if sha(name)!=digest:raise ValueError('Previous study code changed: '+name)
            checked+=1
    return dict(protocol=str(path),protocol_sha256=sha(path),unchanged_repository_pins=checked)


def source_paths(history,clock):
    base=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies')
    folder=base/'fresh-regulatory-pilot' if history==1201 else base/f'fresh-regulatory-h{history}'/'control'
    return folder,folder/f'h{history}_control_{clock}'


def snapshot(history,clock):
    import numpy as np
    base,folder=source_paths(history,clock)
    source=folder/'history.json';rows=read(source);protocol=read(base/'protocol.json')
    candidates=[(i,r) for i,r in enumerate(rows) if len(r['ids'])==32 and not r['dividing_ids']]
    if not candidates:raise ValueError('No intact 32-cell source')
    index,row=candidates[0];c=protocol['config']['chemistry']
    order=np.argsort(row['addresses']);raw=np.asarray(row['paths']['2']['amounts'],float)[0][:,order]
    error=np.asarray(row['paths']['2']['correction'],float)[0][:,order]
    amounts=np.asarray(raw.astype(np.longdouble)-error.astype(np.longdouble),dtype=float)
    v=np.asarray(row['volumes'],float)[order]
    represented=amounts/np.array([v,v,c['eta']*v])
    saved=np.asarray(row['paths']['2']['concentrations'],float)[0][:,order]
    if not np.allclose(represented,saved,rtol=1e-12,atol=0):raise ValueError('Source amount/concentration mismatch')
    final=rows[-1];endorder=[final['addresses'].index(row['addresses'][k]) for k in order]
    if abs(final['time']-24)>1e-12:raise ValueError('Missing original t24 observation')
    resultfile=folder/'result.json'
    result=read(resultfile)
    if result.get('passed') is not True:raise ValueError('Source online result failed')
    if result.get('files',{}).get('history.json')!=sha(source):raise ValueError('Source history hash differs from result')
    value=dict(time=row['time'],ids=[row['ids'][k] for k in order],
        addresses=[row['addresses'][k] for k in order],config=c,volumes=v.tolist(),
        conductance=np.asarray(row['conductance'])[np.ix_(order,order)].tolist(),
        secretion=np.asarray(row['q'])[order].tolist(),uptake=np.asarray(row['u'])[order].tolist(),
        amounts=amounts.tolist(),raw_amounts=raw.tolist(),correction=error.tolist(),
        source=dict(history_path=str(source),protocol_path=str(base/'protocol.json'),
            result_path=str(resultfile),source_history=history,source_clock=clock,observation_index=index),
        moving_t24=dict(time=final['time'],ids=[final['ids'][k] for k in endorder],
            profiles={t:np.asarray(a)[endorder].tolist() for t,a in final['profiles'].items()},
            concentrations=np.asarray(final['paths']['2']['concentrations'])[0][:,endorder].tolist()))
    return value,[source,resultfile,base/'protocol.json']


def prepare():
    c=read(CONFIG);root=Path(c['root'])
    if root.exists():raise FileExistsError(root)
    previous=previous_code();jobs=[];snapshots={};specs={};inputs=[]
    for history in (1201,1202,1203):
        for clock in ('fine','refined'):
            key=f'h{history}_{clock}';snapshots[key],files=snapshot(history,clock);inputs+=files
            jobs.append(dict(kind='phenotype',key=key,history=history,clock=clock,snapshot=f'snapshots/{key}.json'))
    mechanical=[]
    for kind,radius,grid in [('doublet',.4,120),('doublet',.2,120),('cube8',.4,120),('doublet',.2,160)]:
        preparation=f'{kind}_r{round(radius*100):03d}'
        for clock,dt in c['compaction']['clocks'].items():
            key=f'{preparation}_g{grid}_{clock}'
            spec=dict(c['compaction'],kind=kind,radius=radius,grid=grid,dt=dt,
                checks=dict(volume=.05,boundary=1e-8,clipping=0.,radius=4.))
            specs[key]=spec
            mechanical.append(dict(kind='compaction',key=key,preparation=preparation,radius=radius,grid=grid,
                clock=clock,spec=f'specs/{key}.json'))
    jobs+=mechanical
    # Commit the complete plan and its code before any new scientific integration.
    files=[CONFIG,REPO/'docs/review_followup.md',HERE/'tests.json',
        REPO/'archive/study-reviews/2026-11-06-claude-review-source/manifest.json',
        Path(previous['protocol'])]
    files+=list((REPO/'embryo').rglob('*.py'))+list(HERE.glob('*.py'))
    files+=list((REPO/'tests').glob('test_phenotype_screen.py'))
    files+=list((REPO/'tests').glob('test_compaction_benchmark.py'))
    files+=list((REPO/'tests').glob('test_review_followup.py'))
    archive=REPO/'archive/study-reviews/2026-11-06-claude-review-source'
    files+=list(archive.rglob('*.py'))+list(archive.rglob('*.log'))+list(archive.glob('review.md'))
    pins={str(Path(path).resolve()):sha(path) for path in sorted(set(files+inputs))}
    root.mkdir(parents=True)
    for folder in ('snapshots','specs','phenotype','compaction','engineering'):(root/folder).mkdir()
    for key,value in snapshots.items():
        path=root/'snapshots'/f'{key}.json';write(path,value);pins[str(path.resolve())]=sha(path)
    for key,value in specs.items():
        path=root/'specs'/f'{key}.json';write(path,value);pins[str(path.resolve())]=sha(path)
    p=dict(schema=1,created_utc=now(),config=c,jobs=jobs,pinned_sha256=pins,
        independent_histories=[1201,1202,1203],new_developmental_histories=0,
        expected_phenotype_integrations=528,expected_compaction_paths=8,
        previous_job=previous,scope='Acute frozen full/QS diagnostics and synthetic mechanical calibration; no fitted parameters')
    write(root/'protocol.json',p);write(root/'status.json',dict(state='prepared',updated_utc=now()))
    return root


def engineering(root):
    import resource
    from embryo.compaction_benchmark import make_case,advance,observe
    p=read(root/'protocol.json');verify(p);results=[]
    for kind in ('doublet','cube8'):
        job=next(j for j in p['jobs'] if j['kind']=='compaction' and j['preparation']==kind+'_r040' and j['clock']=='coarse')
        spec=read(root/job['spec']);started=time.monotonic();sim=make_case(spec);t0=time.monotonic()
        for _ in range(8):advance(sim)
        elapsed=time.monotonic()-t0;row=observe(sim)
        record=dict(kind=kind,steps=8,seconds=elapsed,seconds_per_step=elapsed/8,
            initialization_seconds=t0-started,max_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            field_finite=bool(__import__('numpy').isfinite(sim.phi).all()),clipping=sim.clipped_fraction,
            max_volume_error=row['max_volume_error'],boundary_occupancy=row['boundary_occupancy'])
        if not record['field_finite'] or record['clipping'] or record['max_volume_error']>=.05:raise FloatingPointError('Engineering quality failed')
        results.append(record);write(root/'engineering'/f'{kind}.json',record);del sim
    write(root/'engineering/result.json',dict(passed=True,probes=results,updated_utc=now()))


def compaction(root,key):
    from embryo.compaction_benchmark import run_case
    p=read(root/'protocol.json');verify(p)
    job=next(j for j in p['jobs'] if j['key']==key and j['kind']=='compaction')
    result=run_case(read(root/job['spec']),root/'compaction'/key)
    verify(p)
    print(json.dumps(dict(kind='compaction',job=key,passed=result['passed'],seconds=result['seconds'])),flush=True)


def run(root):
    root=Path(root);lock=(root/'coordinator.lock').open('w');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    p=read(root/'protocol.json');verify(p);previous_code();start=time.monotonic()
    if os.environ.get('CUDA_VISIBLE_DEVICES')!='':raise ValueError('CPU follow-up must hide all GPUs')
    env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1')
    jobs=p['jobs'];chem=[j for j in jobs if j['kind']=='phenotype'];mechanical=[j for j in jobs if j['kind']=='compaction']
    # Interleave categories so a chemistry screen and a mechanics path start together.
    ordered=[]
    for k in range(max(len(chem),len(mechanical))):
        if k<len(chem):ordered.append(chem[k])
        if k<len(mechanical):ordered.append(mechanical[k])
    completed=[];failed=[]
    try:
        write(root/'status.json',dict(state='engineering_probes',updated_utc=now()))
        subprocess.run([sys.executable,__file__,'engineering','--root',str(root)],env=env,check=True)
        def execute(job):
            if job['kind']=='phenotype':
                command=[sys.executable,str(HERE/'phenotype_worker.py'),'--root',str(root),'--key',job['key']]
            else:command=[sys.executable,__file__,'compaction','--root',str(root),'--key',job['key']]
            return job,subprocess.run(command,env=env,check=False).returncode
        with ThreadPoolExecutor(max_workers=p['config']['workers']) as pool:
            futures={pool.submit(execute,j):j for j in ordered}
            write(root/'status.json',dict(state='cpu_running',total=len(jobs),completed=[],failed=[],updated_utc=now()))
            for future in as_completed(futures):
                job,code=future.result()
                (completed if code==0 else failed).append(job['key'])
                write(root/'status.json',dict(state='cpu_running',total=len(jobs),completed=completed,failed=failed,
                    seconds=time.monotonic()-start,updated_utc=now()))
        verify(p);previous=previous_code()
        from assess import review
        result=review(root)
        write(root/'review.json',result)
        write(root/'status.json',dict(state='complete',passed=bool(result.get('passed',result.get('numerical_accepted',False))),
            completed=completed,failed=failed,seconds=time.monotonic()-start,previous_job=previous,updated_utc=now()))
    except Exception:
        write(root/'failure.json',dict(error=traceback.format_exc(),seconds=time.monotonic()-start,updated_utc=now()))
        write(root/'status.json',dict(state='failed',completed=completed,failed=failed,updated_utc=now()))
        raise


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run','engineering','compaction'])
    parser.add_argument('--root',type=Path);parser.add_argument('--key');args=parser.parse_args()
    if args.action=='prepare':print(prepare())
    elif args.action=='run':run(args.root)
    elif args.action=='engineering':engineering(args.root)
    else:compaction(args.root,args.key)
