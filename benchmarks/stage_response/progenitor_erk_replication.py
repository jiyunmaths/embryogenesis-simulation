"""Prospective held-out replication of one ERK reading at the frozen 2% operating point."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response import progenitor_erk_reading as sensor
from benchmarks.stage_response.progenitor_snapshot_refinement import tight
from benchmarks.stage_response.progenitor_fold_forecast import BASE, ROOT, digest, save

noise = sensor.noise
model = sensor.snapshot.parent
STUDY = '2026-11-23-progenitor-erk-replication'
LAUNCH = ROOT/'archive/study-launches'/STUDY
REVIEW = ROOT/'archive/study-reviews'/STUDY
OUTPUT = BASE/'progenitor-erk-replication-v1'
IDS = range(72,432)
ARMS = ('matched','marker','assigned','shuffled')
PRE = np.arange(0.,601.,5.)
T = sensor.T


def write_arrays(path, values):
    tmp = path.with_suffix('.part')
    with tmp.open('wb') as f:
        np.savez_compressed(f, **values)
    tmp.replace(path)


def forecast(history):
    initial,start,assigned = model.prepare(history)
    pool = model.pool_for(assigned)
    pre = model.integrate(pool,start,PRE,'LSODA')
    state = pre[-1,:-3].reshape(-1,4)
    f0 = float(pre[-1,-3])
    roster = model.classify(state)
    keep = model.operations(roster).get('N',np.empty(0,int))
    tags = np.flatnonzero(roster=='C')
    tag_ix = np.flatnonzero(roster[keep]=='C')
    arrays = dict(initial=initial,start=start,assigned=assigned,adapted=pre[-1],roster=roster,
                  keep=keep,tags=tags,t=T,history=history)
    audits=[]
    if keep.size:
        if not np.array_equal(keep[tag_ix],tags):
            raise ValueError('Depletion removed a tag')
        p,l = model.model.params(),model.model.ligand()
        pp,ll = np.array([p[k] for k in noise.P_NAMES]), np.array([l[k] for k in noise.L_NAMES])
        nd,nc = noise.DRAWS,len(keep)
        arrays.update(markers=np.empty((nd,nc,2)),ligand=np.empty(nd),raw_erk=np.empty((nd,nc)),
                      permutation=np.empty((nd,nc),int),fixed=np.empty((nd,len(T))))
        for arm in ARMS:
            arrays[f'{arm}_wave']=np.empty((nd,len(T)))
            arrays[f'{arm}_gain']=np.empty((nd,nc))
            arrays[f'{arm}_calls']=np.empty((nd,len(tags)),np.uint8)
            arrays[f'{arm}_end']=np.empty((nd,nc,2))
        for j in range(nd):
            noisy,ligand = noise.observe(state[:,:2],f0,.02,'joint',history,j)
            markers = noisy[keep]
            reading = sensor.observe(state[:,3],.02,history,j)[keep]
            perm = sensor.permute_within_class(model.classify(markers),history,j)
            arrays['markers'][j],arrays['ligand'][j],arrays['raw_erk'][j]=markers,ligand,reading
            arrays['permutation'][j]=perm
            arrays['fixed'][j]=sensor.snapshot.fixed_source(markers[:,1],ligand,l)
            matched,_=sensor.gain_from_reading(markers,ligand,reading,p)
            inferred,_=sensor.snapshot.infer_gains(markers,ligand,p)
            shuffled,_=sensor.gain_from_reading(markers,ligand,reading[perm],p)
            for arm,gain in zip(ARMS,(matched,inferred,assigned[keep],shuffled),strict=True):
                path=noise.integrate(markers,ligand,gain,pp,ll)
                arrays[f'{arm}_wave'][j]=path[:,-1]
                arrays[f'{arm}_gain'][j]=gain
                arrays[f'{arm}_calls'][j],_=noise.calls(path,gain,tag_ix)
                arrays[f'{arm}_end'][j]=path[-1,:-1].reshape(-1,2)
                if history in (72,73,74) and j==0:
                    audits.append(dict(arm=arm,**noise.check_solver(path,markers,ligand,gain,tag_ix,p,l,pp,ll)))
    file=OUTPUT/'forecast'/f'h{history}.npz'
    write_arrays(file,arrays)
    return dict(history=history,feasible=bool(keep.size),tags=len(tags),sha256=digest(file),audits=audits)


def full_comparison(start, assigned, saved_roster, keep, solver):
    full=model.pool_for(assigned)
    preds,paths,checks=[],[],[]
    roster_ok=True
    for method in ('LSODA','Radau'):
        pre=solver(full,start,PRE,method)
        labels=model.classify(pre[-1,:-3].reshape(-1,4))
        roster_ok &= np.array_equal(labels,saved_roster) and np.array_equal(model.operations(labels).get('N'),keep)
        pool,y=model.arm_start(pre[-1],assigned,keep)
        post=solver(pool,y,T,method)
        checks.extend((model.quality(full,pre,start),model.quality(pool,post,y)))
        preds.append(pre)
        paths.append(post)
    pre_err=float(np.max(abs(preds[0][:,:-2]-preds[1][:,:-2])/full.units))
    path_err=float(np.max(abs(paths[0][:,:-2]-paths[1][:,:-2])/pool.units))
    settled=all(model.valid_window(pool,path[a:b]) for path in paths for a,b in ((460,481),(500,521)))
    labels=[model.classify(path[-1,:-3].reshape(-1,4)) for path in paths]
    agree=np.array_equal(*labels)
    budget=max(r['budget'] for r in checks)
    slack=max(r['slack'] for r in checks)
    good=bool(roster_ok and agree and settled and max(pre_err,path_err)<=1e-6 and max(budget,slack)<=1e-9)
    return paths,dict(ok=good,pre_error=pre_err,path_error=path_err,roster=bool(roster_ok),agreement=agree,
                      settled=settled,budget=budget,slack=slack)


def reference(history):
    with np.load(OUTPUT/'forecast'/f'h{history}.npz') as data:
        start,assigned,roster,keep=(data[k] for k in ('start','assigned','roster','keep'))
    if not keep.size:
        return dict(history=history,feasible=False)
    paths,first=full_comparison(start,assigned,roster,keep,model.integrate)
    refined=None
    if not first['ok']:
        paths,refined=full_comparison(start,assigned,roster,keep,tight)
    file=OUTPUT/'reference'/f'h{history}.npz'
    write_arrays(file,dict(t=T,keep=keep,lsoda=paths[0],radau=paths[1]))
    return dict(history=history,feasible=True,sha256=digest(file),original=first,refined=refined,
                ok=(refined or first)['ok'])


def verify_stage(stage):
    pins=LAUNCH/'registration_pins.json'
    manifest=json.loads((OUTPUT/f'{stage}_seal.json').read_text())
    if manifest['registration']!=digest(pins) or [r['history'] for r in manifest['files']]!=list(IDS):
        raise ValueError('Manifest cohort or registration mismatch')
    for r in manifest['files']:
        if 'sha256' in r and digest(OUTPUT/stage/f'h{r["history"]}.npz')!=r['sha256']:
            raise ValueError(f'Changed {stage} file')
    return manifest['files']


def run(stage,workers):
    pins=LAUNCH/'registration_pins.json'
    if any(digest(ROOT/k)!=v for k,v in json.loads(pins.read_text())['files'].items()):
        raise ValueError('Registered files changed')
    registration=digest(pins)
    if stage=='forecast':
        OUTPUT.mkdir(exist_ok=True)
        stamp=OUTPUT/'registration.json'
        if not stamp.exists():
            save(stamp,dict(registration=registration))
    else:
        verify_stage('forecast')
    if json.loads((OUTPUT/'registration.json').read_text())['registration']!=registration:
        raise ValueError('Conflicting run in output folder')
    if (OUTPUT/f'{stage}_seal.json').exists():
        raise FileExistsError(f'{stage} is sealed')
    folder=OUTPUT/stage
    folder.mkdir(exist_ok=True)
    def completed(h):
        entry=folder/f'h{h}.json'
        if not entry.exists():
            return False
        r=json.loads(entry.read_text())
        if r['history']!=h or ('sha256' in r and digest(folder/f'h{h}.npz')!=r['sha256']):
            raise ValueError('Incomplete or changed checkpoint')
        return True
    pending=[h for h in IDS if not completed(h)]
    work=forecast if stage=='forecast' else reference
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for record in pool.map(work,pending):
            save(folder/f'h{record["history"]}.json',record)
    files=[json.loads((folder/f'h{h}.json').read_text()) for h in IDS]
    save(OUTPUT/f'{stage}_seal.json',dict(files=files,registration=registration))
    print(stage,'sealed for',len(files),'histories',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=('forecast','reference'))
    parser.add_argument('--workers',type=int,default=8)
    args=parser.parse_args()
    run(args.stage,args.workers)
