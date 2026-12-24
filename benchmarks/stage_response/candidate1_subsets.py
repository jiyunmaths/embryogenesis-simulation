"""Paired, fixed-amplitude subset screen for the early coexistence of circuit marker states."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib
import itertools
import json
from pathlib import Path

import numba
import numpy as np
from numba import njit

from benchmarks.stage_response import commitment_speed as parent

ROOT = parent.H.REPO
STUDY = '2026-11-24-candidate1-subsets'
LAUNCH = ROOT/'archive/study-launches'/STUDY
REVIEW = ROOT/'archive/study-reviews'/STUDY
DATA = parent.H.OUTROOT/'candidate1-subsets-v1'
OLD = parent.H.OUTROOT/'commitment-speed-v1'
PROTOCOL = ROOT/'docs/candidate1_subsets_protocol.md'
PIN = LAUNCH/'registration_v2.json'
F = parent.candidate_factors()
NAMES = tuple(sorted(F))
FULL = (1<<len(NAMES))-1
ORDER = ('vsg1','vsg2','vsn1','vsn2','vsfr1','vsfr2','va','vin','kdg','kdn','kdfr',
         'Kag1','Kag2','Kig','Kin1','Kan','Kin2','Kafr','Kifr','Kd','Ka','Ki','vsf','Kaf','kdf','basal')
T = np.arange(97)/8
H24,H40 = 57,96
START = parent.start_point()
BOUNDS = parent.H.published_bounds(parent.H.params())
SEED = 20261201


def read(p):
    return json.loads(p.read_text())


def write(p,obj):
    p.parent.mkdir(parents=True,exist_ok=True)
    with p.open('x') as f:
        json.dump(obj,f,indent=2,allow_nan=False)
        f.write('\n')


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def named(mask):
    return [k for j,k in enumerate(NAMES) if mask & (1<<j)]


def parameters(mask):
    p,l = parent.modify({k:F[k] for k in named(mask)})
    assert [p[k] for k in ('r','s','q','u','v','w')]+[l['z']]==[3,4,4,3,4,4,4]
    return p,l


def register():
    pins = ROOT/'archive/study-launches/2026-11-24-commitment-speed/registration_pins.json'
    assert all(sha(ROOT/k)==v for k,v in read(pins)['files'].items())
    assert read(OLD/'result.json')['qualified'] and len(NAMES)==18
    files = [PROTOCOL,Path(__file__),Path(__file__).with_name('candidate1_subsets_audit.py'),
             pins,parent.CANDIDATES,OLD/'result.json',OLD/'cases/candidate1-b-main.npz',OLD/'cases/none-b-main.npz']
    write(PIN,dict(frozen_utc=datetime.now(timezone.utc).isoformat(),params=F,names=NAMES,
                   discovery_seed=parent.SEED,confirmation_seed=SEED,numba=numba.__version__,
                   inputs={str(p):sha(p) for p in files}))


def verify():
    for filename,h in read(PIN)['inputs'].items():
        if sha(Path(filename))!=h:
            raise ValueError('Input changed: '+filename)
    inherited=ROOT/'archive/study-launches/2026-11-24-commitment-speed/registration_pins.json'
    assert all(sha(ROOT/k)==v for k,v in read(inherited)['files'].items())


def streams(seed,n):
    # (history, step, cell, species), same PCG64 draw order as the original.
    fine=np.empty((n,9600,16,3))
    for h in range(n):
        for c in range(16):
            rng=np.random.default_rng([seed,7,h,c])
            fine[h,:,c]=rng.standard_normal((9600,3))
    gains=np.stack([parent.gain_vector('b',h,seed) for h in range(n)])
    return gains,fine,(fine[:,::2]+fine[:,1::2])/np.sqrt(2)


@njit(inline='always')
def hill4(x,k4):
    x2=x*x
    x4=x2*x2
    return x4/(k4+x4)


@njit(nogil=True)
def advance_history(params,x0,ligand,gain,noise,dt,stride):
    (vg1,vg2,vn1,vn2,vr1,vr2,va,vin,kg,kn,kr,ke,kgg,kng,ken,knn,kgn,
     kgr,knr,kd,ka,ki,vf,kf,kdf,basal)=params
    ke3,ken3=ke**3,ken**3
    kgg4,kng4,knn4,kgn4,kf4=kgg**4,kng**4,knn**4,kgn**4,kf**4
    x=np.empty((16,4))
    trace=np.empty((97,16,2))
    for c in range(16):
        x[c]=x0
        trace[0,c]=x0[:2]
    for step in range(noise.shape[0]):
        secreted=0.
        for c in range(16):
            g,n,r,e=x[c]
            e3=e*e*e
            pg=(vg1*e3/(ke3+e3)+vg2*hill4(g,kgg4))*(1-hill4(n,kng4))
            pn=(vn1*(1-e3/(ken3+e3))+vn2*hill4(n,knn4))*(1-hill4(g,kgn4))
            pr=vr2*g/(kgr+g)+vr1*(1-n/(knr+n))
            dg,dn,dr=kg*g,kn*n,kr*r
            de=gain[c]*va*r*ligand/(ligand+kd)*(1-e)/(ka+1-e)-vin*e/(ki+e)
            secreted+=basal+vf*hill4(n,kf4)
            x[c,0]=max(0.,g+dt*(pg-dg)+np.sqrt(dt*(pg+dg)/100.)*noise[step,c,0])
            x[c,1]=max(0.,n+dt*(pn-dn)+np.sqrt(dt*(pn+dn)/100.)*noise[step,c,1])
            x[c,2]=max(0.,r+dt*(pr-dr)+np.sqrt(dt*(pr+dr)/100.)*noise[step,c,2])
            x[c,3]=min(1.,max(0.,e+dt*de))
        ligand+=dt*(secreted/16-kdf*ligand)
        if (step+1)%stride==0:
            trace[(step+1)//stride]=x[:,:2]
    return trace


def run_arm(mask,gains,noise,level):
    p,l=parameters(mask)
    pars=p|l
    values=tuple(pars[k] for k in ORDER)
    dt=parent.H.FINE*(level+1)
    return np.stack([advance_history(values,START['state'],float(START['F']),g,z,dt,round(.125/dt))
                     for g,z in zip(gains,noise,strict=True)])


def classify(trace):
    return parent.classes(parent.H.params(),trace)


def score(cls):
    # Axes are history, time, cell.
    n=(cls==0).sum(-1)
    g=(cls==1).sum(-1)
    both=(n>=2)&(g>=2)
    return dict(at24=int(both[:,H24].sum()),at40=int(both[:,H40].sum()),
                joint=int((both[:,H24]&both[:,H40]).sum()),continuous=int(both[:,H24:H40+1].all(1).sum()),
                ever24=int(both[:,:H24+1].any(1).sum()),ever40=int(both.any(1).sum()),
                one_each=[int(((n[:,t]>0)&(g[:,t]>0)).sum()) for t in (H24,H40)],
                minority_sum=int(np.minimum(n,g)[:,[H24,H40]].sum()),
                classes=[[int((cls[:,t]==k).sum()) for k in range(4)] for t in (H24,H40)])


def parallel(masks,fn):
    with ThreadPoolExecutor(max_workers=4) as pool:
        return dict(zip(masks,pool.map(fn,masks),strict=True))


def anchor():
    gains,fine,coarse=streams(parent.SEED,24)
    audit={}
    for mask,name in [(0,'none'),(FULL,'candidate1')]:
        with np.load(OLD/'cases'/f'{name}-b-main.npz') as f:
            audit[name]=[]
            assert np.array_equal(f['times'][:97],T) and np.array_equal(f['gains'],gains)
            for lv,z in enumerate((fine,coarse)):
                trace=run_arm(mask,gains,z,lv).swapaxes(0,1)
                error=float(abs(trace-f['GN'][lv,:97]).max())
                mismatches=int(np.sum(classify(trace)!=f['cls'][lv,:97]))
                if error>=1e-5 or mismatches:
                    raise ValueError(f'Parent replay failed: {name}, {lv}, {error}, {mismatches}')
                audit[name].append(dict(max_error=error,class_mismatches=mismatches))
    return audit


def ranking(m,stats,hour,prefer_small=False):
    a,b=('at24','at40') if hour==24 else ('at40','at24')
    v=stats[m]
    return (-v[a],-v[b],-v['continuous'],-v['minority_sum'],m.bit_count() if prefer_small else 0,named(m))


def discovery():
    verify()
    DATA.mkdir(parents=True,exist_ok=True)
    if any(DATA.iterdir()):
        raise FileExistsError(f"Existing study data in {DATA}")
    checks=anchor()
    write(DATA/'parent_replay.json',checks)
    gains,fine,z=streams(parent.SEED,12)
    del fine
    stats={}
    def evaluate(m):
        return score(classify(run_arm(m,gains,z,1)))
    def add(masks):
        new=sorted(set(masks)-stats.keys())
        stats.update(parallel(new,evaluate))
    sizes={k:[sum(1<<i for i in s) for s in itertools.combinations(range(18),k)] for k in (1,2,3)}
    drops=[FULL^(1<<j) for j in range(18)]
    add([0,FULL,*drops,*sizes[1],*sizes[2]])
    print('Completed single changes, pairs and full-background deletions',flush=True)
    add(sizes[3])
    print('Completed all triples',flush=True)
    path=[FULL]
    while path[-1].bit_count()>1:
        options=[path[-1]^(1<<j) for j in range(18) if path[-1]&(1<<j)]
        add(options)
        path.append(min(options,key=lambda m:ranking(m,stats,24)))
    nom={}
    for k,options in sizes.items():
        for h in (24,40):
            nom[f'size{k}_h{h}']=min(options,key=lambda m:ranking(m,stats,h))
    compact=[m for m in path[1:] if stats[m]['at24']>=6 and stats[m]['at40']>=11]
    if compact:
        nom['smallest_joint_on_path']=min(compact,key=int.bit_count)
    for h in (24,40):
        nom[f'backward_h{h}']=min(path[1:],key=lambda m:ranking(m,stats,h,True))
    finalists={0,FULL,*drops,*sizes[1],*nom.values()}
    for m in nom.values():
        finalists.update(m^(1<<j) for j in range(18) if m&(1<<j))
    write(DATA/'discovery.json',dict(registration=sha(PIN),histories=12,stats=stats,path=path))
    slate=dict(discovery_sha256=sha(DATA/'discovery.json'),nominations=nom,masks=sorted(finalists),names=NAMES)
    write(DATA/'selection.json',slate)
    print(f'Froze {len(finalists)} confirmation arms after {len(stats)} distinct discovery arms',flush=True)


def confirm():
    verify()
    slate=read(DATA/'selection.json')
    assert sha(DATA/'discovery.json')==slate['discovery_sha256']
    dest=DATA/'confirmed'
    dest.mkdir(exist_ok=False)
    gains,fine,coarse=streams(SEED,48)
    # Warm the compiled kernel before worker threads enter it.
    run_arm(0,gains[:1],coarse[:1],1)
    def verify_arm(m):
        traces=[run_arm(m,gains,z,lv) for lv,z in enumerate((fine,coarse))]
        classes=np.stack([classify(v) for v in traces])
        if not all(np.isfinite(v).all() for v in traces):
            raise ValueError('Nonfinite trace')
        with (dest/f'{m}.npz').open('xb') as stream:
            np.savez_compressed(stream,cls=classes,markers_h0=np.stack([v[0] for v in traces]),
                markers_at_deadlines=np.stack([v[:,[H24,H40]] for v in traces]),times=T,gains=gains,mask=m)
        return [score(v) for v in classes]
    out=parallel(slate['masks'],verify_arm)
    write(DATA/'confirmation.json',dict(selection_sha256=sha(DATA/'selection.json'),seed=SEED,histories=48,stats=out))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=['register','discover','confirm'])
    action=parser.parse_args().action
    {'register':register,'discover':discovery,'confirm':confirm}[action]()
