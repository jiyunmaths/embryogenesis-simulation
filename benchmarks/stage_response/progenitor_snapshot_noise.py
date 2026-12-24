"""Paired observation error on the qualified pre-depletion snapshots."""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import warnings

import numpy as np
from numba import njit
from scipy.integrate import odeint, ODEintWarning, solve_ivp

from benchmarks.stage_response import progenitor_snapshot_forecast as parent
from benchmarks.stage_response.progenitor_fold_forecast import BASE, ROOT, digest, predict, save
from embryo.communication_formation import _rates, P_NAMES, L_NAMES

STUDY = '2026-11-23-progenitor-snapshot-noise'
LAUNCH = ROOT/'archive/study-launches'/STUDY
REVIEW = ROOT/'archive/study-reviews'/STUDY
SOURCE = BASE/parent.NAME
OUTPUT = BASE/'progenitor-snapshot-noise-v1'
IDS = parent.IDS
T = parent.T
DRAWS = 16
LEVELS = (0., .001, .0025, .005, .01, .02, .05, .1, .2)
BANDS = np.array(list('CNGO'))
CONDITIONS = ([('joint', c) for c in LEVELS] +
              [(source, c) for c in (.01,.05) for source in ('markers','ligand')])


def source_files(h):
    folder = SOURCE/f'h{h}'
    name = 'N-reference-refined.npz' if h == 57 else 'N-reference.npz'
    return folder/'forecast.npz', folder/name, folder/'truth_start.npz'


def manifest():
    parent.verify_seal(SOURCE)
    result = json.loads((parent.REVIEW/'refined_summary.json').read_text())
    if result['qualified_arms'] != 108 or not result['refinement']['ok']:
        raise ValueError('Parent reference not qualified')
    inputs = {str(f):digest(f) for h in IDS for f in source_files(h)}
    if inputs[str(source_files(57)[1])] != result['refinement']['sha256']:
        raise ValueError('History 57 reference mismatch')
    save(LAUNCH/'sources.json',inputs)


def observe(markers, ligand, cv, source, history, draw):
    rng = np.random.default_rng([2026112321,history,draw])
    sigma = np.sqrt(np.log1p(cv**2))
    def factors(z):
        return np.exp(sigma*z-.5*sigma*sigma)
    cells = markers*factors(rng.standard_normal(markers.shape))
    pool = ligand*factors(rng.standard_normal())
    if source == 'ligand':
        cells = markers.copy()
    if source == 'markers':
        pool = ligand
    return cells, float(pool)


@njit(cache=True)
def rhs(y, t, gains, p, l):
    """Same reduced balances as parent.reduced_rhs, compiled for repeated draws."""
    field = np.empty_like(y)
    flow = 0.
    f = y[-1]
    for i in range(len(gains)):
        g,n = y[2*i],y[2*i+1]
        r = (p[5]*g/(g+p[15])+p[4]*p[16]/(n+p[16]))/p[27]
        activation = gains[i]*p[6]*r*f/(f+p[19])
        a,b,c = p[26]-activation, activation*(1-p[18])-p[26]*(1+p[17]), activation*p[18]
        e = 2*c/(np.sqrt(b*b-4*a*c)-b)
        prod,loss,_,q = _rates((g,n,r,e),f,p,l)
        field[2*i], field[2*i+1] = prod[0]-loss[0],prod[1]-loss[1]
        flow += q
    field[-1] = flow/len(gains)-l[4]*f
    return field


def integrate(markers, f, gains, pp, ll, tight=False):
    options = dict(rtol=1e-12,atol=1e-14,hmax=3.) if tight else dict(rtol=1e-10,atol=1e-12,hmax=15.)
    with warnings.catch_warnings():
        warnings.simplefilter('error', ODEintWarning)
        path = odeint(rhs,np.r_[markers.ravel(),f],T,args=(gains,pp,ll),mxstep=20000,**options)
    if not np.isfinite(path).all() or path.min() < -1e-9:
        raise ValueError('Nonphysical noisy forecast')
    return path


def codes(labels):
    labels=np.asarray(labels)
    if not np.isin(labels,BANDS).all():
        raise ValueError('Unrecognized marker')
    return np.argmax(labels[...,None] == BANDS,axis=-1).astype('uint8')


def calls(path, gains, tag_ix):
    duration = [predict(T,path[:,-1],gains[j],16.)['duration'] for j in tag_ix]
    direct = parent.parent.classify(path[-1,:-1].reshape(-1,2))[tag_ix]
    return codes(duration),codes(direct)


def check_solver(path, m, f, gains, tag_ix, p, l, pp, ll):
    units = np.r_[np.tile(parent.parent.model.bounds(),len(m)), f]
    original = calls(path,gains,tag_ix)
    ref = parent.changing(m,f,gains,p,l,'Radau')
    def same(*paths):
        return all(all(np.array_equal(i,j) for i,j in zip(original,calls(v,gains,tag_ix))) for v in paths)
    err = float(np.max(abs(path-ref)/units))
    report = dict(error=err,refined=None,ok=bool(err<=1e-6 and same(ref)))
    if not report['ok']:
        better=integrate(m,f,gains,pp,ll,tight=True)
        result=solve_ivp(parent.reduced_rhs,(0.,T[-1]),np.r_[m.ravel(),f],method='Radau',
                         args=(gains,p,l),t_eval=T,rtol=1e-12,atol=1e-14,max_step=3.)
        if not result.success:
            raise RuntimeError(result.message)
        ref=result.y.T
        err2=float(np.max(abs(better-ref)/units))
        report.update(refined=err2,ok=bool(err2<=1e-6 and same(better,ref)))
    return report


def forecast_history(h):
    with np.load(source_files(h)[0]) as data:
        markers=data['markers']
        start=float(data['f0'])
        keep,roster=data['N_keep'],data['roster']
        clean_wave,clean_end=data['N_dynamic'],data['N_reduced'][-1]
        clean_gain=data['inferred'][keep]
    tags=np.flatnonzero(roster=='C')
    tag_ix=np.flatnonzero(roster[keep]=='C')
    assert np.array_equal(keep[tag_ix],tags)
    p,l=parent.parent.model.params(),parent.parent.model.ligand()
    pp,ll=np.array([p[k] for k in P_NAMES]),np.array([l[k] for k in L_NAMES])
    arrays=dict(keep=keep,tags=tags,t=T)
    audits=[]
    for i,(source,cv) in enumerate(CONDITIONS):
        ndraw=DRAWS if cv else 1
        waves=np.empty((ndraw,len(T)))
        fixed=np.empty((ndraw,len(T)))
        guesses=np.empty((ndraw,len(tags)),np.uint8)
        direct=np.empty_like(guesses)
        gains=np.empty((ndraw,len(roster)))
        boundary=np.empty(gains.shape,bool)
        readout=np.empty(gains.shape,np.uint8)
        snapshots=np.empty((ndraw,len(roster),2))
        for j in range(ndraw):
            m,f=observe(markers,start,cv,source,h,j)
            gain,edge=parent.infer_gains(m,f,p)
            path=integrate(m[keep],f,gain[keep],pp,ll)
            waves[j]=path[:,-1]
            fixed[j]=parent.fixed_source(m[keep,1],f,l)
            guesses[j],direct[j]=calls(path,gain[keep],tag_ix)
            gains[j],boundary[j],readout[j],snapshots[j]=gain,edge,codes(parent.parent.classify(m)),m
            if cv == 0:
                err=float(np.max(abs(waves[j]-clean_wave))/start)
                old=codes([predict(T,clean_wave,clean_gain[a],16.)['duration'] for a in tag_ix])
                old_direct=codes(parent.parent.classify(clean_end[:-1].reshape(-1,2))[tag_ix])
                if err>1e-6 or not np.array_equal(guesses[j],old) or not np.array_equal(direct[j],old_direct):
                    raise ValueError(f'Clean forecast mismatch h{h}: {err}')
                arrays['zero_error']=err
            if h in (36,57) and j==0:
                check=check_solver(path,m[keep],f,gain[keep],tag_ix,p,l,pp,ll)
                audits.append(dict(condition=i,**check))
        for key,value in (('wave',waves),('fixed',fixed),('duration',guesses),('direct',direct),
                          ('gain',gains),('boundary',boundary),('readout',readout),('markers',snapshots)):
            arrays[f'{key}{i}']=value
    file=OUTPUT/f'h{h}.npz'
    with file.with_suffix('.part').open('xb') as fh:
        np.savez_compressed(fh,**arrays)
    file.with_suffix('.part').replace(file)
    return dict(history=h,sha256=digest(file),checks=audits)


def run(workers):
    execution_pins=LAUNCH/'replay_pins.json'
    pins=json.loads(execution_pins.read_text())['files']
    if any(digest(ROOT/k)!=v for k,v in pins.items()):
        raise ValueError('Registration mismatch')
    for path,sha in json.loads((LAUNCH/'sources.json').read_text()).items():
        if digest(Path(path))!=sha:
            raise ValueError(f'Changed parent input {path}')
    OUTPUT.mkdir(exist_ok=False)
    with ProcessPoolExecutor(max_workers=workers) as exe:
        records=list(exe.map(forecast_history,IDS))
    save(OUTPUT/'seal.json',dict(files=records,registration=digest(LAUNCH/'registration_pins.json'),
                                 execution_pins=digest(execution_pins)))
    print('Sealed noisy forecasts for',len(records),'histories',flush=True)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('stage',choices=('inputs','forecast'))
    cli.add_argument('--workers',type=int,default=8)
    opts=cli.parse_args()
    if opts.stage=='inputs':
        manifest()
    else:
        run(opts.workers)
