"""Compare first-hour ERK duration forecasts in fixed-circuit histories and movies."""
import argparse
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import rankdata

from benchmarks.stage_response import sustained_erk_gata6 as movie
from benchmarks.stage_response.progenitor_circuit_erk_order import (
    BASE, DATA as ORDER, HALF, PARENT, ROOT, advance, marker_classes, sha, windows,
)
from embryo.progenitor_formation import production_bounds

REVIEW = ROOT/'archive/study-reviews/2026-11-23-circuit-sustained-erk'
PROTOCOL = ROOT/'docs/circuit_sustained_erk_protocol.md'
DATA = BASE/'circuit-sustained-erk-v1'/'first_hour.npz'
AGE = 50
FRAMES = np.array([*movie.TIMES,115])
LABELS = np.array(['EPI','PrE','DP','unclassified'])
SINGLE = ('one age',)
MOVIE_AUDIT = '9a190ab23db2fedd7f32239bb9242bea4a44551d9ca845f39f90780ca4a5196c'


def replay(path, *, age=AGE):
    manifest = PARENT/'manifest.json'
    reg = PARENT/'registration.json'
    before = ORDER/'snapshots.npz'
    if (sha(manifest)!='5f320327fa779671396c4f7427b6b31fefdef2d3516c2e07cef8f168ac5ff114'
            or sha(reg)!='8011c64a0176850860a00f743151e6686d8f8deed181a784792232f8d5e20dd8'
            or sha(before)!='3e01d8c439e31771c9b718c447e670794df87600bac34a4e153a4e41baae6001'):
        raise ValueError('Changed reference data')
    entries = json.loads(manifest.read_text())['files']
    cfg = json.loads(reg.read_text())
    fine = cfg['fine_step']
    steps = [fine,2*fine]
    exact_lags = np.log(2)*FRAMES[None,:]/(60*np.array(HALF)[:,None])
    lags = np.rint(exact_lags/steps[1])*steps[1]
    state = np.full((2,len(HALF),len(FRAMES),24,16,4),np.nan)
    ligand = np.full(state.shape[:-1],np.nan)
    max_error = np.zeros(2)
    if not isinstance(age,int) or not 1<=age<=cfg['noise_stop']-3:
        raise ValueError('Requested age must support three full noisy replay units')
    all_ids = []
    for b,batch in enumerate(cfg['batches']):
        ids = batch['ids']
        all_ids.extend(ids)
        parent = PARENT/f'batch-{b}.npz'
        if sha(parent)!=entries[parent.name]['sha256']:
            raise ValueError('Changed native batch')
        with np.load(parent) as data:
            if (list(data['ids'])!=ids or not np.array_equal(data['dt'],steps)
                    or not np.array_equal(data['times'],np.arange(1,201))):
                raise ValueError('Unexpected batch layout')
            # Select zero initial spread, Omega=100 and the shared ligand arm.
            x_reference = data['state'][:,[age-1,age,age+2],0,2,0]
            f_reference = data['ligand'][:,[age-1,age,age+2],0,2,0]
        rng = np.random.Generator(np.random.PCG64(batch['noise_seed']))
        _,increments = next(windows(rng,ids,fine,cfg['noise_stop'],ages=(age,)))
        for level,h in enumerate(steps):
            x = x_reference[level,0].copy()
            f = f_reference[level,0].copy()
            noise = increments if level==0 else (increments[::2]+increments[1::2])/np.sqrt(2)
            sample = defaultdict(list)
            for clock,ts in enumerate(lags):
                for j,lag in enumerate(ts):
                    sample[round(lag/h)].append((clock,j))
            for i in range(len(noise)+1):
                if i in (round(1/h),len(noise)):
                    checkpoint = 1 if i==round(1/h) else 2
                    err = max(abs(x-x_reference[level,checkpoint]).max(),abs(f-f_reference[level,checkpoint]).max())
                    if not np.isfinite(err) or err>1e-8:
                        raise ValueError(f'Native checkpoint mismatch at age {age}, elapsed time {i*h}')
                    max_error[level]=max(max_error[level],err)
                for clock,j in sample.get(i,()):
                    state[level,clock,j,ids] = x
                    ligand[level,clock,j,ids] = f
                if i<len(noise):
                    f = advance(x,f,cfg['parameters'],cfg['ligand_parameters'],h,noise[i])
    bounds = production_bounds(cfg['parameters'])
    if (sorted(all_ids)!=list(range(24)) or not np.isfinite(state).all() or state.min()<0
            or state[...,3].max()>1 or not np.isfinite(ligand).all() or ligand.min()<0):
        raise ValueError('Incomplete or nonphysical circuit paths')
    with np.load(before) as ref:
        np.testing.assert_array_equal(ref['times'][1:],lags[:,-1])
        np.testing.assert_array_equal(ref['half_lives'],HALF)
        np.testing.assert_array_equal(ref['bounds'],bounds)
        if age in ref['ages']:
            ai = list(ref['ages']).index(age)
            si = list(ref['spread']).index(0.)
            for name,array in [('state',state),('ligand',ligand)]:
                for c in range(len(HALF)):
                    for j,source in [(0,0),(-1,c+1)]:
                        np.testing.assert_allclose(array[:,c,j],ref[name][:,ai,source,si],rtol=0,atol=1e-8)
    path.parent.mkdir(parents=True,exist_ok=True)
    metadata = {'start_age':age} if age!=AGE else {}
    np.savez_compressed(path,state=state,ligand=ligand,bounds=bounds,minutes=FRAMES,half_lives=HALF,
                        lags=lags,dt=steps,ids=np.arange(24),max_replay_error=max_error,**metadata)


def cell_features(states,bounds,rule):
    start,end = [LABELS[marker_classes(states[t],bounds,rule)] for t in (0,-1)]
    erk = states[:-1,...,3]
    ranks = 2*(rankdata(erk,axis=2)-.5)/erk.shape[2]-1
    rows = []
    for u,i in np.ndindex(end.shape):
        r = ranks[:,u,i]
        rows.append(dict(embryo=f'P{u:02}',track=str(i),stage=SINGLE[0],truth=str(end[u,i]),
                         start=str(start[u,i]),ranks=r.tolist(),**movie.trajectory_features(r)))
    return rows


def gain_difference(sim,exp):
    def gains(folds):
        return np.array([f['models']['early']['logloss']-f['models']['duration']['logloss'] for f in folds])
    a,b = gains(sim),gains(exp)
    rng = np.random.Generator(np.random.PCG64(2026112316))
    delta = rng.choice(a,size=(10000,len(a))).mean(axis=1)-rng.choice(b,size=(10000,len(b))).mean(axis=1)
    return dict(circuit_minus_movie=float(a.mean()-b.mean()),interval=np.quantile(delta,[.025,.975]).tolist())


def static_cutoff_check(rows,classes,observed):
    """Exploratory control: compare cumulative duration with the same cutoff at minute zero."""
    static = [dict(r,duration=60.*(r['early']>0)) for r in rows]
    _,folds,_ = movie.evaluate(static,*classes,stages=SINGLE)
    differences = {}
    for m in ('duration','early_duration'):
        gains = np.array([a['models'][m]['logloss']-b['models'][m]['logloss']
                          for a,b in zip(folds,observed,strict=True)])
        rng = np.random.default_rng(2026112315)
        boot = rng.choice(gains,size=(10000,len(gains))).mean(axis=1)
        differences[m] = dict(dynamic_gain_over_static=float(gains.mean()),
                               interval=np.quantile(boot,[.025,.975]).tolist())
    return differences


def verify_movie():
    audit = movie.REVIEW/'audit.json'
    if sha(audit)!=MOVIE_AUDIT:
        raise ValueError('Unexpected movie audit')
    for name,digest in json.loads(audit.read_text())['hashes'].items():
        if sha(movie.REVIEW/name)!=digest:
            raise ValueError('Changed archived movie results')
    cells = json.loads((movie.REVIEW/'tracks.json').read_text())['included']
    original = json.loads((movie.REVIEW/'summary.json').read_text())['endpoints']
    predictions = json.loads((movie.REVIEW/'predictions.json').read_text())
    pooled = {}
    for name,classes in movie.ENDPOINTS.items():
        s,_,p = movie.evaluate(cells,*classes)
        if s!=original[name] or p!=predictions[name]:
            raise ValueError('Shared scorer differs from original held-out movie results')
        pooled[name] = movie.evaluate([dict(c,stage=SINGLE[0]) for c in cells],*classes,stages=SINGLE)[0]
    return original,pooled


def score(path):
    experimental,pooled = verify_movie()
    movie_folds = json.loads((movie.REVIEW/'folds.json').read_text())
    scenarios,controls,comparison,checks = {},{},{},{}
    with np.load(path) as z:
        if int(z.get('start_age',AGE))!=AGE:
            raise ValueError('This comparison requires age-50 paths')
        state,bounds = z['state'],z['bounds']
        np.testing.assert_array_equal(z['minutes'],FRAMES)
        lags,errors = z['lags'].tolist(),z['max_replay_error'].tolist()
    study = [('primary',0,0,'strict'),('coarse',1,0,'strict'),('fast_clock',0,1,'strict'),
             ('slow_clock',0,2,'strict'),('wide_bands',0,0,'wide')]
    for scenario,level,clock,rule in study:
        rows = cell_features(state[level,clock],bounds,rule)
        outcomes = {}
        for name,classes in movie.ENDPOINTS.items():
            s,f,p = movie.evaluate(rows,*classes,stages=SINGLE)
            outcomes[name] = s
            if scenario=='primary':
                controls[name] = dict(folds=f,predictions=p)
                comparison[name] = gain_difference(f,movie_folds[name])
                outcomes[name]['exploratory_static_cutoff'] = static_cutoff_check(rows,classes,f)
        scenarios[scenario] = dict(class_counts=dict(Counter(r['truth'] for r in rows)),outcomes=outcomes)
        if scenario=='primary':
            primary_rows = rows
            checks['transitions'] = {a:dict(Counter(r['truth'] for r in rows if r['start']==a))
                                     for a in sorted({r['start'] for r in rows})}
            checks['never_changes_median_side'] = sum(r['duration'] in (0.,60.) for r in rows)
            checks['durations_by_class'] = {c:{'zero':sum(r['duration']==0 for r in rows if r['truth']==c),
                'sixty':sum(r['duration']==60 for r in rows if r['truth']==c)} for c in LABELS}
        if scenario=='coarse':
            checks['timestep_class_disagreements'] = sum(a['truth']!=b['truth']
                                                          for a,b in zip(primary_rows,rows,strict=True))
    checks['timestep_gain'] = {}
    for name in ('any_gata6','gata6_only'):
        fine,coarse = [scenarios[s]['outcomes'][name]['contrasts']['early_to_duration']['gain']
                       for s in ('primary','coarse')]
        checks['timestep_gain'][name] = dict(fine=fine,coarse=coarse,
            passed=bool(np.sign(fine)==np.sign(coarse) and abs(fine-coarse)<=.01))
    REVIEW.mkdir(parents=True,exist_ok=True)
    summary = dict(scenarios=scenarios,checks=checks,model_minus_movie=comparison,movies=experimental,
                   common_intercept_movies=pooled,half_lives=HALF,realized_lags=lags,max_replay_error=errors,
                   hashes={item.name:sha(item) for item in (path,PROTOCOL,Path(__file__),Path(movie.__file__))})
    for name,obj in [('summary',summary),('tracks',primary_rows),('predictions_and_folds',controls)]:
        (REVIEW/(name+'.json')).write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(numerics=checks['timestep_gain'],comparison=comparison),indent=2))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=('replay','score'))
    parser.add_argument('--data',type=Path,default=DATA)
    args = parser.parse_args()
    if args.action=='replay':
        replay(args.data)
    else:
        score(args.data)
