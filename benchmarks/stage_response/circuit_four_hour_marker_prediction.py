"""Replay fixed-circuit marker predictors on the two empirical observation schedules."""
import argparse
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from embryo.noise_formation import activity_bands
from embryo.progenitor_formation import production_bounds
from benchmarks.stage_response import double_positive_formation_replay as replay
from benchmarks.stage_response import four_hour_marker_prediction as movie

ROOT, PARENT = replay.ROOT, replay.PARENT
STUDY = '2026-11-24-circuit-four-hour-marker-prediction'
PIN = ROOT/'archive/study-launches'/STUDY/'registration.json'
REVIEW = ROOT/'archive/study-reviews'/STUDY
DOC = ROOT/'docs/circuit_four_hour_marker_prediction_protocol.md'
REFERENCE = replay.DATA/'hourly.npz'
HOURS = np.array([14.5,15,15.5,16,17,18,19,20,26.5,40])
SCHEDULES = {'NG-1':([15,16],40),'NG-2':([14.5,15,15.5,16],26.5)}
PREDICTORS = ('snapshot','four_hours','hour20','single16')
PAIRS = {'waiting':('snapshot','hour20'),'averaging_vs_early':('snapshot','four_hours'),
         'latest_vs_average':('four_hours','hour20')}
read,write,sha = movie.reader.read,movie.lineage.write_new,replay.sha


def register():
    movie.verify()
    manifest = PARENT/'manifest.json'
    cfg = PARENT/'registration.json'
    assert sha(manifest)=='5f320327fa779671396c4f7427b6b31fefdef2d3516c2e07cef8f168ac5ff114'
    assert sha(cfg)==sha(ROOT/'docs/progenitor_formation_protocol.json')=='8011c64a0176850860a00f743151e6686d8f8deed181a784792232f8d5e20dd8'
    inputs = [DOC,Path(__file__),Path(__file__).with_name('circuit_four_hour_marker_prediction_audit.py'),
              Path(replay.__file__),Path(replay.__file__).with_name('progenitor_circuit_erk_order.py'),
              ROOT/'embryo/noise_formation.py',ROOT/'embryo/progenitor_formation.py',Path(movie.__file__),
              movie.PIN,movie.REVIEW/'result.json',movie.REVIEW/'audit.json',manifest,cfg,REFERENCE]
    pins = {str(p):sha(p) for p in inputs}
    assert pins[str(movie.REVIEW/'result.json')]==read(movie.REVIEW/'audit.json')['result_sha256']
    for i, _ in enumerate(read(cfg)['batches']):
        p = PARENT/f'batch-{i}.npz'
        assert sha(p)==read(manifest)['files'][p.name]['sha256']
        pins[str(p)] = sha(p)
    write(PIN,dict(frozen_utc=datetime.now(timezone.utc).isoformat(),inputs=pins))


def verify():
    for p,h in read(PIN)['inputs'].items():
        if sha(Path(p))!=h:
            raise ValueError('Changed registered source '+p)


def sample(out):
    cfg = read(PARENT/'registration.json')
    fine = cfg['fine_step']
    grid = 2*fine
    n = round(1/grid)
    assert (fine,cfg['contexts'][0],cfg['omega_levels'][2],cfg['initial_amplitudes'][0])==(.00125,'shared',100,0)
    ticks = np.array([[[round((age+h*np.log(2)/half)/grid) for h in HOURS]
                        for half in replay.HALF] for age in replay.AGES])
    ticks_by_unit = {}
    for loc in np.ndindex(ticks.shape):
        unit,off = divmod(int(ticks[loc]),n)
        ticks_by_unit.setdefault(unit,{}).setdefault(off,[]).append(loc)
    markers = np.full((2,*ticks.shape,24,16,2),np.nan)
    tail = np.full((2,24,16),-1,dtype=np.int8)
    errors = np.zeros(2)
    seen = []
    bounds = production_bounds(cfg['parameters'])
    for b,batch in enumerate(cfg['batches']):
        ids = batch['ids']
        seen.extend(ids)
        with np.load(PARENT/f'batch-{b}.npz') as data:
            np.testing.assert_array_equal(data['times'],np.arange(1,201))
            np.testing.assert_array_equal(data['ids'],ids)
            np.testing.assert_array_equal(data['dt'],[fine,grid])
            state = data['state'][:,:,0,2,0]
            ligand = data['ligand'][:,:,0,2,0]
        classes = activity_bands(state[:,179:200,...,0],state[:,179:200,...,1],bounds)
        same = (classes==classes[:,0:1]).all(axis=1)
        tail[:,ids] = np.where(same,classes[:,0],3)
        rng = np.random.Generator(np.random.PCG64(batch['noise_seed']))
        for unit in range(max(ticks_by_unit)+1):
            noise = rng.standard_normal((2*n,len(ids),16,3)) if unit<cfg['noise_stop'] else None
            if unit not in ticks_by_unit:
                continue
            for lv,dt in enumerate((fine,grid)):
                x = state[lv,unit-1].copy()
                f = ligand[lv,unit-1].copy()
                inc = noise
                if lv and inc is not None:
                    inc = (noise[::2]+noise[1::2])/np.sqrt(2)
                samples = {off*(2-lv):locs for off,locs in ticks_by_unit[unit].items()}
                steps = n*(2-lv)
                for j in range(steps+1):
                    for loc in samples.get(j,()):
                        markers[(lv,*loc)][ids] = x[...,[1,0]]
                    if j<steps:
                        f = replay.advance(x,f,cfg['parameters'],cfg['ligand_parameters'],dt,
                                           inc[j] if inc is not None else None)
                err = max(abs(x-state[lv,unit]).max(),abs(f-ligand[lv,unit]).max())
                if not np.isfinite(err) or err>1e-8:
                    raise ValueError(f'Parent checkpoint mismatch in batch {b}, unit {unit}, level {lv}: {err}')
                errors[lv] = max(errors[lv],err)
        print('Recovered batch',b+1,flush=True)
    assert sorted(seen)==list(range(24)) and np.isfinite(markers).all() and np.all(tail>=0)
    with np.load(REFERENCE) as ref:
        np.testing.assert_array_equal(ref['ages'],replay.AGES)
        np.testing.assert_array_equal(ref['half_lives'],replay.HALF)
        err16 = float(abs(markers[:,:,:,3]-ref['markers'][:,:,:,16]).max())
        assert err16<=1e-8
    with out.open('xb') as stream:
        np.savez_compressed(stream,markers=markers,hours=HOURS,ages=replay.AGES,half_lives=replay.HALF,
                          model_times=ticks*grid,steps=[fine,grid],bounds=bounds,settled_class=tail,
                          history_ids=np.arange(24),checkpoint_errors=errors,old_h16_error=err16)


def forecast(values,baseline_idx):
    def score(x):
        ranked = movie.score_peers(dict(enumerate(x)))
        return (np.array([r['score'] for r in ranked.values()]),
                np.array([r['direction'] for r in ranked.values()]))
    early,sides = score(values[baseline_idx].mean(0))
    hourly = [score(values[k]) for k in (4,5,6,7)]
    ranks,dirs = map(np.stack,zip(*hourly))
    strict = np.where((dirs=='N').all(0),1,np.where((dirs=='G').all(0),0,-1))
    return dict(snapshot=early,four_hours=ranks.mean(0),hour20=ranks[-1],single16=score(values[3])[0]),sides,strict


def history_result(prob,sides,strict,truth,start,opposing):
    mask = np.isin(sides,['N','G']) if opposing else np.ones(16,bool)
    included = mask & (truth<2)
    ids = np.flatnonzero(included)
    rows = [dict(weight=1.,target=int(truth[i]==0),**{k:v[i] for k,v in prob.items()}) for i in ids]
    counts = np.bincount(truth[mask],minlength=4)
    qualifies = included & (strict!=-1)
    return dict(classes=counts.tolist(),same_at_16=int(np.sum(included & (start==truth))),
                strict_calls=int(qualifies.sum()),strict_correct=int(np.sum(strict[qualifies]==(truth[qualifies]==0))),
                metrics={k:movie.performance(rows,k) for k in PREDICTORS})


def summarize(histories):
    counts = np.sum([r['classes'] for r in histories],axis=0)
    stats = {}
    for k in PREDICTORS:
        stats[k] = {}
        for metric in ('brier','accuracy','auc'):
            v = [r['metrics'][k][metric] for r in histories if r['metrics'][k][metric] is not None]
            stats[k][metric] = float(np.mean(v)) if v else None
    diffs = {}
    for key,(a,b) in PAIRS.items():
        vals = np.array([r['metrics'][a]['brier']-r['metrics'][b]['brier'] for r in histories
                         if r['metrics'][a]['brier'] is not None])
        if not len(vals):
            diffs[key] = None
            continue
        samples = np.random.default_rng(20261124).choice(vals,(10000,len(vals)),replace=True).mean(1)
        diffs[key] = dict(gain=float(vals.mean()), interval=np.quantile(samples,[.025,.975]).tolist(),
                          positive=int((vals>1e-12).sum()),negative=int((vals< -1e-12).sum()),
                          tied=int((abs(vals)<=1e-12).sum()))
    return dict(classes=counts.tolist(), informative=sum(sum(r['classes'][:2])>0 for r in histories),
                mixed=sum(min(r['classes'][:2])>0 for r in histories),same_at_16=sum(r['same_at_16'] for r in histories),
                strict_calls=sum(r['strict_calls'] for r in histories),strict_correct=sum(r['strict_correct'] for r in histories),
                metrics=stats,paired=diffs)


def score(path):
    previous = read(movie.REVIEW/'result.json')['movies']
    results = {}
    all_histories = {}
    with np.load(path) as z:
        x,tail,bounds = z['markers'],z['settled_class'],z['bounds']
        errors,old_err = z['checkpoint_errors'].tolist(),float(z['old_h16_error'])
    for ai,age in enumerate(replay.AGES):
        for hi,half in enumerate(replay.HALF):
            for lv in range(2):
                for name,(baseline,end) in SCHEDULES.items():
                    baseline_idx = [HOURS.tolist().index(h) for h in baseline]
                    end_idx = HOURS.tolist().index(end)
                    bins = {}
                    def classify(pair):
                        return activity_bands(pair[...,1],pair[...,0],bounds)
                    for history in range(24):
                        v = x[lv,ai,hi,:,history]
                        prob,sides,strict = forecast(v,baseline_idx)
                        start = classify(v[3])
                        for target,truth in [('movie_time',classify(v[end_idx])),('settled',tail[lv,history])]:
                            for cohort in ('opposing','all'):
                                key = f'{target}/{cohort}'
                                bins.setdefault(key,[]).append(history_result(prob,sides,strict,truth,start,cohort=='opposing'))
                    tag = f'age{age}/half{half:g}/level{lv}/{name}'
                    results[tag] = {k:summarize(v) for k,v in bins.items()}
                    if lv==hi==0:
                        all_histories[tag] = bins
    return dict(registration_sha256=sha(PIN),snapshot_sha256=sha(path),checkpoint_errors=errors,
                old_h16_error=old_err,class_order=['NANOG-resolved','GATA6-resolved','coactive','other'],
                movie_primary={u:m['primary']['metrics'] for u,m in previous.items()},
                scenarios=results,nominal_fine_histories=all_histories)


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['register','run'])
    a = p.parse_args().action
    if a=='register':
        register()
    else:
        verify()
        REVIEW.mkdir(exist_ok=True,parents=True)
        out = REVIEW/'observations.npz'
        sample(out)
        write(REVIEW/'result.json',score(out))
