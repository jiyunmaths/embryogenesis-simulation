"""Paired ERK challenges at marker entry and after GATA6-high settlement."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks.stage_response import progenitor_nanog_challenge as early
from embryo.reporting import write_json

sw, paired, parent, check = early.sw, early.paired, early.parent, early.check
NAME = '2026-11-23-progenitor-gata6-maturation'
OUT = early.OUT.with_name('progenitor-gata6-maturation-v1')
REVIEW = early.ROOT/'archive/study-reviews'/NAME
PINS = early.ROOT/'archive/study-launches'/NAME/'registration_pins.json'
DOSES = (0., 1., 5.)
METHODS = ('BDF', 'Radau')
STAGES = ('early', 'marker', 'settled')


@dataclass
class TimeMatchedLigand:
    source: sw.Source
    origin: float

    def ligand(self, elapsed):
        return self.source.ligand(self.origin+elapsed)


def read_parent(row):
    f = early.OUT/row['trace']
    check(paired.digest(f)==row['sha256'] and row['qualified'], 'qualified parent trace')
    with np.load(f) as z:
        check(z['gain'].item()==row['gain'] and z['tag'].item()==row['focal'] and z['T'].item()==row['T'],
              'parent tag, timing and gain')
        check(z['durations'][0]==0 and row['cases'][0]['settled']=='G' and
              row['cases'][0]['duration']==0, 'parent untreated path')
        clock, states, start = z['t0'],z['x0'],z['start']
    check(clock[0]==row['T'] and clock[-1]==sw.END and np.allclose(start, states[0],rtol=0,atol=1e-12)
          and str(paired.classify(start))=='C', 'parent early state')
    return clock, states, start


def find_stages(cell, source, row):
    clock, archive, start = read_parent(row)
    origins, paths, errors = {}, {}, {}
    for method in METHODS:
        res = solve_ivp(lambda t,y: cell.rhs(y,source.ligand(t)), (clock[0],clock[-1]), start,
                        jac=lambda t,y: cell.jacobian(y,source.ligand(t)), events=sw.marker_entry,
                        method=method,rtol=3e-13,atol=3e-15,max_step=8.,dense_output=True)
        check(res.success and len(res.t_events[0])>0, 'first marker event')
        event = float(res.t_events[0][0])
        check(sw.marker_entry(0.,res.sol(event-.001))<0<sw.marker_entry(0.,res.sol(event+.001)) and
              abs(sw.marker_entry(0.,res.sol(event)))<=1e-8, 'directional marker crossing')
        error = paired.max_error(res.sol(clock).T,archive,cell.upper_bounds)
        check(error<=1e-6 and sw.settled(cell,source,clock,res.sol(clock).T) and
              str(paired.classify(res.sol(sw.END)))=='G', 'untreated trajectory and maturity')
        origins[method], paths[method], errors[method] = event, res.sol, error
    check(abs(origins['BDF']-origins['Radau'])<=1e-4,'event timing agreement')
    times = dict(early=clock[0], marker=origins['BDF'], settled=clock[-1])
    starts = {stage:{m:(start.copy() if stage=='early' else paths[m](t)) for m in METHODS}
              for stage,t in times.items()}
    return times,starts,origins,errors


def marker_at_release(stage, duration, state):
    if stage=='marker' and duration==0:
        check(abs(sw.marker_entry(0.,state))<=1e-8,'entry on marker boundary')
        return 'G'
    return str(paired.classify(state))


def apply_challenges(cell, inhibited, src, stage, starts):
    blocked = {m:early.solve_segment(inhibited,src.ligand,0.,max(DOSES),starts[m],m) for m in METHODS}
    cases=[]
    trajectories=[]
    for d in DOSES:
        release = {m:(blocked[m](d) if d else starts[m]) for m in METHODS}
        checks = []
        for lag in (600.,780.):
            clock = np.unique(np.r_[early.time_grid(0.,d,d+lag),d+np.arange(0,60.1,.2)])
            states={}
            for m in METHODS:
                # Integrate exactly to d, then restart all four variables on the native gain.
                restored = early.solve_segment(cell,src.ligand,d,d+lag,release[m],m)
                states[m] = early.switched_state(blocked[m],restored,clock,d)
                check(np.allclose(restored(d),release[m],rtol=0,atol=1e-12) and
                      np.allclose(states[m][0],starts[m],rtol=0,atol=1e-12),'state continuity')
            checks = [sw.settled(cell,src,clock,v) for v in states.values()]
            if all(checks):
                break
        a,b = (states[m] for m in METHODS)
        labels=[(marker_at_release(stage,d,release[m]),str(paired.classify(states[m][-1]))) for m in METHODS]
        error=paired.max_error(a,b,cell.upper_bounds)
        bound=max(paired.physical_excursion(v,np.maximum(cell.upper_bounds,starts[m])) for m,v in states.items())
        ok=all(checks) and labels[0]==labels[1] and error<=1e-6 and bound<=1e-9
        cases.append(dict(duration=d,at_release=labels[0][0],endpoint=labels[0][1],followup=lag,
                          agrees=labels[0]==labels[1],stable=all(checks),qualified=bool(ok),
                          normalized_error=error,bound=bound))
        trajectories.append((clock,a,src.ligand(clock)))
    return cases,trajectories


def study_cell(folder, row, source, src_errors):
    cell,inhibited=(parent.model.make_cell(g) for g in (row['gain'],0.))
    times,starts,events,archive_errors=find_stages(cell,source,row)
    prior={r['duration']:r for r in row['cases']}
    cases=[]
    arrays=dict(focal=row['focal'],gain=row['gain'])
    for stage in STAGES:
        start=times[stage]
        arrays['start_'+stage]=starts[stage]['BDF']
        kinds=('chronological',) if stage=='early' else ('chronological','common')
        for kind in kinds:
            origin=start if kind=='chronological' else times['early']
            signal=TimeMatchedLigand(source,origin)
            run,trajectories=apply_challenges(cell,inhibited,signal,stage,starts[stage])
            for c,(t,x,f) in zip(run,trajectories):
                idx=len(cases)
                c.update(stage=stage,clock=kind,origin=origin,archive_index=idx)
                if stage=='early':
                    prev=prior[c['duration']]
                    c['qualified'] &= (c['at_release']==prev['pulse_end'] and c['endpoint']==prev['settled'])
                if kind=='chronological' and c['duration']==0:
                    c['qualified'] &= c['endpoint']=='G'
                cases.append(c)
                arrays[f't{idx}'],arrays[f'x{idx}'],arrays[f'f{idx}']=t,x,f
    path=folder/row['trace']
    np.savez_compressed(path,**arrays)
    result=dict(history=row['history'],spread=row['spread'],cell_id=row['cell_id'],focal=row['focal'],
                gain=row['gain'],stage_times=times,marker_event_times=events,untreated_errors=archive_errors,
                source_checks=src_errors,cases=cases,trace=path.name,sha256=paired.digest(path),
                qualified=all(c['qualified'] for c in cases))
    write_json(path.with_suffix('.json'),result)
    return result


def prepare(task):
    folder,batch=task
    row,pair,tag=batch[0]
    s,h=row['spread'],row['history']
    x,gains,levels,labels=parent.load_spread(s)
    parent_folder=parent.OUT/f's{s}-h{h}'
    manifest=json.loads((parent_folder/'done.json').read_text())
    host=np.arange(16*h,16*h+16)
    check(np.array_equal(host[labels[host]=='G'][:2],manifest['targets']['G']), 'matched depletion')
    with np.load(paired.OUT/tag['trace']) as z:
        clock, forcing=z['times'],z['native_G_ligand']
    source,errors=sw.source(pair['native'],row,host,x,gains,levels[h],parent_folder,manifest,clock,forcing)
    result=[]
    for current,other,old in batch:
        i=current['focal']
        check(i in host and current['cell_id']==i%16 and gains[i]==current['gain']==old['gain']
              and labels[i]=='C' and current['qualified'] and old['qualified'] and
              other['native']['tissue']==pair['native']['tissue'] and
              paired.digest(paired.OUT/old['trace'])==old['sha256'], 'matched population')
        result.append(study_cell(folder,current,source,errors))
    return result


def read_cases(rows,stage,kind,d):
    return [next(c for c in r['cases'] if (c['stage'],c['clock'],c['duration'])==(stage,kind,d)) for r in rows]


def main(folder, workers):
    for pins in (PINS,early.PINS,sw.PINS,sw.PINS.with_name('refinement_pins.json'),paired.PINS,parent.PINS):
        for k,v in json.loads(pins.read_text())['files'].items():
            check(paired.digest(early.ROOT/k)==v,'changed pin '+k)
    check(json.loads((early.REVIEW/'result.json').read_text())['qualified'],'qualified early study')
    rows=early.keyed(json.loads((early.REVIEW/'cells.json').read_text()))
    old=early.keyed(json.loads((paired.REVIEW/'cells.json').read_text()))
    pairs={(p['native']['history'],p['native']['spread'],p['native']['cell_id']):p for p in paired.cohort()}
    check(len(rows)==23 and rows.keys()==old.keys()==pairs.keys(),'tag inventory')
    batches={}
    for k,r in rows.items():
        batches.setdefault(k[:2],[]).append((r,pairs[k],old[k]))
    folder.mkdir(parents=True,exist_ok=False)
    results=[]
    with ProcessPoolExecutor(workers) as pool:
        for job in as_completed([pool.submit(prepare,(folder,b)) for b in batches.values()]):
            results.extend(job.result())
            write_json(folder/'progress.json',dict(cells=len(results)))
    results.sort(key=lambda r:(r['history'],r['spread'],r['cell_id']))
    totals=[]
    for stage in STAGES:
        for kind in (('chronological',) if stage=='early' else ('chronological','common')):
            for d in DOSES:
                cases=read_cases(results,stage,kind,d)
                totals.append(dict(stage=stage,clock=kind,duration=d,
                                   at_release=dict(Counter(c['at_release'] for c in cases)),
                                   settled=dict(Counter(c['endpoint'] for c in cases))))
    summary=dict(cells=len(results),histories=len({r['history'] for r in results}),
                 preparations=len(batches),comparisons=sum(len(r['cases']) for r in results),
                 qualified=all(r['qualified'] for r in results),outcomes=totals,
                 max_path_error=max(c['normalized_error'] for r in results for c in r['cases']),
                 max_event_time_difference=max(abs(r['marker_event_times']['BDF']-
                                                   r['marker_event_times']['Radau']) for r in results),
                 registration_sha256=paired.digest(PINS))
    write_json(folder/'result.json',summary)
    REVIEW.mkdir(parents=True,exist_ok=True)
    write_json(REVIEW/'cells.json',results)
    write_json(REVIEW/'result.json',summary)
    check(summary['qualified'],'unqualified cases in results')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output',type=Path,default=OUT)
    ap.add_argument('--workers',type=int,default=8)
    opts=ap.parse_args()
    main(opts.output,opts.workers)
