"""Replay matched depletion cues on the double-positive state reached after 12 units."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response import progenitor_double_positive_rechallenge as replay
from benchmarks.stage_response import progenitor_timed_ligand_restoration as timed
from embryo.reporting import write_json

NAME = '2026-11-23-progenitor-restored-state-rechallenge'
ROOT = replay.prior.ROOT
OUT = timed.OUT.with_name('progenitor-restored-state-rechallenge-v1')
REVIEW = ROOT/'archive/study-reviews'/NAME
PINS = ROOT/'archive/study-launches'/NAME/'registration_pins.json'
METHODS = ('BDF', 'Radau')
TIMED_STARTS = {'restored_12':12, 'no_reduction':0, 'restored_22':22}
CONTROLS = ('original','intact_late')
STARTS = (*TIMED_STARTS,*CONTROLS)
OPS = replay.OPS
check = replay.check
load_spread = lru_cache(maxsize=3)(replay.parent.load_spread)


def read_starts(timed_file, old_file, row):
    old_names = old_file['names'].tolist()
    states = {method:[] for method in METHODS}
    for name,duration in TIMED_STARTS.items():
        tick = duration*timed.TICKS_PER_UNIT
        key = f't{tick}'
        record = row['cases'][str(tick)]
        expected = {'restored_12':'C','no_reduction':'G','restored_22':'N'}[name]
        check(record['qualified'] and record['endpoint']==expected and
              timed_file[key+'_time'][-1]==record['stop'], 'qualified timed start')
        for method in METHODS:
            x = timed_file[key+'_'+method][-1]
            check(str(replay.paired.classify(x))==expected, 'timed start marker')
            states[method].append(x)
    for method in METHODS:
        states[method].extend(old_file['starts'][old_names.index(name)] for name in CONTROLS)
    return {m:np.stack(v) for m,v in states.items()}


def source_inputs(row):
    h,s,tag = row['history'],row['spread'],row['focal']
    x,gains,levels,markers = load_spread(s)
    host = np.arange(16*h,16*h+16)
    check(tag in host and gains[tag]==row['gain'] and markers[tag]=='C','source tag')
    keep = host[(markers[host]!='C') | (host==tag)]
    folder = replay.parent.OUT/f's{s}-h{h}'
    meta = json.loads((folder/'done.json').read_text())
    check((meta['spread'],meta['history'])==(s,h), 'source preparation')
    for op in ('G','N'):
        check(np.array_equal(meta['targets'][op],host[markers[host]==op][:2]),'same depleted cells')
    spec, = [entry for entry in meta['specs'] if entry['arm']=='remove_all' and entry['focal']==tag]
    j = spec['tissue']
    tissue = meta['tissues'][j]
    check(spec['choice']==0 and np.array_equal(keep,tissue['ids']),'peer-removed source roster')
    clock, archived = replay.paired.read_tissue(folder,j,tissue)
    return clock, archived, replay.parent.operations(keep,meta['targets']), x,gains,levels[h]


def score_labels(times, labels):
    output = {}
    for i,name in enumerate(STARTS):
        triplet = ''.join(str(labels[op][-1,i]) for op in OPS)
        call = replay.paired.response(triplet,np.all(labels['sham'][:,i]=='C'))
        first = {}
        for op in ('G','N'):
            values = labels[op][:,i]
            misses = np.flatnonzero(values!=op)
            first[op] = (float(times[misses[-1]+1] if len(misses) else times[0])
                         if values[-1]==op else None)
        call['first_sustained_sample'] = first
        output[name] = call
    return output


def run_tag(task):
    folder,row,previous = task
    parent_path, old_path = timed.OUT/row['trace'],replay.OUT/previous['trace']
    check(row['qualified'] and previous['qualified'] and
          replay.paired.digest(parent_path)==row['sha256'] and
          replay.paired.digest(old_path)==previous['sha256'],'parent file integrity')
    clock, archived, rosters, x, gains, level = source_inputs(row)
    cell = replay.parent.model.make_cell(row['gain'])
    scale = cell.upper_bounds
    pool = replay.parent.prev.ArrayPool([cell]*len(STARTS),np.full(len(STARTS),row['gain']),
                                         replay.parent.model.params(),replay.parent.model.ligand())
    donors, source_checks = {}, {}
    with np.load(parent_path) as parent_data, np.load(old_path) as old:
        check(row['focal']==previous['focal']==int(parent_data['focal'])==int(old['focal'])==
              16*row['history']+row['cell_id'] and row['gain']==previous['gain']==old['gain']==parent_data['gain']
              and np.array_equal(clock,old['times']) and float(parent_data['intact'])==old['ligand_sham'][-1],
              'matched gain, tag and replay clocks')
        starts = read_starts(parent_data,old,row)
        old_names = old['names'].tolist()
        historical = {op:old[op] for op in OPS}
        check(np.array_equal(starts['BDF'][STARTS.index('original')],x[row['focal']]),'original control')
        for op in OPS:
            donors[op],source_checks[op] = replay.cue_source(rosters[op],clock,archived[op],old['ligand_'+op],
                x,gains,level,replay.parent.model.ligand(),replay.parent.model.params())
        previous_starts = old['starts']

    paths = {m:{} for m in METHODS}
    for end in (replay.sw.END,replay.sw.EXTENDED):
        left = 0. if end==replay.sw.END else replay.sw.END
        times = np.arange(0.,end+1,5.)
        segment = times[times>=left]
        ligand = {op:donors[op](times)[-3] for op in OPS}
        for op in OPS:
            def signal(t):
                return donors[op](t)[-3]
            for m in METHODS:
                old = paths[m].get(op)
                initial = starts[m] if old is None else old[-1]
                new = np.stack([replay.prior.solve_segment(cell,signal,left,end,v,m)(segment).T
                                for v in initial],axis=1)
                paths[m][op] = new if old is None else np.concatenate((old,new[1:]))
        stable = all(replay.end_status(pool,times,paths[m][op],ligand[op]) for m in METHODS for op in OPS)
        if stable:
            break
    calls = {m:score_labels(times,{op:replay.paired.classify(paths[m][op]) for op in OPS}) for m in METHODS}
    error = max(replay.paired.max_error(paths['BDF'][op],paths['Radau'][op],scale) for op in OPS)
    bound = max(replay.paired.physical_excursion(paths[m][op],np.maximum(starts[m],scale)) for op in OPS for m in METHODS)
    control_error = max(replay.paired.max_error(paths[m][op][:len(clock),STARTS.index(k)],
                        historical[op][:,old_names.index(k)],scale) for op in OPS for m in METHODS for k in CONTROLS)
    comparisons = {}
    for name in (*CONTROLS,'post_pulse'):
        idx = old_names.index(name)
        comparisons[name] = dict(start=replay.paired.max_error(starts['BDF'][0],previous_starts[idx],scale),
            path=max(replay.paired.max_error(paths[m][op][:len(clock),0],historical[op][:,idx],scale)
                     for m in METHODS for op in OPS))
    ok = (stable and calls['BDF']==calls['Radau'] and max(error,control_error)<=1e-6 and bound<=1e-9
          and all(calls['BDF'][k]==previous['calls'][k] for k in CONTROLS))
    dest = folder/row['trace']
    np.savez_compressed(dest,times=times,names=np.array(STARTS),focal=row['focal'],gain=row['gain'],
                        **{'start_'+m:starts[m] for m in METHODS},**{'ligand_'+op:ligand[op] for op in OPS},
                        **{op+'_'+m:paths[m][op] for m in METHODS for op in OPS})
    record = {k:row[k] for k in ('history','spread','cell_id','focal','gain','trace')}
    record.update(sha256=replay.paired.digest(dest),timed_sha256=row['sha256'],original_sha256=previous['sha256'],
                  qualified=bool(ok),stop=end,error=error,bound=bound,control_error=control_error,
                  source_checks=source_checks, comparisons=comparisons,calls=calls['BDF'])
    write_json(dest.with_suffix('.json'),record)
    return record


def main(folder,workers):
    for name,sha in json.loads(PINS.read_text())['files'].items():
        check(replay.paired.digest(ROOT/name)==sha,'changed registration input '+name)
    for review in (timed.REVIEW,replay.REVIEW):
        check(json.loads((review/'result.json').read_text())['qualified'],'qualified parent study')
    rows,earlier = (replay.prior.keyed(json.loads((d/'cells.json').read_text())) for d in (timed.REVIEW,replay.REVIEW))
    check(rows.keys()==earlier.keys() and len(rows)==23 and len({k[0] for k in rows})==13,'cohort')
    folder.mkdir(parents=True,exist_ok=False)
    with ProcessPoolExecutor(workers) as pool:
        results = list(pool.map(run_tag,[(folder,rows[k],earlier[k]) for k in sorted(rows)]))
    summary = dict(qualified=all(r['qualified'] for r in results),cells=len(rows),histories=13,
                   paths=len(rows)*len(OPS)*len(STARTS),max_error=max(r['error'] for r in results),
                   max_bound=max(r['bound'] for r in results),max_control_error=max(r['control_error'] for r in results),
                   registration_sha256=replay.paired.digest(PINS))
    write_json(folder/'result.json',summary)
    REVIEW.mkdir(parents=True,exist_ok=True)
    write_json(REVIEW/'cells.json',results)
    write_json(REVIEW/'result.json',summary)
    print(json.dumps(summary))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=OUT)
    parser.add_argument('--workers',type=int,default=6)
    args=parser.parse_args()
    main(args.output,args.workers)
