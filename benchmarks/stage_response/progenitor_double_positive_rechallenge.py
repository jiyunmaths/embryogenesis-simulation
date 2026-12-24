"""Rechallenge the original and pulse-returned double-positive states of the same tags."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks.stage_response import progenitor_nanog_challenge as prior
from embryo.reporting import write_json

sw, paired, parent, check = prior.sw, prior.paired, prior.parent, prior.check
NAME = '2026-11-23-progenitor-double-positive-rechallenge'
OUT = prior.OUT.with_name('progenitor-double-positive-rechallenge-v1')
REVIEW = prior.ROOT/'archive/study-reviews'/NAME
PINS = prior.ROOT/'archive/study-launches'/NAME/'registration_pins.json'
STARTS = ('original', 'post_pulse', 'pre_pulse', 'intact_late', 'unpulsed_late')
OPS = paired.OPS


def pulse_starts(row):
    path = prior.OUT/row['trace']
    check(row['qualified'] and paired.digest(path) == row['sha256'], 'qualified pulse file')
    with np.load(path) as z:
        check(int(z['tag']) == row['focal'] and float(z['gain']) == row['gain'] and
              float(z['T']) == row['T'], 'pulse ID, gain and clock')
        before = z['start']
        ends = {}
        for duration, label in ((1.,'C'), (0.,'G')):
            idx, = np.flatnonzero(z['durations'] == duration)
            case = row['cases'][idx]
            t, x = z[f't{idx}'], z[f'x{idx}']
            check(case['duration'] == duration and case['qualified'] and t[0] == row['T'] and
                  np.allclose(x[0],before,rtol=0.,atol=1e-12) and t[-1] == case['stop'] == sw.END and
                  str(paired.classify(x[-1])) == case['settled'] == label, 'pulse endpoint')
            ends[duration] = x[-1]
    return before, ends[1.], ends[0.]


def cue_source(roster, clock, archived, expected_ligand, x, gains, level, ligand, params):
    pool = parent.prev.ArrayPool([parent.model.make_cell(gains[i]) for i in roster],
                                 gains[roster], params, ligand)
    initial = np.r_[x[roster].ravel(), level, 0., 0.]
    check(np.array_equal(initial, archived[0]), 'source initial conditions')
    donor = solve_ivp(pool.rhs, (0.,sw.EXTENDED), initial, method='BDF', jac=pool.jac,
                      dense_output=True,rtol=2e-12,atol=2e-14,max_step=5.)
    check(donor.success, donor.message)
    source_grid = np.arange(0.,sw.EXTENDED+1,5.)
    physical = donor.sol(source_grid).T
    check(np.array_equal(clock,source_grid[:len(clock)]),'source grid')
    saved = physical[:len(clock)]
    balance = pool.n*(physical[:,-3]-level)-physical[:,-2]+physical[:,-1]
    errors = dict(archive=paired.max_error(saved[:,:-2],archived[:,:-2],pool.units),
                  ligand=paired.max_error(saved[:,-3],expected_ligand,pool.units[-1]),
                  bound=paired.physical_excursion(physical[:,:-2],np.maximum(pool.units,initial[:-2])),
                  budget=float(abs(balance).max()/max(1.,pool.n*level)))
    check(max(errors['archive'],errors['ligand']) <= 1e-6 and
          max(errors['bound'],errors['budget']) <= 1e-9, 'source qualification')
    return donor.sol, errors


def receiver_block(cell, receiver_pool, donor, states_a, states_b, clock):
    """Batch the five independent BDF copies and integrate each Radau copy separately."""
    forced = paired.ForcedTissue(receiver_pool,donor)
    interval = (clock[0],clock[-1])
    primary = solve_ivp(forced.rhs,interval,states_a.ravel(),method='BDF',jac=forced.jac,
                        t_eval=clock,rtol=3e-13,atol=3e-15,max_step=12.)
    check(primary.success and np.array_equal(clock,primary.t),'BDF recipients')
    a = primary.y.T.reshape(len(clock),len(STARTS),4)
    def signal(t):
        return donor(t)[-3]
    b = np.stack([prior.solve_segment(cell,signal,*interval,state,'Radau')(clock).T
                  for state in states_b],axis=1)
    return a,b


def end_status(pool, clock, states, ligand):
    """Apply the established settling windows to every copy under its imposed input."""
    for end in (clock[-1]-200, clock[-1]):
        mask = (clock >= end-100) & (clock <= end)
        block = states[mask].reshape(mask.sum(),-1)
        full = np.column_stack((block,ligand[mask],np.zeros((len(block),2))))
        classes = paired.classify(states[mask])
        rates = pool.rhs(0.,full)[:,:-3]/pool.units[:-1]
        if (np.max(np.abs(rates)) > 1e-6 or np.max(np.ptp(block,axis=0)/pool.units[:-1]) > 1e-6
                or not np.all(classes == classes[-1])):
            return False
    return True


def score(clock, labels):
    calls = {}
    for i,name in enumerate(STARTS):
        triple = ''.join(str(labels[op][-1,i]) for op in OPS)
        result = paired.response(triple,np.all(labels['sham'][:,i]=='C'))
        times = {}
        for op in ('G','N'):
            hit = labels[op][:,i] == op
            last_miss = np.flatnonzero(~hit)
            times[op] = (float(clock[last_miss[-1]+1] if len(last_miss) else clock[0])
                         if hit[-1] else None)
        result['first_sustained_sample'] = times
        calls[name] = result
    return calls


def solve(task):
    folder, pulse, previous, pair = task
    s,h,tag = (pulse[k] for k in ('spread','history','focal'))
    x,gains,levels,labels = parent.load_spread(s)
    host = np.arange(16*h,16*h+16)
    check(tag in host and tag%16 == pulse['cell_id'] and labels[tag]=='C' and
          gains[tag]==pulse['gain']==previous['gain'] and previous['qualified'] and
          previous['calls']['remove_all']['both'], 'cell matching')
    retained = host[(labels[host]!='C') | (host==tag)]
    folder_old = parent.OUT/f's{s}-h{h}'
    meta = json.loads((folder_old/'done.json').read_text())
    for op in 'GN':
        check(np.array_equal(host[labels[host]==op][:2],meta['targets'][op]),'depletion targets')
    spec, = [v for v in meta['specs'] if v['arm']=='remove_all' and v['focal']==tag]
    j = pair['remove_all']['tissue']
    tissue = meta['tissues'][j]
    check(spec['tissue']==j and spec['choice']==0 and np.array_equal(retained,tissue['ids']),
          'peer-removed donor roster')
    clock, archived = paired.read_tissue(folder_old,j,tissue)
    ops = parent.operations(retained,meta['targets'])
    old = paired.OUT/previous['trace']
    check(paired.digest(old)==previous['sha256'],'parent replay integrity')
    references, expected_F = {}, {}
    with np.load(old) as z:
        check(np.array_equal(clock,z['times']) and clock[-1]==sw.END and z['focal']==tag and
              z['gain']==gains[tag], 'replay matching')
        for op,ids in ops.items():
            check(np.array_equal(z[op+'_ids'],ids),'replay roster')
            references[op] = z[f'remove_all_{op}_receiver'][:,list(ids).index(tag)]
            expected_F[op] = z[f'remove_all_{op}_ligand']
            check(np.array_equal(references[op][0],x[tag]), 'original tagged state')
    before,post,unpulsed = pulse_starts(pulse)
    starts = np.stack((x[tag],post,before,references['sham'][-1],unpulsed))
    check(''.join(paired.classify(starts))=='CCCCG','marker states before rechallenge')
    ligand, params = parent.model.ligand(),parent.model.params()
    cell = parent.model.make_cell(gains[tag])
    pool = parent.prev.ArrayPool([cell]*len(starts),np.full(len(starts),gains[tag]),params,ligand)
    donors,source_errors = {},{}
    for op,ids in ops.items():
        donors[op],source_errors[op] = cue_source(ids,clock,archived[op],expected_F[op],
                                                   x,gains,levels[h],ligand,params)
    a,b = {},{}
    for end in (sw.END,sw.EXTENDED):
        left = sw.END if end==sw.EXTENDED else 0.
        ts = np.arange(left,end+1,5.)
        for op in OPS:
            first,second = receiver_block(cell,pool,donors[op],a[op][-1] if left else starts,
                                         b[op][-1] if left else starts,ts)
            a[op] = np.concatenate((a[op],first[1:])) if left else first
            b[op] = np.concatenate((b[op],second[1:])) if left else second
        sample = np.arange(0.,end+1,5.)
        forcing = {op:donors[op](sample)[-3] for op in OPS}
        stable = all(end_status(pool,sample,v[op],forcing[op]) for op in OPS for v in (a,b))
        if stable:
            break
    calls = score(sample,{op:paired.classify(a[op]) for op in OPS})
    ref_calls = score(sample,{op:paired.classify(b[op]) for op in OPS})
    err = max(paired.max_error(a[op],b[op],cell.upper_bounds) for op in OPS)
    bound = max(paired.physical_excursion(v[op],np.maximum(starts,cell.upper_bounds))
                for op in OPS for v in (a,b))
    original_error = max(paired.max_error(v[op][:len(clock),0],references[op],cell.upper_bounds)
                         for op in OPS for v in (a,b))
    ok = stable and calls==ref_calls and max(err,original_error)<=1e-6 and bound<=1e-9 and calls['original']['both']
    path = folder/pulse['trace']
    np.savez_compressed(path, times=sample,starts=starts,names=np.array(STARTS),gain=gains[tag],focal=tag,
                        **{f'ligand_{op}':forcing[op] for op in OPS},**a)
    record = dict(history=h,spread=s,cell_id=tag%16,focal=tag,gain=gains[tag],first_pulse_time=pulse['T'],
                  calls=calls,qualified=bool(ok),stop=end,stable=stable,agree=calls==ref_calls,
                  error=err,original_error=original_error,bound=bound,source_checks=source_errors,
                  trace=path.name,sha256=paired.digest(path))
    write_json(path.with_suffix('.json'),record)
    return record


def main(folder,workers):
    for pin in (PINS,prior.PINS,sw.PINS,sw.PINS.with_name('refinement_pins.json'),paired.PINS,parent.PINS):
        for k,v in json.loads(pin.read_text())['files'].items():
            check(paired.digest(prior.ROOT/k)==v,'changed registration '+k)
    for review in (prior.REVIEW,paired.REVIEW):
        check(json.loads((review/'result.json').read_text())['qualified'],'parent qualification')
    records = prior.keyed(json.loads((prior.REVIEW/'cells.json').read_text()))
    earlier = prior.keyed(json.loads((paired.REVIEW/'cells.json').read_text()))
    pairs = {(p['native']['history'],p['native']['spread'],p['native']['cell_id']):p for p in paired.cohort()}
    check(len(records)==23 and records.keys()==earlier.keys()==pairs.keys(),'cohort identity')
    folder.mkdir(parents=True,exist_ok=False)
    rows=[]
    with ProcessPoolExecutor(workers) as pool:
        jobs=[pool.submit(solve,(folder,v,earlier[k],pairs[k])) for k,v in records.items()]
        for job in as_completed(jobs):
            rows.append(job.result())
            write_json(folder/'progress.json',dict(cells=len(rows)))
    rows.sort(key=lambda r:(r['history'],r['spread'],r['cell_id']))
    totals={}
    for name in STARTS:
        outcomes=[r['calls'][name] for r in rows]
        totals[name]=dict(triplets=dict(Counter(o['triple'] for o in outcomes)),
                          **{k:sum(o[k] for o in outcomes) for k in ('sham_stable','G','N','both')})
    result=dict(qualified=all(r['qualified'] for r in rows),cells=len(rows),histories=len({r['history'] for r in rows}),
                receiver_paths=len(rows)*len(STARTS)*len(OPS),totals=totals,registration_sha256=paired.digest(PINS),
                max_path_error=max(r['error'] for r in rows),max_original_error=max(r['original_error'] for r in rows),
                max_bound=max(r['bound'] for r in rows))
    write_json(folder/'result.json',result)
    REVIEW.mkdir(parents=True,exist_ok=True)
    write_json(REVIEW/'cells.json',rows)
    write_json(REVIEW/'result.json',result)
    check(result['qualified'],'unresolved numerical checks in per-cell records')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output',type=Path,default=OUT)
    ap.add_argument('--workers',type=int,default=8)
    opts=ap.parse_args()
    main(opts.output,opts.workers)
