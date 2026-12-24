"""Audit the matched gain permutations and estimate effects by preparation."""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response import progenitor_erk_shuffle as run
from benchmarks.stage_response import progenitor_matched_erk_score as matched
from embryo.reporting import write_json


check = run.parent.audit.check
classify = run.parent.audit.classify


def replay_task(task):
    folder, s, p, family, op = task
    dest = folder/f's{s}-h{p}'
    done = json.loads((dest/'done.json').read_text())
    row = 1+run.REPEATS*run.FAMILIES.index(family)
    with np.load(dest/'inputs.npz') as f:
        keep = f[op]
        state = f['original']
        gain = f['gains'][f['permutations'][row][keep]]
    model = run.parent.model
    pool = model.X.Pool([model.make_cell(g) for g in gain], model.ligand())
    dt, reference = model.X.integrate(pool, np.r_[state[:-1].reshape(16,4)[keep].ravel(),state[-1],0.,0.],
                                      0., done['stop'], 'Radau')
    scale = np.r_[np.tile(model.make_cell().upper_bounds, len(keep)), 1.]
    worst = 0.
    for block in done['blocks']:
        with np.load(dest/f't{block["end"]}.npz') as f:
            clock = f['times']
            selection = np.searchsorted(dt, clock)
            check(np.array_equal(dt[selection], clock), 'reference clock')
            production = f[f'a{row}_{op}']
            worst = max(worst, float(np.max(abs(reference[selection,:-2]-production[:,:-2])/scale)))
    end = classify(reference[-1,:-3].reshape(-1,4))
    agree = bool(np.array_equal(end, classify(production[-1,:-3].reshape(-1,4))))
    return {'spread':s,'history':p,'family':family,'operation':op,'max_error':worst,'classes_agree':agree}


def independent_ids(labels):
    ops = {'sham': np.arange(16)}
    for target in 'GN':
        removed = np.flatnonzero(labels == target)[:2]
        if len(removed) == 2:
            ops[target] = np.flatnonzero(~np.isin(np.arange(16), removed))
    return ops


def summarize_assignment(baseline, ops, end):
    rows = {}
    for target in 'GN':
        if target in ops:
            rows[target] = matched.response(baseline, ops[target], end[target], end['sham'], target)
    two = None
    if len(rows) == 2 and all(r['direction'] is not None for r in rows.values()):
        two = all(r['direction'] for r in rows.values())
    return {'two_way': two, 'changed_sham': bool(np.any(end['sham'] != baseline)), 'depletions': rows}


def read_prep(task):
    folder, s, p = task
    dest = folder/f's{s}-h{p}'
    done = json.loads((dest/'done.json').read_text())
    check(run.parent.audit.digest(dest/'inputs.npz') == done['inputs_sha256'], 'changed input archive')
    with np.load(run.parent.path_for(run.SOURCE,'adapted',s,p,'BDF')) as f:
        original, native = f['original'], f['gains']
        check(np.array_equal(native, run.parent.model.gains(s,p)), 'gain draw mismatch')
        old = {k: f['variable_'+k] for k in ('sham','G','N') if 'variable_'+k in f}
    initial = original[:-1].reshape(16,4)
    labels = classify(initial)
    ops = independent_ids(labels)
    registered = list(run.assignments(s,p,labels))
    with np.load(dest/'inputs.npz') as f:
        check(np.array_equal(f['original'], original) and np.array_equal(f['gains'], native), 'state or gain changed')
        check(all(np.array_equal(f[k],v) for k,v in ops.items()), 'retained identities')
        perms = f['permutations']
    check(np.array_equal(perms, [r[2] for r in registered]), 'permutation replay')
    receptors = [run.parent.model.make_cell(v) for v in native]
    params, lig = run.parent.model.params(), run.parent.model.ligand()
    protected = np.unique(np.concatenate([np.setdiff1d(np.arange(16),ids) for ids in ops.values()]))
    paths = {}
    for i,(family,_,perm) in enumerate(registered):
        check(np.array_equal(np.sort(perm), np.arange(16)) and
              np.array_equal(np.sort(native[perm]),np.sort(native)), 'gain multiset')
        if family in ('survivors','within_marker'):
            check(np.array_equal(perm[protected],protected), 'protected gains')
        if family == 'within_marker':
            check(np.array_equal(labels[perm],labels), 'marker strata')
        for op,ids in ops.items():
            g = native[perm[ids]]
            if family in ('survivors','within_marker'):
                check(np.array_equal(np.sort(g), np.sort(native[ids])), 'post-removal gain multiset')
            pool = run.ArrayPool([receptors[j] for j in perm[ids]], g, params, lig)
            y0 = np.r_[initial[ids].ravel(), original[-1], 0., 0.]
            paths[i,op] = (pool,y0)
    last = {key:y0 for key,(_,y0) in paths.items()}
    limits = {'native_error':0., 'budget':0., 'slack':0.}
    native_class_mismatch = 0
    at2600 = {}
    left, consecutive = 0, 0
    for block in done['blocks']:
        right = block['end']
        arch = dest/f't{right}.npz'
        check(right == (2600 if left == 0 else left+200), 'nonconsecutive block')
        check(run.parent.audit.digest(arch) == block['sha256'], 'changed trajectory')
        passed = np.ones(2 if left == 0 else 1, dtype=bool)
        with np.load(arch) as f:
            ts = f['times']
            check(np.array_equal(ts,np.arange(left,right+1,5.)) and len(f.files)==len(paths)+1, 'clock or inventory')
            for (i,op),(pool,y0) in paths.items():
                trace = f[f'a{i}_{op}']
                check(trace.shape == (len(ts),len(y0)) and np.array_equal(trace[0],last[i,op])
                      and np.isfinite(trace).all(), 'restart, shape or finite state')
                residual = pool.n*(trace[:, -3]-original[-1])-trace[:, -2]+trace[:, -1]
                limits['budget'] = max(limits['budget'], float(np.max(abs(residual))/max(1.,pool.n*original[-1])))
                phys = trace[:,:-2]/np.maximum(y0[:-2],pool.units)
                limits['slack'] = max(limits['slack'], float(-phys.min()), float(phys.max()-1))
                if left == 0 and i == 0:
                    prefix = trace[:len(old[op])]
                    scale = np.r_[np.tile(receptors[0].upper_bounds,pool.n),1.]
                    limits['native_error'] = max(limits['native_error'],
                                                 float(np.max(abs(prefix[:,:-2]-old[op][:,:-2])/scale)))
                    native_class_mismatch += int(np.any(classify(prefix[-1,:-3].reshape(-1,4)) !=
                                                         classify(old[op][-1,:-3].reshape(-1,4))))
                for j,end in enumerate((2400,2600) if left == 0 else (right,)):
                    tail = trace[(ts>=end-100)&(ts<=end)]
                    bands = classify(tail[:,:-3].reshape(21,pool.n,4))
                    passed[j] &= (np.all(bands == bands[-1]) and
                                  np.max(np.ptp(tail[:,:-2],axis=0)/pool.units) <= 1e-6 and
                                  np.max(abs(pool.rhs(0.,tail)[:,:-2])/pool.units) <= 1e-6)
                last[i,op] = trace[-1].copy()
        check(np.array_equal(passed,block['windows']), 'window audit')
        for ok in passed:
            consecutive = consecutive+1 if ok else 0
        if right == 2600:
            at2600 = last.copy()
        check(consecutive < 2 or right == done['stop'], 'continued beyond stopping condition')
        left = right
    check(consecutive >= 2 and left == done['stop'], 'unfinished')
    outcomes = {}
    for family in ('native', *run.FAMILIES):
        outcomes[family] = []
    changed_2600 = 0
    for i,(family,_,_) in enumerate(registered):
        def outcomes_at(states):
            ends = {op:classify(states[i,op][:-3].reshape(-1,4)) for op in ops}
            return summarize_assignment(labels,ops,ends)
        final = outcomes_at(last)
        earlier = outcomes_at(at2600)
        final['two_way_at_2600'] = earlier['two_way']
        changed_2600 += int(final['two_way'] != earlier['two_way'])
        outcomes[family].append(final)
    return {'spread':s,'history':p,'stop':left,'limits':limits,'native_class_mismatches':native_class_mismatch,
            'trajectories':len(paths),'changed_two_way_after_2600':changed_2600,'outcomes':outcomes}


def summarize(preps):
    families = ('native',*run.FAMILIES)
    rates = {f:{} for f in families}
    result = {}
    draws = np.random.default_rng(20261122).integers(0,24,(4000,24))
    for family in families:
        pooled, spread_counts, variances = [], defaultdict(list), []
        detail = {op:defaultdict(list) for op in 'GN'}
        evaluable_draws = {op:defaultdict(int) for op in 'GN'}
        sham = []
        for prep in preps:
            rows = prep['outcomes'][family]
            bits = [r['two_way'] for r in rows if r['two_way'] is not None]
            if bits:
                key = prep['spread'], prep['history']
                rates[family][key] = float(np.mean(bits))
                pooled.extend(bits)
                spread_counts[key[0]].extend(bits)
                if len(bits)>1:
                    variances.append(float(np.var(bits,ddof=1)/len(bits)))
            sham.extend(r['changed_sham'] for r in rows)
            for op in 'GN':
                relevant = [r['depletions'][op] for r in rows if op in r['depletions']]
                for metric in ('direction','original_closed','adjusted_closed'):
                    values = [r[metric] for r in relevant if r.get(metric) is not None]
                    evaluable_draws[op][metric] += len(values)
                    if values:
                        detail[op][metric].append(float(np.mean(values)))
        frequencies = list(rates[family].values())
        result[family] = {
            'eligible_preparations':len(frequencies),'successful_assignments':sum(pooled),'evaluable_assignments':len(pooled),
            'rate':float(np.mean(frequencies)), 'mc_se':float(np.sqrt(sum(variances))/len(frequencies)),
            'sometimes_succeeded':sum(0<x<1 for x in frequencies), 'always_succeeded':sum(x==1 for x in frequencies),
            'never_succeeded':sum(x==0 for x in frequencies), 'by_spread':{str(s):[sum(v),len(v)] for s,v in spread_counts.items()},
            'shams_changed':[sum(sham),len(sham)],'operations':{}}
        for op,metrics in detail.items():
            result[family]['operations'][op] = {
                m:{'n':len(v),'evaluable_draws':evaluable_draws[op][m],
                   'estimate':float(np.mean(v) if m=='direction' else np.median(v))}
                for m,v in metrics.items()}
        if family != 'native':
            result[family]['by_native_response'] = {}
            for native_response in (0,1):
                selected = [rate for k,rate in rates[family].items() if rates['native'][k] == native_response]
                result[family]['by_native_response'][str(native_response)] = {
                    'n':len(selected),'rate':float(np.mean(selected)) if selected else None}
    contrasts = {}
    for a,b in [('native',f) for f in run.FAMILIES]+[('within_marker','survivors'),('survivors','all')]:
        check(rates[a].keys()==rates[b].keys(),'eligibility changed')
        diffs = {k:v-rates[b][k] for k,v in rates[a].items()}
        contrasts[a+' minus '+b] = matched.paired_interval(diffs,draws,np.nanmean)
    return {'families':result,'paired_contrasts':contrasts}


def main(folder, report, workers):
    done = json.loads((folder/'done.json').read_text())
    check(done['registration_sha256']==run.parent.audit.digest(run.PINS), 'registration mismatch')
    for name, expected in json.loads(run.PINS.read_text())['files'].items():
        check(run.parent.audit.digest(run.parent.model.ROOT/name)==expected, 'changed pin '+name)
    tasks = [(folder,s,p) for s in range(3) for p in range(24)]
    refs = [(folder,s,p,family,op) for _,s,p in tasks if p in (0,1) for family in run.FAMILIES
            for op in ('sham','G','N')]
    with ProcessPoolExecutor(workers) as pool:
        references = list(pool.map(replay_task, refs))
        preps = list(pool.map(read_prep, tasks))
    check(sum(r['trajectories'] for r in preps)==done['trajectories'] and len(preps)==done['preparations'],
          'completion count')
    outcome = summarize(preps)
    maximum = {k:max(r['limits'][k] for r in preps) for k in ('budget','slack','native_error')}
    maximum['Radau_error'] = max(r['max_error'] for r in references)
    classes_ok = all(r['classes_agree'] for r in references) and all(r['native_class_mismatches']==0 for r in preps)
    outcome.update({'counts':done,'maxima':maximum,'all_reference_classes_agree':classes_ok,
                    'qualified': bool(classes_ok and maximum['budget']<=1e-9 and maximum['slack']<=1e-9
                                      and maximum['native_error']<=1e-6 and maximum['Radau_error']<=1e-6),
                    'stops':[r['stop'] for r in preps],
                    'two_way_changes_after_2600':sum(r['changed_two_way_after_2600'] for r in preps),
                    'references':references})
    report.mkdir(parents=True,exist_ok=True)
    write_json(report/'result.json',outcome)
    import gzip
    with gzip.open(report/'preparations.json.gz','wt') as f:
        json.dump(preps,f,allow_nan=False,separators=(',',':'))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    parser.add_argument('report',type=Path)
    parser.add_argument('--workers',type=int,default=8)
    args = parser.parse_args()
    main(args.folder,args.report,args.workers)
