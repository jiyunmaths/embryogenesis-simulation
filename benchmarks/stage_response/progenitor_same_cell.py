"""Trace original cell IDs across matched intact, G-loss and N-loss trajectories."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import gzip
import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response import progenitor_erk_ligand_replay_repair as repair
from embryo.reporting import write_json

run = repair.run
classify = run.audit.classify
check = run.check
REPORT = run.ROOT/'archive/study-reviews/2026-11-22-progenitor-same-cell'
CATEGORIES = ('neither','G_only','N_only','both')
MECHANISMS = ('same_cell_available','different_cells_only','unaccounted_by_stable_cells')


def read_json(path):
    return json.loads(path.read_text())


def previous_rows(folder):
    with gzip.open(folder/'preparations.json.gz','rt') as stream:
        return {(p['spread'],p['history']):p for p in json.load(stream)}


def verify(path, digest):
    check(run.audit.digest(path)==digest, 'file integrity '+str(path))


def full_population(folder, blocks, inputs, tags, key, native):
    """Extract by original ID despite different row indices after each removal."""
    stable=np.ones(len(tags),dtype=bool)
    endpoints={}
    left=0
    for b in blocks:
        name=f't{b["end"]}.npz' if native else f'a{key}-t{b["end"]}.npz'
        path=folder/name
        verify(path,b['sha256'])
        with np.load(path) as f:
            check(np.array_equal(f['times'],np.arange(left,b['end']+1,5.)), 'donor time grid')
            for op in run.OPS:
                ids=inputs[op]
                positions={cell_id:j for j,cell_id in enumerate(ids)}
                rows=[positions[cell_id] for cell_id in tags]
                vals=f['a0_'+op if native else op][:,:-3].reshape(-1,len(ids),4)[:,rows]
                if left==0:
                    check(np.array_equal(vals[0],inputs['original'][:-1].reshape(-1,4)[tags]), 'tag start')
                if op=='sham':
                    stable &= (classify(vals)=='C').all(axis=0)
                endpoints[op]=classify(vals[-1])
        left=b['end']
    return np.column_stack([endpoints[op] for op in run.OPS]),stable


def replay(folder,blocks,inputs,tags,expected_gains,arm_ids):
    stable=np.ones((len(run.SOURCES),len(arm_ids),len(tags)),dtype=bool)
    left=0
    for b in blocks:
        path=folder/f'd{inputs["draw"]}-t{b["end"]}.npz'
        verify(path,b['sha256'])
        with np.load(path) as f:
            check(np.array_equal(f['times'],np.arange(left,b['end']+1,5.)), 'replay time grid')
            pairs,mapping=f['pairs'],f['receiver_map'][arm_ids]
            for j,perm in enumerate(expected_gains):
                check(np.array_equal(pairs[mapping[j]],np.column_stack((tags,perm[tags]))),'tag or gain ID')
            labels=[]
            for k,src in enumerate(run.SOURCES):
                states=[]
                for op in run.OPS:
                    arr=f[src+'_'+op+'_receiver']
                    if left==0:
                        check(np.array_equal(arr[0],inputs['original'][:-1].reshape(-1,4)[pairs[:,0]]),'receiver start')
                    if op=='sham':
                        stable[k] &= (classify(arr)=='C').all(axis=0)[mapping]
                    states.append(classify(arr[-1])[mapping])
                labels.append(np.stack(states,axis=-1))
        left=b['end']
    return np.stack(labels),stable


def check_old(triples, coupled):
    sham,g,n=triples.T
    ref=coupled.get('depletions',coupled)
    passed=[]
    for op,end,opposite in [('G',g,'N'),('N',n,'G')]:
        net=int(np.sum(end==op)-np.sum(sham==op))
        veto=int(np.sum((end==opposite)&(sham!=opposite)))
        ok=net>0 and veto==0
        check((net,veto,ok)==(ref[op]['net_tagged_target'],ref[op]['new_opposite'],ref[op]['direction']),
              'published direction or cell totals')
        passed.append(ok)
    both=all(passed)
    check(both==coupled.get('two_way',coupled.get('both')),'published two-way score')
    return both


def classify_draw(triples,stable,old_success):
    sham,g,n=triples.T
    check(np.all(~stable|(sham=='C')),'stable cell left control band')
    codes=(g=='G').astype(int)+2*(n=='N')
    result={}
    for name,eligible in [('throughout',stable),('endpoint',sham=='C')]:
        bins=np.bincount(codes[eligible],minlength=4)
        same=bins[3]>0
        split=(not same) and bins[1]>0 and bins[2]>0
        mechanism=MECHANISMS[0 if same else 1 if split else 2]
        result[name]={'cell_counts':bins.tolist(),'mechanism':mechanism,'two_way':old_success}
    return result


def extract(task):
    s,h,prior,native_prior,flagged=task
    name=f's{s}-h{h}'
    native=run.parent.OLD/name
    parent=run.parent.OUT/name
    src_meta=read_json(parent/'done.json')
    native_meta=read_json(native/'done.json')
    verify(parent/'inputs.npz',src_meta['inputs_sha256'])
    verify(native/'inputs.npz',native_meta['inputs_sha256'])
    with np.load(parent/'inputs.npz') as f:
        inp=dict(f)
    with np.load(native/'inputs.npz') as f:
        for field in ('original','gains',*run.OPS):
            check(np.array_equal(f[field],inp[field]), 'native and replay preparation pairing')
        check(np.array_equal(f['permutations'][0],np.arange(16)), 'native gain assignment')
        base=f['permutations'][17:33]
    tags=np.flatnonzero(classify(inp['original'][:-1].reshape(-1,4))=='C')
    check(np.array_equal(inp['labels'],classify(inp['original'][:-1].reshape(-1,4))), 'initial marker classes')
    if not len(tags):
        check(prior is None and native_prior['two_way'] is None,'ineligible inventory')
        return [],[],Counter()
    for op in 'GN':
        removed=np.setdiff1d(inp['sham'],inp[op])
        check(len(removed)==2 and np.all(inp['labels'][removed]==op) and np.isin(tags,inp[op]).all(),'depletion IDs')
    trace,draw_rows=[],[]
    def record(d,source,arm,perm,triples,stable,old,stop):
        both=check_old(triples,old)
        draw_rows.append((s,h,d,source,arm,d in flagged,len(tags),classify_draw(triples,stable,both)))
        for tag,labels,stays in zip(tags,triples,stable):
            trace.append((s,h,d,source,arm,int(tag),int(perm[tag]),float(inp['gains'][perm[tag]]),
                          *labels.tolist(),bool(stays),both,d in flagged,stop))
    triples,stable=full_population(native,native_meta['blocks'],inp,tags,None,True)
    record(-1,'native','native',np.arange(16),triples,stable,native_prior,native_meta['stop'])
    original_folder=run.OUT/name
    original=read_json(original_folder/'done.json')['draws']
    cache={}
    agreements=Counter()
    for d in range(16):
        entry=original[d]
        folder=original_folder
        if d in flagged:
            folder=repair.OUT/name
            entry=read_json(folder/'done.json')['draws'][d]
        inp['draw']=d
        indices=inp['draw_indices'][d]
        gains=[base[d] if a=='removal' else inp['permutations'][indices[run.parent.ARMS.index(a)]]
               for a in run.RECEIVERS]
        triples,stable=replay(folder,entry['blocks'],inp,tags,gains,list(range(len(gains))))
        for i,source in enumerate(run.SOURCES):
            j=run.RECEIVERS.index(source)
            idx=int(indices[run.parent.ARMS.index(source)])
            if idx not in cache:
                cache[idx]=full_population(parent,src_meta['assignments'][idx],inp,tags,idx,False)
            orig,orig_stable=cache[idx]
            agreements['cell_triplets']+=len(tags)
            agreements['triplet_mismatches']+=int(np.sum((orig!=triples[i,j]).any(axis=1)))
            agreements['sham_path_mismatches']+=int(np.sum(orig_stable!=stable[i,j]))
            for j,arm in enumerate(run.RECEIVERS):
                old=prior['draws'][d]['scores'][source][arm]
                stop=entry['blocks'][-1]['end']
                check(stop==prior['draws'][d]['stop'],'settled horizon')
                record(d,source,arm,gains[j],triples[i,j],stable[i,j],old,stop)
    return trace,draw_rows,agreements


def summarize(rows,mode,without_flagged=False):
    groups=defaultdict(list)
    for s,h,d,src,arm,flag,n,readout in rows:
        if without_flagged and flag:
            continue
        groups[src+' / '+arm].append((s,h,d,n,readout[mode]))
    result={}
    for key,group in groups.items():
        bins=np.sum([r['cell_counts'] for *_,r in group],axis=0)
        mechanisms=Counter(r['mechanism'] for *_,r in group if r['two_way'])
        same=[(s,h) for s,h,d,n,r in group if r['cell_counts'][3]]
        result[key]={'cell_counts':dict(zip(CATEGORIES,bins)),'sham_eligible':int(bins.sum()),
                     'initial_tag_observations':sum(n for s,h,d,n,r in group),'draws':len(group),
                     'draws_with_same_cell':len(same),'preparations_with_same_cell':len(set(same)),
                     'histories_with_same_cell':len({h for s,h in same}),
                     'population_two_way':sum(mechanisms.values()),
                     'among_population_two_way':{k:mechanisms[k] for k in MECHANISMS}}
    return result


def effects(rows):
    # Pair on the initially tagged set, which is identical under both receiver rules.
    values=defaultdict(lambda:defaultdict(list))
    for s,h,d,src,arm,flag,n,r in rows:
        if src in run.SOURCES and arm in run.SOURCES:
            values[src,arm][h,s].append(r['throughout']['cell_counts'][3]/n)
    sample=np.random.default_rng(2026112214).integers(0,24,(12000,24))
    summary={}
    for src in run.SOURCES:
        diff=np.full((24,3),np.nan)
        for (h,s),v in values[src,'C'].items():
            diff[h,s]=np.mean(v)-np.mean(values[src,'random_C'][h,s])
        sampled=np.nanmean(diff[sample],axis=(1,2))
        summary[src]={'paired_difference':np.nanmean(diff),'interval':np.quantile(sampled,[.025,.975])}
    return summary


def main(report,workers):
    native=previous_rows(run.parent.PRIOR)
    old=previous_rows(run.REVIEW)
    repaired=read_json(repair.OUT/'repair.json')['cases']
    tasks=[(s,h,old.get((s,h)),p['outcomes']['native'][0],{r['draw'] for r in repaired
           if (s,h)==(r['spread'],r['history'])}) for (s,h),p in sorted(native.items())]
    rows=[]
    checks=Counter()
    report.mkdir(parents=True,exist_ok=True)
    columns=['spread','history','draw','ligand_source','receiver','cell_id','gain_source_cell_id','erk_gain',
             'sham','after_G_loss','after_N_loss','sham_DP_all_samples','population_two_way','flagged','stop']
    with ProcessPoolExecutor(workers) as pool,gzip.open(report/'cells.jsonl.gz','wt') as f:
        for traces,data,counts in pool.map(extract,tasks):
            for t in traces:
                f.write(json.dumps(dict(zip(columns,t)),separators=(',',':'))+'\n')
            rows.extend(data)
            checks.update(counts)
    primary=summarize(rows,'throughout')
    check(len(native)==72 and len(old)==68 and primary['native / native']['draws']==68,'cohort')
    check(primary['native / native']['initial_tag_observations']==230 and primary['native / native']['population_two_way']==34,
          'native cohort recount')
    by_size=defaultdict(Counter)
    for s,h,d,source,arm,flag,n,readout in rows:
        if source=='native':
            counts=by_size[str(n)]
            counts['preparations']+=1
            counts['dual_cells']+=readout['throughout']['cell_counts'][3]
            counts['two_way_preparations']+=int(readout['throughout']['two_way'])
    result={'histories':len({r[1] for r in rows}), 'preparations':len(old), 'draws_per_preparation':16,
            'throughout':primary,'endpoint_only':summarize(rows,'endpoint'),
            'excluding_three_flagged':summarize(rows,'throughout',True),
            'native_by_number_of_tags':dict(by_size),'receiver_contrasts':effects(rows),'direct_donor_check':dict(checks)}
    write_json(report/'result.json',result)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--report',type=Path,default=REPORT)
    parser.add_argument('--workers',type=int,default=6)
    args=parser.parse_args()
    main(args.report,args.workers)
