"""Matched edits to the number of progenitors around each fixed focal cell."""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response import progenitor_erk_class_protection as parent
from embryo.noise_formation import ligand_production
from embryo.reporting import write_json

prev = parent.prev
model = prev.parent.model
audit = prev.parent.audit
check = audit.check
ROOT = model.ROOT
NAME = 'progenitor-number-v1'
OUT = parent.OUT.parent / NAME
PINS = ROOT/'archive/study-launches/2026-11-22-progenitor-number/registration_pins.json'
REVIEW = ROOT/'archive/study-reviews/2026-11-22-progenitor-number'
NATIVE = ROOT/'archive/study-reviews/2026-11-22-progenitor-same-cell/cells.jsonl.gz'
OPS = ('sham','G','N')


def load_spread(s):
    states, gains, levels = [], [], []
    for h in range(24):
        folder = parent.OLD/f's{s}-h{h}'
        with np.load(folder/'inputs.npz') as f:
            physical = f['original']
            states.append(physical[:-1].reshape(16,4))
            gains.append(f['gains'])
            levels.append(float(physical[-1]))
    x = np.concatenate(states)
    return x, np.concatenate(gains), levels, audit.classify(x)


def closest_subset(candidates, k, target, production):
    if len(candidates)<k:
        return None
    return min(combinations(sorted(candidates),k),
               key=lambda ids:abs(sum(production[i] for i in ids)-target))


def design(s,h,labels,production):
    host = np.arange(16*h,16*h+16)
    tags = host[labels[host]=='C']
    targets = {op:host[labels[host]==op][:2] for op in 'GN'}
    if len(tags)==0:
        return targets,[]
    check(all(len(v)==2 for v in targets.values()),'two distinct pairs required')
    spare = np.setdiff1d(host[np.isin(labels[host],['G','N'])],np.concatenate(list(targets.values())))
    displaced = int(np.random.default_rng([2026112217,s,h]).choice(spare))
    donor_trios = []
    for other in np.random.default_rng([2026112215,s,h]).permutation(24):
        ids = np.arange(16*other,16*other+16)
        if other==h or not np.any(labels[ids]=='C'):
            continue
        rng = np.random.default_rng([2026112216,s,h,int(other)])
        donor_trios.append({key:int(rng.choice(ids[labels[ids]==key])) for key in 'CGN'})
    check(len(donor_trios)>=max(2,len(tags)-1),'donor inventory')
    specs=[]
    def arm(name,tag,removed=(),added=(),choice=0):
        cells=tuple(sorted((set(host)-set(removed))|set(added)))
        check(len(cells)==16-len(removed)+len(added) and tag in cells and
              all(set(v).issubset(cells) for v in targets.values()),'invalid edit')
        specs.append((name,int(tag),int(choice),tuple(map(int,cells))))
    for tag in tags:
        arm('native',tag)
        for j,trio in enumerate(donor_trios[:2]):
            for cls,donor in trio.items():
                arm('add_'+cls,tag,added=(donor,),choice=j)
                arm('swap_'+cls,tag,removed=(displaced,),added=(donor,),choice=j)
        peers=tuple(int(i) for i in tags if i!=tag)
        for peer in peers:
            arm('remove_one',tag,(peer,),choice=peer)
            match=closest_subset(spare,1,production[peer],production)
            arm('remove_one_control',tag,match,choice=peer)
        if peers:
            arm('remove_all',tag,peers)
            match=closest_subset(spare,len(peers),sum(production[i] for i in peers),production)
            if match is not None:
                arm('remove_all_control',tag,match)
            donors=[v['C'] for v in donor_trios[:len(peers)]]
            alternatives=[]
            for donor in donors:
                ids=np.arange((donor//16)*16,(donor//16+1)*16)
                options=ids[np.isin(labels[ids],['G','N'])]
                alternatives.append(closest_subset(options,1,production[donor],production)[0])
            arm('refill_C',tag,peers,donors)
            arm('refill_single',tag,peers,alternatives)
    return targets,specs


def operations(ids,targets):
    return {'sham':ids, **{op:ids[~np.isin(ids,pair)] for op,pair in targets.items()}}


def solve(task):
    folder,s,h=task
    x,gains,levels,labels=load_spread(s)
    lig,params=model.ligand(),model.params()
    targets,specs=design(s,h,labels,ligand_production(lig,x[:,1]))
    if not specs:
        return 0
    dest=folder/f's{s}-h{h}'
    dest.mkdir()
    unique=sorted({v[3] for v in specs})
    index={v:i for i,v in enumerate(unique)}
    names=[{'arm':a,'focal':t,'choice':j,'tissue':index[v]} for a,t,j,v in specs]
    cache={i:model.make_cell(gains[i]) for i in set().union(*unique)}
    runlog=[]
    for j,ids in enumerate(unique):
        ops=operations(np.array(ids),targets)
        pools={op:prev.ArrayPool([cache[i] for i in keep],gains[keep],params,lig) for op,keep in ops.items()}
        initial={op:np.r_[x[keep].ravel(),levels[h],0.,0.] for op,keep in ops.items()}
        current=initial.copy()
        left,right,streak=0,2600,0
        blocks=[]
        while streak<2:
            ts=np.arange(left,right+1,5.)
            ends=[2400,2600] if left==0 else [right]
            passed=np.ones(len(ends),bool)
            paths={'times':ts}
            bound=budget=0.
            for op,pool in pools.items():
                y=parent.integrate(pool,current[op],ts)
                check(np.isfinite(y).all() and np.array_equal(y[0],current[op]),'finite, continuous')
                scaled=y[:,:-2]/np.maximum(initial[op][:-2],pool.units)
                bound=max(bound,float(-scaled.min()),float(scaled.max()-1))
                balance=pool.n*(y[:,-3]-levels[h])-y[:,-2]+y[:,-1]
                budget=max(budget,float(np.max(abs(balance))/max(1.,pool.n*levels[h])))
                for k,end in enumerate(ends):
                    passed[k] &= prev.valid_window(pool,y[(ts>=end-100)&(ts<=end)])
                paths[op]=y
                current[op]=y[-1].copy()
            check(max(bound,budget)<=1e-9,'bound or ligand budget')
            path=dest/f'p{j}-t{right}.npz'
            np.savez_compressed(path,**paths)
            blocks.append({'end':right,'windows':passed.tolist(),'budget':budget,'bound':bound,
                           'sha256':audit.digest(path)})
            for ok in passed:
                streak=streak+1 if ok else 0
            left,right=right,right+200
        runlog.append({'ids':ids,'blocks':blocks})
    write_json(dest/'done.json',{'spread':s,'history':h,'targets':targets,'specs':names,'tissues':runlog})
    return len(unique)


def main(folder,workers):
    for path,digest in json.loads(PINS.read_text())['files'].items():
        check(audit.digest(ROOT/path)==digest,'changed pin '+path)
    folder.mkdir(parents=True,exist_ok=False)
    tasks=[(folder,s,h) for h in range(24) for s in range(3)]
    n=0
    with ProcessPoolExecutor(workers) as pool:
        for count,job in enumerate(as_completed([pool.submit(solve,t) for t in tasks]),1):
            n+=job.result()
            write_json(folder/'progress.json',{'starts_checked':count,'tissues':n})
    write_json(folder/'done.json',{'starts_checked':len(tasks),'tissues':n,'registration':audit.digest(PINS)})


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=OUT)
    parser.add_argument('--workers',type=int,default=10)
    args=parser.parse_args()
    main(args.output,args.workers)
