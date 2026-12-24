"""Protect starting marker classes in matched copies of adapted populations."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
from pathlib import Path
import warnings

import numpy as np
from scipy.integrate import odeint, ODEintWarning

from benchmarks.stage_response import progenitor_erk_shuffle as prev
from benchmarks.stage_response import progenitor_erk_shuffle_score as prior_score
from embryo.reporting import write_json

ROOT = prev.parent.model.ROOT
NAME = 'progenitor-erk-class-protection-v1'
OUT = prev.SOURCE.parent / NAME
REVIEW = ROOT/'archive/study-reviews/2026-11-22-progenitor-erk-class-protection'
PINS = ROOT/'archive/study-launches/2026-11-22-progenitor-erk-class-protection/registration_pins.json'
PRIOR = ROOT/'archive/study-reviews/2026-11-22-progenitor-erk-shuffle'
OLD = prev.SOURCE.parent/prev.NAME
CLASSES = ('C','G','N')
ARMS = (*CLASSES, *('random_'+c for c in CLASSES))
check = prev.parent.audit.check


def project(permutation, fixed):
    """Restrict permutation cycles to the free indices, fixing the others."""
    perm = np.asarray(permutation)
    free = np.flatnonzero(~fixed)
    mapped = perm[free].copy()
    while fixed[mapped].any():
        skip = fixed[mapped]
        mapped[skip] = perm[mapped[skip]]
    result = np.arange(len(perm))
    result[free] = mapped
    return result


def design(spread, history, labels):
    ops = prior_score.independent_ids(labels)
    movable = np.intersect1d(ops['G'], ops['N'])
    removal = ~np.isin(ops['sham'],movable)
    check(removal.sum()==4,'two distinct removal pairs required')
    base = [p for family,_,p in prev.assignments(spread, history, labels) if family=='survivors']
    with np.load(OLD/f's{spread}-h{history}/inputs.npz') as f:
        check(np.array_equal(base,f['permutations'][17:33]),'parent shuffle order')
    perms, fixed = [], []
    for draw,perm in enumerate(base):
        order = np.random.default_rng([2026112211,spread,history,draw]).permutation(movable)
        masks = [removal | (labels==c) for c in CLASSES]
        counts = [int(mask[movable].sum()) for mask in masks]
        masks.extend(removal | np.isin(ops['sham'],order[:n]) for n in counts)
        fixed.append(np.array(masks))
        perms.append([project(perm, mask) for mask in masks])
    return ops, np.array(perms), np.array(fixed)


def integrate(pool, initial, clock):
    with warnings.catch_warnings():
        warnings.simplefilter('error', ODEintWarning)
        return odeint(pool.rhs,initial,clock,Dfun=pool.jac,tfirst=True,rtol=1e-11,
                      atol=1e-13,hmax=10.,mxstep=20000)


def solve(task):
    target, spread, history = task
    dest = target/f's{spread}-h{history}'
    dest.mkdir()
    with np.load(prev.parent.path_for(prev.SOURCE,'adapted',spread,history,'BDF')) as f:
        original, gains = f['original'], f['gains']
    states, ligand = original[:-1].reshape(16,4), original[-1]
    labels = prior_score.classify(states)
    ops, perms, fixed = design(spread, history, labels)
    unique, inv = np.unique(perms.reshape(-1,16),axis=0,return_inverse=True)
    np.savez_compressed(dest/'inputs.npz',original=original,gains=gains,labels=labels,permutations=unique,
                        draw_indices=inv.reshape(perms.shape[:2]),fixed=fixed,**ops)
    cells = [prev.parent.model.make_cell(v) for v in gains]
    params, chem = prev.parent.model.params(), prev.parent.model.ligand()
    summary = []
    for assignment, perm in enumerate(unique):
        pools = {op:prev.ArrayPool([cells[i] for i in perm[ids]],gains[perm[ids]],params,chem)
                 for op,ids in ops.items()}
        current = {op:np.r_[states[ids].ravel(),ligand,0.,0.] for op,ids in ops.items()}
        left, right, consecutive = 0, 2600, 0
        blocks = []
        while consecutive<2:
            clock = np.arange(left,right+1,5.)
            times_to_check = [2400,2600] if left==0 else [right]
            passed = np.ones(len(times_to_check),dtype=bool)
            traces = {}
            for op,pool in pools.items():
                trace = integrate(pool,current[op],clock)
                check(np.all(np.isfinite(trace)) and np.array_equal(trace[0],current[op]),'solver')
                for j,end in enumerate(times_to_check):
                    passed[j] &= prev.valid_window(pool,trace[(clock>=end-100)&(clock<=end)])
                current[op] = trace[-1].copy()
                traces[op] = trace
            path = dest/f'a{assignment}-t{right}.npz'
            np.savez_compressed(path,times=clock,**traces)
            blocks.append({'end':right,'windows':passed.tolist(),'sha256':prev.parent.audit.digest(path)})
            for ok in passed:
                consecutive = consecutive+1 if ok else 0
            left,right = right,right+200
        summary.append(blocks)
    write_json(dest/'done.json',{'assignments':summary,'inputs_sha256':prev.parent.audit.digest(dest/'inputs.npz')})
    return len(unique)


def run(out, workers):
    for name,digest in json.loads(PINS.read_text())['files'].items():
        check(prev.parent.audit.digest(ROOT/name)==digest,'changed input '+name)
    out.mkdir(parents=True,exist_ok=False)
    tasks = [(out,s,h) for h in range(24) for s in range(3)]
    unique = 0
    with ProcessPoolExecutor(workers) as pool:
        for n,job in enumerate(as_completed([pool.submit(solve,t) for t in tasks]),1):
            unique += job.result()
            write_json(out/'progress.json',{'preparations':n,'unique_assignments':unique})
    write_json(out/'done.json',{'preparations':len(tasks),'unique_assignments':unique,
                               'registration':prev.parent.audit.digest(PINS)})


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=OUT)
    parser.add_argument('--workers',type=int,default=8)
    args = parser.parse_args()
    run(args.output,args.workers)
