"""Matched continuous ligand replay with one-way coupling to tagged receivers."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import json

import numpy as np

from benchmarks.stage_response import progenitor_erk_class_protection as parent
from embryo.noise_formation import ligand_production
from embryo.reporting import write_json

ROOT = parent.ROOT
NAME = 'progenitor-erk-ligand-replay-v1'
OUT = parent.OUT.parent/NAME
REVIEW = ROOT/'archive/study-reviews/2026-11-22-progenitor-erk-ligand-replay'
PINS = ROOT/'archive/study-launches/2026-11-22-progenitor-erk-ligand-replay/registration_pins.json'
SOURCES = ('C','random_C')
RECEIVERS = (*SOURCES,'G','N','removal')
OPS = ('sham','G','N')
prev = parent.prev
audit = prev.parent.audit
check = parent.check


class ReplayPool(prev.ArrayPool):
    """Only the first n_donor cells contribute ligand. All cells read the same F."""
    def __init__(self, cells, gains, params, ligand, n_donor):
        super().__init__(cells,gains,params,ligand)
        self.n_donor = n_donor

    def rhs(self,t,y):
        out = super().rhs(t,y)
        n = self.n_donor
        emitted = ligand_production(self.l,y[...,1:4*n:4]).sum(axis=-1)
        loss = self.l['kdf']*y[...,-3]
        out[...,-3], out[...,-2], out[...,-1] = emitted/n-loss, emitted, n*loss
        return out

    def jac(self,t,y):
        mat = super().jac(t,y)
        n, k = self.n_donor, 4*self.n
        mat[k,1:4*n:4] = mat[k+1,1:4*n:4]/n
        mat[k:k+2,4*n:k] = 0.
        mat[k+2,k] = n*self.l['kdf']
        return mat


def assignments(inp,base,draw):
    perms = inp['permutations'][inp['draw_indices'][draw]]
    tagged = np.flatnonzero(inp['labels']=='C')
    gains = np.array([base[draw] if name=='removal' else perms[parent.ARMS.index(name)]
                      for name in RECEIVERS])
    pair_array = np.stack([np.broadcast_to(tagged,(len(gains),len(tagged))),gains[:,tagged]],axis=-1)
    pairs,ids = np.unique(pair_array.reshape(-1,2),axis=0,return_inverse=True)
    return pairs,ids.reshape(len(gains),len(tagged))


def reference_blocks(source_dir, record, idx, op):
    traces = []
    left = 0
    for block in record['assignments'][idx]:
        file = source_dir/f'a{idx}-t{block["end"]}.npz'
        check(audit.digest(file)==block['sha256'],'parent trajectory integrity')
        with np.load(file) as f:
            times, values=f['times'], f[op]
        first=0 if not traces else 1
        check(np.array_equal(times,np.arange(left,block['end']+1,5.)),'donor time grid')
        traces.append(values[first:,:-2])
        left = block['end']
    return np.concatenate(traces)


def solve(task):
    out,s,h=task
    orig=parent.OUT/f's{s}-h{h}'
    record=json.loads((orig/'done.json').read_text())
    check(audit.digest(orig/'inputs.npz')==record['inputs_sha256'],'parent input')
    with np.load(orig/'inputs.npz') as f:
        inp=dict(f)
    tag=np.flatnonzero(inp['labels']=='C')
    if not len(tag):
        return 0
    dest=out/f's{s}-h{h}'
    dest.mkdir()
    original=inp['original']
    x,F=original[:-1].reshape(-1,4),original[-1]
    native=inp['gains']
    with np.load(parent.OLD/f's{s}-h{h}/inputs.npz') as f:
        check(np.array_equal(f['original'],original) and np.array_equal(f['gains'],native),'shuffle parent')
        base=f['permutations'][17:33]
    cells=[prev.parent.model.make_cell(g) for g in native]
    units=cells[0].upper_bounds
    pars,lig=prev.parent.model.params(),prev.parent.model.ligand()
    cases=[]
    for draw in range(16):
        pairs,receiver_map=assignments(inp,base,draw)
        pools, starts, reference = {}, {}, {}
        for src in SOURCES:
            idx=int(inp['draw_indices'][draw,parent.ARMS.index(src)])
            perm=inp['permutations'][idx]
            for op in OPS:
                ids=inp[op]
                check(np.isin(tag,ids).all(),'tagged cells removed')
                gs=np.r_[perm[ids],pairs[:,1]]
                key=src+'_'+op
                pools[key]=ReplayPool([cells[j] for j in gs],native[gs],pars,lig,len(ids))
                starts[key]=np.r_[x[np.r_[ids,pairs[:,0]]].ravel(),F,0.,0.]
                reference[key]=reference_blocks(orig,record,idx,op)
        min_end=max((len(tr)-1)*5 for tr in reference.values())
        current=starts.copy()
        left,right,streak=0,2600,0
        maxima=Counter()
        blocks=[]
        while streak<2 or left<min_end:
            times=np.arange(left,right+1,5.)
            ends=[2400,2600] if left==0 else [right]
            passed=np.ones(len(ends),dtype=bool)
            saved={'times':times,'pairs':pairs,'receiver_map':receiver_map}
            for key,pool in pools.items():
                src,op=key.rsplit('_',1)
                keep=inp[op]
                trace=parent.integrate(pool,current[key],times)
                check(np.isfinite(trace).all() and np.array_equal(trace[0],current[key]),'finite, continuous')
                n=len(keep)
                shadow=trace[:,4*n:-3].reshape(len(times),-1,4)
                donor=trace[:,:4*n].reshape(len(times),n,4)
                self_copy=shadow[:,receiver_map[RECEIVERS.index(src)]]
                maxima['self']=max(maxima['self'],float(np.max(abs(self_copy-donor[:,np.searchsorted(keep,tag)])/units)))
                path=reference[key]
                ref=path[left//5:right//5+1]
                if len(ref):
                    actual=np.column_stack((trace[:len(ref),:4*n],trace[:len(ref),-3]))
                    maxima['donor']=max(maxima['donor'],float(np.max(abs(actual-ref)/np.r_[np.tile(units,n),1.])))
                residual=n*(trace[:,-3]-F)-trace[:,-2]+trace[:,-1]
                maxima['budget']=max(maxima['budget'],float(np.max(abs(residual))/max(1.,n*F)))
                scaled=trace[:,:-2]/np.maximum(starts[key][:-2],pool.units)
                maxima['bounds']=max(maxima['bounds'],float(-scaled.min()),float(scaled.max()-1))
                for i,end in enumerate(ends):
                    passed[i]&=prev.valid_window(pool,trace[(times>=end-100)&(times<=end)])
                saved[key+'_receiver']=shadow
                saved[key+'_F']=trace[:,-3]
                current[key]=trace[-1].copy()
            path=dest/f'd{draw}-t{right}.npz'
            np.savez_compressed(path,**saved)
            blocks.append({'end':right,'windows':passed.tolist(),'sha256':audit.digest(path)})
            for ok in passed:
                streak=streak+1 if ok else 0
            left,right=right,right+200
        cases.append({'blocks':blocks,'maxima':dict(maxima)})
    write_json(dest/'done.json',{'draws':cases})
    return len(cases)


def main(folder,workers):
    for path,expected in json.loads(PINS.read_text())['files'].items():
        check(audit.digest(ROOT/path)==expected,'changed registration input '+path)
    folder.mkdir(parents=True,exist_ok=False)
    tasks=[(folder,s,h) for h in range(24) for s in range(3)]
    draws=0
    with ProcessPoolExecutor(workers) as pool:
        for n,job in enumerate(as_completed([pool.submit(solve,t) for t in tasks]),1):
            draws+=job.result()
            write_json(folder/'progress.json',{'preparations_checked':n,'matched_draws':draws})
    write_json(folder/'done.json',{'matched_draws':draws,'registration':audit.digest(PINS)})


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=OUT)
    parser.add_argument('--workers',type=int,default=10)
    args=parser.parse_args()
    main(args.output,args.workers)
