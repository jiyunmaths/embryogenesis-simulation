"""Repair duplicated donor cells on numerically flagged continuous replays."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import block_diag

from benchmarks.stage_response import progenitor_erk_ligand_replay_score as score
from embryo.reporting import write_json

run=score.run
check=run.check
OUT=run.OUT.with_name(run.NAME+'-checked')
PINS=run.PINS.with_name('repair_pins.json')


def pairs_to_donor(pairs,keep,perm):
    """Index in the live donor for exactly equal initial-cell and gain pairs."""
    check(np.isin(pairs[:,0],keep).all(),'all tags survive')
    return np.where(perm[pairs[:,0]]==pairs[:,1],np.searchsorted(keep,pairs[:,0]),-1)


def flags(folder):
    with gzip.open(run.parent.REVIEW/'preparations.json.gz','rt') as f:
        prior={(p['spread'],p['history']):p for p in json.load(f)}
    selected={}
    for (s,h),p in sorted(prior.items()):
        if p['sizes']['C']==0:
            continue
        dest=folder/f's{s}-h{h}'
        record=json.loads((dest/'done.json').read_text())
        cases={}
        for i,entry in enumerate(record['draws']):
            v=entry['maxima']
            reasons=[k for k in v if v[k]>(1e-9 if k in ('budget','bounds') else 1e-6)]
            with np.load(dest/f'd{i}-t{entry["blocks"][-1]["end"]}.npz') as z:
                ends={src+'_'+op:score.classify(z[src+'_'+op+'_receiver'][-1])[z['receiver_map']]
                      for src in run.SOURCES for op in run.OPS}
            scored=score.score_labels(ends)
            for src in run.SOURCES:
                diag=scored[src][src]
                orig=p['outcomes'][src][i]
                if diag['both']!=orig['two_way'] or any(diag[op][k]!=orig['depletions'][op][k]
                     for op in 'GN' for k in ('net_tagged_target','new_opposite','direction')):
                    reasons.append('diagonal_'+src)
            if reasons:
                cases[i]=reasons
        selected[(s,h)]=cases
    return selected


class Forced:
    def __init__(self,inp,src,op,draw,pairs):
        model=run.prev.parent.model
        keep=inp[op]
        self.n=len(keep)
        perm=inp['permutations'][inp['draw_indices'][draw,run.parent.ARMS.index(src)]]
        native=inp['gains']
        self.pool=model.X.Pool([model.make_cell(g) for g in native[perm[keep]]],model.ligand())
        x=inp['original'][:-1].reshape(-1,4)
        self.start=np.r_[x[keep].ravel(),inp['original'][-1],0.,0.]
        self.mapped=pairs_to_donor(pairs,keep,perm)
        self.other=np.flatnonzero(self.mapped<0)
        self.cells=[model.make_cell(native[g]) for g in pairs[self.other,1]]
        self.rx=x[pairs[self.other,0]].ravel()
        self.unit=self.pool.cells[0].upper_bounds
        self.scale=self.pool.scale()
        self.inputF=inp['original'][-1]

    def solve(self,clock,method):
        t=(float(clock[0]),float(clock[-1]))
        opts=dict(rtol=2e-12,atol=2e-14,max_step=4.)
        src=solve_ivp(self.pool.rhs,t,self.start,method=method,dense_output=True,jac=self.pool.jac,**opts)
        check(src.success,'repair donor integration')
        donor=src.sol(clock).T
        self.start=donor[-1].copy()
        levels=donor[:,-3]
        full=donor[:,:-3].reshape(len(clock),self.n,4)
        shadow=np.empty((len(clock),len(self.mapped),4))
        same=self.mapped>=0
        shadow[:,same]=full[:,self.mapped[same]]
        def rhs(t,y):
            F=src.sol(t)[-3]
            return np.concatenate([c.rhs(x,F) for c,x in zip(self.cells,y.reshape(-1,4))])
        def jac(t,y):
            F=src.sol(t)[-3]
            return block_diag(*(c.jacobian(x,F) for c,x in zip(self.cells,y.reshape(-1,4))))
        if len(self.other):
            alt='Radau' if method=='BDF' else 'BDF'
            r=solve_ivp(rhs,t,self.rx,method=alt,t_eval=clock,jac=jac,**opts)
            check(r.success and np.array_equal(clock,r.t),'repair receiver integration')
            shadow[:,self.other]=r.y.T.reshape(len(clock),-1,4)
            self.rx=r.y[:,-1].copy()
        return donor,levels,shadow

    def window(self,d,sh):
        # Include every donor variable, the ligand, and all forced responses.
        labels=score.classify(np.concatenate([d[:,:-3].reshape(len(d),self.n,4),sh],axis=1))
        if not np.all(labels==labels[-1]):
            return False
        if max(np.max(np.ptp(d[:,:-2],axis=0)/self.scale),np.max(np.ptp(sh,axis=0)/self.unit))>1e-6:
            return False
        for y,x in zip(d,sh):
            if np.max(abs(self.pool.rhs(0.,y)[:-2])/self.scale)>1e-6:
                return False
            if any(np.max(abs(c.rhs(x[j],y[-3]))/self.unit)>1e-6 for c,j in zip(self.cells,self.other)):
                return False
        return True


def repair_draw(args):
    folder,s,h,draw,reasons=args
    root=run.parent.OUT/f's{s}-h{h}'
    dest=folder/root.name
    with np.load(root/'inputs.npz') as f: inp=dict(f)
    with np.load(run.parent.OLD/root.name/'inputs.npz') as f: base=f['permutations'][17:33]
    pairs,indices=run.assignments(inp,base,draw)
    parent_record=json.loads((root/'done.json').read_text())
    systems={}
    refs={}
    for src in run.SOURCES:
        idx=inp['draw_indices'][draw,run.parent.ARMS.index(src)]
        for op in run.OPS:
            key=src+'_'+op
            refs[key]=run.reference_blocks(root,parent_record,idx,op)
            systems[key]=[Forced(inp,src,op,draw,pairs) for _ in range(2)]
    minimum=max((len(ref)-1)*5 for ref in refs.values())
    maxima={k:0. for k in ('budget','bounds','self','donor')}
    limits={k:0. for k in ('donor_between_solvers','ligand_between_solvers','receivers_between_solvers',
                              'original_distinct_receiver','original_same_receiver')}
    agree=True
    left,right,streak=0,2600,0
    blocks=[]
    while streak<2 or left<minimum:
        ts=np.arange(left,right+1,5.)
        ends=[2400,2600] if left==0 else [right]
        passed=np.ones(len(ends),dtype=bool)
        save={'times':ts,'pairs':pairs,'receiver_map':indices}
        original=run.OUT/root.name/f'd{draw}-t{right}.npz'
        for key,(r,b) in systems.items():
            donor,F,sh=r.solve(ts,'Radau')
            d2,F2,rx=b.solve(ts,'BDF')
            check(np.isfinite(donor).all() and np.isfinite(sh).all() and np.isfinite(rx).all() and np.isfinite(d2).all(),'finite')
            save[key+'_receiver'],save[key+'_F']=sh,F
            limits['receivers_between_solvers']=max(limits['receivers_between_solvers'],float(np.max(abs(sh-rx)/r.unit)))
            limits['donor_between_solvers']=max(limits['donor_between_solvers'],float(np.max(abs(donor[:,:-2]-d2[:,:-2])/r.scale)))
            limits['ligand_between_solvers']=max(limits['ligand_between_solvers'],float(np.max(abs(F-F2))))
            agree &= np.array_equal(score.classify(sh[-1]),score.classify(rx[-1]))
            if original.exists():
                with np.load(original) as old:
                    err=abs(old[key+'_receiver']-sh)/r.unit
                for kind,which in [('same',r.mapped>=0),('distinct',r.mapped<0)]:
                    k='original_'+kind+'_receiver'
                    if np.any(which):
                        limits[k]=max(limits[k],float(err[:,which].max()))
            ref=refs[key][left//5:right//5+1]
            if len(ref):
                unit=np.r_[np.tile(r.unit,r.n),1.]
                maxima['donor']=max(maxima['donor'],float(np.max(abs(donor[:len(ref),:-2]-ref)/unit)))
            for d,shadows in ((donor,sh),(d2,rx)):
                budget=r.n*(d[:,-3]-r.inputF)-d[:,-2]+d[:,-1]
                maxima['budget']=max(maxima['budget'],float(np.max(abs(budget))/max(1.,r.n*r.inputF)))
                scaled=d[:,:-2]/r.scale
                sc=shadows/r.unit
                maxima['bounds']=max(maxima['bounds'],float(-scaled.min()),float(scaled.max()-1),float(-sc.min()),float(sc.max()-1))
            for j,end in enumerate(ends):
                where=(ts>=end-100)&(ts<=end)
                passed[j] &= r.window(donor[where],sh[where]) and b.window(d2[where],rx[where])
        path=dest/f'd{draw}-t{right}.npz'
        np.savez_compressed(path,**save)
        blocks.append({'end':right,'windows':passed.tolist(),'sha256':run.audit.digest(path)})
        for ok in passed: streak=streak+1 if ok else 0
        left,right=right,right+200
    return s,h,draw,{'blocks':blocks,'maxima':maxima,'repair':{'reasons':reasons,'limits':limits,'classes_agree':bool(agree)}}


def main(folder,workers):
    for path,expected in json.loads(PINS.read_text())['files'].items():
        check(run.audit.digest(run.ROOT/path)==expected,'repair input hash '+path)
    done=json.loads((run.OUT/'done.json').read_text())
    selected=flags(run.OUT)
    folder.mkdir(parents=True,exist_ok=False)
    records={}
    jobs=[]
    for (s,h),cases in selected.items():
        orig=run.OUT/f's{s}-h{h}'
        dest=folder/orig.name
        if not cases:
            continue
        dest.mkdir()
        rec=json.loads((orig/'done.json').read_text())
        records[s,h]=rec
        for i,d in enumerate(rec['draws']):
            if i in cases:
                jobs.append((folder,s,h,i,cases[i]))
    repair_info=[]
    with ProcessPoolExecutor(workers) as pool:
        for s,h,i,r in pool.map(repair_draw,jobs):
            records[s,h]['draws'][i]=r
            repair_info.append(dict(spread=s,history=h,draw=i,**r['repair'],maxima=r['maxima']))
    for (s,h),record in records.items(): write_json(folder/f's{s}-h{h}'/'done.json',record)
    write_json(folder/'repair.json',{'cases':repair_info,'pins':run.audit.digest(PINS)})
    write_json(folder/'done.json',done)


def score_corrected(folder,workers):
    repairs=json.loads((folder/'repair.json').read_text())['cases']
    with TemporaryDirectory() as scratch:
        view=Path(scratch)
        (view/'done.json').symlink_to(folder/'done.json')
        for orig in run.OUT.glob('s*-h*'):
            dest=view/orig.name
            fixed=folder/orig.name
            if not fixed.exists():
                dest.symlink_to(orig,target_is_directory=True)
                continue
            dest.mkdir()
            (dest/'done.json').symlink_to(fixed/'done.json')
            for i,row in enumerate(json.loads((fixed/'done.json').read_text())['draws']):
                owner=fixed if 'repair' in row else orig
                for b in row['blocks']:
                    name=f'd{i}-t{b["end"]}.npz'
                    (dest/name).symlink_to(owner/name)
        score.main(view,run.REVIEW,workers)
    path=run.REVIEW/'result.json'
    summary=json.loads(path.read_text())
    summary['repairs']=repairs
    summary['qualified'] &= all(r['classes_agree'] and max(v for k,v in r['limits'].items()
                    if 'between_solvers' in k)<=1e-6 for r in repairs)
    write_json(path,summary)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=OUT)
    parser.add_argument('--workers',type=int,default=6)
    parser.add_argument('--score',action='store_true')
    args=parser.parse_args()
    if args.score:
        score_corrected(args.output,args.workers)
    else:
        main(args.output,args.workers)
