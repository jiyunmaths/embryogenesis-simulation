"""Independent endpoint recount and adversarial sensitivity to every repaired draw."""
import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response import progenitor_erk_ligand_replay_repair as repair
from embryo.noise_formation import ligand_production
from embryo.reporting import write_json

run=repair.run
ROOT=Path(__file__).resolve().parent
METRICS=('G','N','both')


def read_end(file):
    with np.load(file) as f:
        mapping=f['receiver_map']
        outcomes={}
        for src in run.SOURCES:
            result=[]
            states=[]
            for op in run.OPS:
                x=f[src+'_'+op+'_receiver'][-1][mapping]
                g,n=x[:,:,0]/2.202,x[:,:,1]/1.856
                states.append(np.select([(g>=.8)&(n<=.1),(g<=.1)&(n>=.8)],[1,2],default=0))
            for target in (1,2):
                end,sham=states[target],states[0]
                result.append(((end==target).sum(1)>(sham==target).sum(1)) &
                              ~((end==3-target)&(sham!=3-target)).any(1))
            outcomes[src]=np.column_stack([*result,result[0]&result[1]]).astype(int)
        return outcomes


def main():
    report=json.loads((ROOT/'result.json').read_text())
    repaired={(r['spread'],r['history'],r['draw']) for r in report['repairs']}
    counts={s:np.zeros((5,3),int) for s in run.SOURCES}
    low={s:np.full((24,3,3),np.nan) for s in run.SOURCES}
    high={s:v.copy() for s,v in low.items()}
    tagged=changed=0
    starts=[]
    for dest in sorted(run.OUT.glob('s*-h*')):
        s,h=map(int,dest.name[1:].split('-h'))
        with np.load(run.parent.OUT/dest.name/'inputs.npz') as f:
            x=f['original'][:-1].reshape(-1,4)
            q=ligand_production(run.prev.parent.model.ligand(),x[:,1])
            starts.append([q[f[op]].mean()-q.mean() for op in 'GN'])
            tagged+=16*np.count_nonzero(f['labels']=='C')
        orig=json.loads((dest/'done.json').read_text())['draws']
        scores={src:[] for src in run.SOURCES}
        flag=np.zeros(16,bool)
        for d,row in enumerate(orig):
            path=dest/f'd{d}-t{row["blocks"][-1]["end"]}.npz'
            val=read_end(path)
            if (s,h,d) in repaired:
                flag[d]=True
                rdir=repair.OUT/dest.name
                corrected=json.loads((rdir/'done.json').read_text())['draws'][d]
                new=read_end(rdir/f'd{d}-t{corrected["blocks"][-1]["end"]}.npz')
                changed+=sum(np.sum(val[src]!=new[src]) for src in run.SOURCES)
                val=new
            for src,v in val.items():
                counts[src]+=v
                scores[src].append(v[0]-v[1])
        for src in run.SOURCES:
            dif=np.array(scores[src])
            low[src][h,s]=(dif[~flag].sum(0)-flag.sum())/16
            high[src][h,s]=(dif[~flag].sum(0)+flag.sum())/16
    boot=np.random.default_rng(2026112213).integers(0,24,(12000,24))
    bounds={}
    for src in run.SOURCES:
        for j,arm in enumerate(run.RECEIVERS):
            recorded=report['counts'][src][arm]['successes']
            assert np.array_equal(counts[src][j],[recorded[m] for m in METRICS])
        bounds[src]={}
        for j,m in enumerate(METRICS):
            lo,hi=low[src][:,:,j],high[src][:,:,j]
            bounds[src][m]=dict(estimate=[np.nanmean(lo),np.nanmean(hi)],
                                interval=[np.quantile(np.nanmean(lo[boot],axis=(1,2)),.0125),
                                          np.quantile(np.nanmean(hi[boot],axis=(1,2)),.9875)])
    write_json(ROOT/'endpoint_check.json',dict(counts=counts,tag_observations=tagged,
                  repaired_draws=len(repaired),changed_binary_calls=changed,worst_case_all_repaired=bounds,
                  initial_rate_difference_min_median_max=np.percentile(starts,[0,50,100],axis=0)))


if __name__=='__main__':
    main()
