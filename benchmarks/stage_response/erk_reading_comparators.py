"""Compare ERK duration with intensity averaging and a prespecified sampling schedule."""
import argparse
import json
from itertools import combinations
from pathlib import Path

import numpy as np

from benchmarks.stage_response import sustained_erk_gata6 as movie
from benchmarks.stage_response.sustained_erk_gata6_audit import native_rows, newton_predict

ROOT = movie.ROOT
LAUNCH = ROOT/'archive/study-launches/2026-11-24-erk-reading-comparators'
OUT = ROOT/'archive/study-reviews/2026-11-24-erk-reading-comparators'
PROTOCOL = ROOT/'docs/formation_and_erk_registration.md'
CSV = movie.DATA/'Lineage_2hr.csv'
SEED = 2026112401


def features(rows):
    ranks = np.array([r['ranks'] for r in rows])
    mean = np.array([r['mean_rank'] for r in rows])
    duration = np.array([r['duration'] for r in rows])
    sets = {'duration':duration[:,None],'mean':mean[:,None],'mean_and_duration':np.column_stack([mean,duration])}
    for j,t in enumerate(movie.TIMES):
        sets[f'frame_{t}'] = ranks[:,j,None]
    for (i,t),(j,s) in combinations(enumerate(movie.TIMES),2):
        if s-t>=30:
            sets[f'pair_{t}_{s}'] = ((ranks[:,i]+ranks[:,j])/2)[:,None]
    return sets


def register():
    input_files = [CSV,PROTOCOL,Path(__file__),Path(movie.__file__),movie.REVIEW/'summary.json',
                   movie.REVIEW/'predictions.json',Path(__file__).with_name('sustained_erk_gata6_audit.py')]
    reg = dict(protocol=PROTOCOL.name,seed=SEED,inputs={str(p):movie.sha(p) for p in input_files},
               frames=list(movie.TIMES), minimum_pair_gap_minutes=30,bootstrap_draws=10000,
               known='Prior rank-duration scores, all-frame average review and review estimates were visible.')
    LAUNCH.mkdir(exist_ok=True,parents=True)
    with (LAUNCH/'registration.json').open('x') as f:
        json.dump(reg,f,indent=2)


def run():
    pin = LAUNCH/'registration.json'
    for path,digest in json.loads(pin.read_text())['inputs'].items():
        if movie.sha(Path(path))!=digest:
            raise ValueError(f'Registered input changed: {path}')
    cells,_,_=movie.read_tracks(CSV)
    raw = native_rows()
    for r in cells:
        other=raw[r['embryo'],r['track']]
        assert r['truth']==other['truth'] and r['stage']==other['stage']
        np.testing.assert_allclose(r['ranks'],other['ranks'],rtol=0,atol=1e-14)
    old=json.loads((movie.REVIEW/'predictions.json').read_text())
    report,archive,nulls={}, {}, {}
    max_error=0.
    comparisons=0
    for ep,(pos,neg) in movie.ENDPOINTS.items():
        rows=[r for r in cells if r['truth'] in pos|neg]
        names,unit,counts=np.unique([r['embryo'] for r in rows],return_inverse=True,return_counts=True)
        stage=np.array([movie.STAGES.index(r['stage']) for r in rows])
        y=np.array([int(r['truth'] in pos) for r in rows])
        w=1/counts[unit]
        X=features(rows)
        native=features([raw[r['embryo'],r['track']] for r in rows])
        old_by_id={(r['embryo'],r['track']):r for r in old[ep]}
        probabilities,losses,aucs={},{},{}
        for model,x in X.items():
            p=np.empty(len(y))
            local_loss,local_auc=[],[]
            for idx,_ in enumerate(names):
                test=unit==idx
                p[test]=movie.forecast(stage,x,y,w,~test)
                independent=newton_predict(native[model],stage,y,~test,w)
                max_error=max(max_error,float(abs(p[test]-independent).max()))
                comparisons+=int(test.sum())
                local_loss.append(-np.log(np.where(y[test],p[test],1-p[test])).mean())
                a=movie.auc(y[test],p[test])
                local_auc.append(np.nan if a is None else a)
            if model in ('frame_0','mean','duration'):
                key={'frame_0':'early','mean':'mean_rank','duration':'duration'}[model]
                np.testing.assert_allclose(p,[old_by_id[r['embryo'],r['track']]['p'][key] for r in rows],rtol=0,atol=1e-10)
            losses[model]=np.array(local_loss)
            aucs[model]=np.array(local_auc)
            probabilities[model]=p
        for prefix,label in [('frame_','typical_single'),('pair_','typical_spaced_pair')]:
            keys=[k for k in X if k.startswith(prefix)]
            losses[label]=np.mean([losses[k] for k in keys],axis=0)
            aucs[label]=np.mean([aucs[k] for k in keys],axis=0)
        embryo_stages=np.array([stage[unit==j][0] for j in range(len(names))])
        groups={'all':np.arange(len(names)),**{s:np.flatnonzero(embryo_stages==j) for j,s in enumerate(movie.STAGES)}}
        results={}
        rng=np.random.default_rng(SEED)
        samples={key:rng.choice(g,size=(10000,len(g))) for key,g in groups.items()}
        for key,g in groups.items():
            values={}
            for k,v in losses.items():
                values[k]=dict(logloss=float(v[g].mean()),auc=float(np.nanmean(aucs[k][g])))
            results[key]=dict(embryos=len(g),cells=int(counts[g].sum()),models=values,contrasts={})
        contrasts=[(a,'duration') for a in ['typical_single','typical_spaced_pair','pair_0_60','mean','frame_0']]
        contrasts.append(('mean','mean_and_duration'))
        for a,b in contrasts:
            gain=losses[a]-losses[b]
            for key,g in groups.items():
                ci=np.quantile(gain[samples[key]].mean(1),[.025,.975])
                results[key]['contrasts'][f'{b}_over_{a}']=dict(gain=float(gain[g].mean()),interval=ci.tolist(),
                    improved=int((gain[g]>0).sum()))
            early,late=movie.STAGES
            contrast=gain[samples[late]].mean(1)-gain[samples[early]].mean(1)
            results.setdefault('late_minus_early',{})[f'{b}_over_{a}']=dict(
                difference=float(gain[groups[late]].mean()-gain[groups[early]].mean()),interval=np.quantile(contrast,[.025,.975]).tolist())
        report[ep]=results
        archive[ep]=[dict(embryo=str(u),stage=movie.STAGES[embryo_stages[j]],cells=int(counts[j]),
                          logloss={k:float(v[j]) for k,v in losses.items()}) for j,u in enumerate(names)]
        nulls[ep+'_p']=np.column_stack(list(probabilities.values()))
        nulls[ep+'_keys']=np.array(list(probabilities))
        nulls[ep+'_cells']=np.array([[r['embryo'],r['track']] for r in rows])
    assert max_error<1e-6
    OUT.mkdir(parents=True,exist_ok=True)
    for name,obj in [('summary',report),('folds',archive),('audit',dict(probabilities_checked=comparisons,
         maximum_error=max_error,source_tracks=len(raw),registration_sha256=movie.sha(pin)))]:
        (OUT/(name+'.json')).write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')
    np.savez_compressed(OUT/'probabilities.npz',**nulls)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=['register','run'])
    args=parser.parse_args()
    (register if args.action=='register' else run)()
