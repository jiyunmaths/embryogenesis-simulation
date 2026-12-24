"""Predict linked GATA6 staining using matched single readings and sustained ERK-KTR."""
import csv
import json
from collections import Counter, defaultdict
from itertools import groupby
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import rankdata

from benchmarks.stage_response.progenitor_erk_rank_endpoint import DATA, FLAGS, STAGES, cohort
from benchmarks.stage_response.progenitor_circuit_erk_order import ROOT, sha

REVIEW = ROOT / 'archive/study-reviews/2026-11-23-sustained-erk-gata6'
PROTOCOL = ROOT / 'docs/sustained_erk_gata6_protocol.md'
TIMES = tuple(range(0, 61, 5))
MODELS = {
    'stage': (), 'early': ('early',), 'duration': ('duration',), 'early_duration': ('early','duration'),
    'minute60': ('minute60',), 'bookends': ('early','minute60'),
    'bookends_duration': ('early','minute60','duration'), 'mean_rank': ('mean_rank',),
    'longest_run': ('longest_run',),
}
ENDPOINTS = {
    'any_gata6': ({'PrE','DP'}, {'EPI'}),
    'gata6_only': ({'PrE'}, {'DP','EPI'}),
    'single_positive': ({'PrE'}, {'EPI'}),
}


def trajectory_features(ranks):
    ranks = np.asarray(ranks, dtype=float)
    if ranks.shape != (len(TIMES),) or not np.isfinite(ranks).all():
        raise ValueError('Expected a complete first-hour rank path')
    high = ranks > 0
    runs = [sum(1 for _ in group) for active, group in groupby(high) if active]
    weights = np.array([.5] + [1.]*(len(ranks)-2) + [.5])
    return dict(early=float(ranks[0]), minute60=float(ranks[-1]), duration=float(5*(high@weights)),
                mean_rank=float((ranks@weights)/weights.sum()), longest_run=5*(max(runs,default=1)-1))


def read_tracks(path):
    roster = [r for r in cohort(path) if r['stage'] in STAGES]
    endpoints = {(r['embryo'],r['track']):r for r in roster if r['primary']}
    panels = defaultdict(list)
    status = {}
    with path.open(newline='') as file:
        for r in csv.DictReader(file):
            t = int(r['TimeM'])
            if t not in TIMES or r['Stage'] not in STAGES:
                continue
            key = r['Embryo.Id'], r['MtUniqueID'], t
            if r['TE.ICM'] != 'ICM' and key[:2] not in endpoints:
                continue
            if key in status:
                raise ValueError(f'Duplicate track observation: {key}')
            value = float(r['Value'])
            if r['TE.ICM'] != 'ICM':
                status[key] = 'outside ICM'
            elif FLAGS.intersection(r['Label'].split(';')):
                status[key] = 'quality flag'
            elif not np.isfinite(value) or value<=0:
                status[key] = 'invalid ratio'
            else:
                status[key] = 'valid'
                panels[key[0],t].append((key[1],value))
    ranks = {}
    for (unit,t),panel in panels.items():
        centered = 2*(rankdata([value for _,value in panel])-.5)/len(panel)-1
        for (track,_),rank in zip(panel, centered, strict=True):
            ranks[unit,track,t] = float(rank)
    included, excluded = [], []
    for key,cell in endpoints.items():
        invalid = {t:status.get((*key,t),'absent') for t in TIMES if (*key,t) not in ranks}
        if invalid:
            excluded.append(dict(embryo=key[0], track=key[1], stage=cell['stage'],
                                 truth=cell['primary'], unavailable=invalid))
            continue
        path_ranks = [ranks[(*key,t)] for t in TIMES]
        if abs(path_ranks[0]-cell['rank'])>1e-12:
            raise ValueError('Initial rank differs from the native single-reading cohort')
        included.append(dict(embryo=key[0],track=key[1],stage=cell['stage'],truth=cell['primary'],
                             ranks=path_ranks, **trajectory_features(path_ranks)))
    flow = dict(starting_icm=len(roster), linked_baseline=len(endpoints), complete=len(included),
                baseline_reasons=dict(Counter(r['reason'] for r in roster)),
                excluded_by_class=dict(Counter(r['truth'] for r in excluded)),
                complete_by_stage={s:dict(Counter(r['truth'] for r in included if r['stage']==s)) for s in STAGES})
    return included,excluded,flow


def forecast(stage, x, y, weight, train, n_stages=len(STAGES)):
    # Apply the training transform to both sides of the fold.
    xt = x[train]
    mean = np.average(xt,weights=weight[train],axis=0)
    scale = np.sqrt(np.average((xt-mean)**2,weights=weight[train],axis=0))
    x = (x-mean)/np.where(scale>0,scale,1.)
    design = np.column_stack((np.eye(n_stages)[stage],x))
    pseudo = np.eye(n_stages,design.shape[1])
    mat = np.vstack((design[train],pseudo))
    target = np.r_[y[train],[.5]*n_stages]
    w = np.r_[weight[train],np.ones(n_stages)]
    penalty = np.r_[np.zeros(n_stages),np.ones(x.shape[1])]

    def objective(beta):
        logits = mat@beta
        loss = w@(np.logaddexp(0.,logits)-target*logits) + .5*(penalty*beta)@beta
        gradient = mat.T@(w*(expit(logits)-target)) + penalty*beta
        return loss,gradient

    initial = np.zeros(mat.shape[1])
    opt = minimize(objective, initial, jac=True, method='L-BFGS-B',options={'ftol':1e-15,'gtol':1e-10})
    if not np.all(np.isfinite(opt.x)) or np.linalg.norm(opt.jac,ord=np.inf)>2e-6:
        raise RuntimeError('Held-out fold logistic fit failed to converge')
    return expit(design[~train]@opt.x)


def auc(truth,p):
    diff = p[truth==1,None] - p[truth==0]
    return float(((diff>0)+.5*(diff==0)).mean()) if diff.size else None


def evaluate(cells, positive, negative, stages=STAGES):
    rows = [r for r in cells if r['truth'] in positive|negative]
    ids,group,counts = np.unique([r['embryo'] for r in rows],return_inverse=True,return_counts=True)
    stage = np.array([stages.index(r['stage']) for r in rows])
    truth = np.array([int(r['truth'] in positive) for r in rows])
    w = 1/counts[group]
    records = [dict(embryo=r['embryo'],track=r['track'],truth=int(y),p={}) for r,y in zip(rows,truth)]
    scores = {}
    folds = [dict(embryo=str(u), stage=rows[np.flatnonzero(group==j)[0]]['stage'], cells=int(counts[j]),
                  positive=int(truth[group==j].sum()), models={}) for j,u in enumerate(ids)]
    for model,features in MODELS.items():
        x = np.array([[r[k] for k in features] for r in rows],dtype=float)
        for j,fold in enumerate(folds):
            test = group==j
            p = forecast(stage,x,truth,w,~test,n_stages=len(stages))
            if not np.all((p>0)&(p<1)):
                raise ValueError('Invalid held-out probabilities')
            for i,prediction in zip(np.flatnonzero(test),p,strict=True):
                records[i]['p'][model] = float(prediction)
            y = truth[test]
            fold['models'][model] = dict(logloss=float(-np.where(y,np.log(p),np.log1p(-p)).mean()),
                                         brier=float(((y-p)**2).mean()), auc=auc(y,p))
        metrics = [f['models'][model] for f in folds]
        scores[model] = {}
        for metric in ('logloss','brier','auc'):
            values = [v[metric] for v in metrics if v[metric] is not None]
            scores[model][metric] = float(np.mean(values)) if values else None
    rng = np.random.Generator(np.random.PCG64(2026112315))
    draws = rng.integers(len(folds),size=(10000,len(folds)))
    contrasts = {}
    for a,b in [('early','duration'),('early','early_duration'),('minute60','duration'),
                ('minute60','early_duration'),('bookends','bookends_duration'),('early','mean_rank'),
                ('early','longest_run'),('stage','early')]:
        gain = np.array([f['models'][a]['logloss']-f['models'][b]['logloss'] for f in folds])
        contrasts[a+'_to_'+b] = dict(gain=float(gain.mean()), interval=np.quantile(gain[draws].mean(axis=1),
                                          [.025,.975]).tolist(), embryos_improved=int((gain>0).sum()),
                                     by_stage={s:float(gain[[f['stage']==s for f in folds]].mean()) for s in stages})
    return dict(cells=len(rows),positive=int(truth.sum()),embryos=len(folds),
                embryos_for_auc=sum(0<f['positive']<f['cells'] for f in folds), models=scores,
                contrasts=contrasts),folds,records


def main():
    table = DATA/'Lineage_2hr.csv'
    cells,excluded,flow = read_tracks(table)
    summaries, folds, predictions = {}, {}, {}
    for name,(pos,neg) in ENDPOINTS.items():
        summaries[name],folds[name],predictions[name] = evaluate(cells,pos,neg)
    REVIEW.mkdir(parents=True,exist_ok=True)
    files = dict(summary=dict(flow=flow,endpoints=summaries,sha256={p.name:sha(p) for p in
                       (table,PROTOCOL,Path(__file__))}), tracks=dict(included=cells,excluded=excluded),
                 folds=folds,predictions=predictions)
    for name,value in files.items():
        (REVIEW/(name+'.json')).write_text(json.dumps(value,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(flow=flow,primary=summaries['any_gata6']),indent=2))


if __name__ == '__main__':
    main()
