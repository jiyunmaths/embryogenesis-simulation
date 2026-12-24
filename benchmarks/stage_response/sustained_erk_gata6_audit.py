"""Rebuild eligible cells and features from native CSV, then refit the held-out forecasts."""
import csv
import itertools
import json
import sqlite3
from collections import Counter

import numpy as np
from scipy.special import expit

from benchmarks.stage_response.progenitor_circuit_erk_order import sha
from benchmarks.stage_response.progenitor_erk_reporter_precision import DATA, HASHES
from benchmarks.stage_response.sustained_erk_gata6 import REVIEW, PROTOCOL


def native_rows():
    path = DATA/'Lineage_2hr.csv'
    assert sha(path)==HASHES[path.name]
    db = sqlite3.connect(':memory:')
    db.execute('create table movie(e, id, stage, t integer, value real, good integer, endpoint)')
    with path.open(newline='') as f:
        for r in csv.DictReader(f):
            if r['TE.ICM'] != 'ICM' or r['Stage'] not in ('32_64','64_128'):
                continue
            value = float(r['Value'])
            tags = set(r['Label'].split(';'))
            clean = not tags.intersection(('Mitosis','Apoptosis','Bad Segmentation'))
            good = int(clean and np.isfinite(value) and value>0)
            marker = r['Identity'] if clean and 'DN' not in tags and r['Identity'] in ('DP','PrE','EPI') else None
            db.execute('insert into movie values(?,?,?,?,?,?,?)',
                       (r['Embryo.Id'],r['MtUniqueID'],r['Stage'],int(r['TimeM']),value,good,marker))
    query = '''
        with ranked as (
            select e,id,t,value,
              rank() over (partition by e,t order by value) as lowrank,
              count(*) over (partition by e,t,value) as tied,
              count(*) over (partition by e,t) as n
            from movie where good=1 and t between 0 and 60
        )
        select p.e,p.id,m.stage,m.endpoint,p.t,(2.0*p.lowrank+p.tied-2)/p.n-1
        from ranked p join movie m on m.e=p.e and m.id=p.id
        where m.t=115 and m.endpoint is not null order by p.e,p.id,p.t
    '''
    traces = {}
    for key,entries in itertools.groupby(db.execute(query),key=lambda row:row[:4]):
        values = list(entries)
        if [k[4] for k in values] != list(range(0,61,5)):
            continue
        embryo,track,stage,label = key
        ranks = np.array([k[-1] for k in values])
        high = [int(x>0) for x in ranks]
        duration = sum(2.5*(a+b) for a,b in zip(high,high[1:]))
        average = sum((a+b)/2 for a,b in zip(ranks,ranks[1:]))/12
        longest = max([len(list(block))-1 for active,block in itertools.groupby(high) if active] or [0])
        traces[embryo,track] = dict(stage=stage,truth=label, ranks=ranks, early=ranks[0], minute60=ranks[-1],
                                     duration=duration,mean_rank=average,longest_run=5*longest)
    db.close()
    return traces


def newton_predict(x,ages,y,train,w):
    # Fit penalized score equations with Newton's method instead of numerical minimization.
    train_w = w[train]/w[train].sum()
    center = train_w@x[train]
    var = train_w@((x[train]-center)**2)
    z = (x-center)/np.where(var>0,np.sqrt(var),1.)
    mat = np.column_stack((ages==0,ages==1,z))
    obs = np.vstack((mat[train],np.eye(2,mat.shape[1])))
    target = np.r_[y[train],.5,.5]
    mass = np.r_[w[train],1.,1.]
    regularizer = np.diag([0.,0.]+[1.]*x.shape[1])
    beta = np.zeros(mat.shape[1])
    for _ in range(40):
        p = expit(obs@beta)
        score = obs.T@(mass*(target-p))-regularizer@beta
        if max(abs(score))<1e-12:
            break
        curvature = (obs.T*(mass*p*(1-p)))@obs+regularizer
        beta += np.linalg.solve(curvature,score)
    else:
        raise ValueError('Independent solver failed')
    return expit(mat[~train]@beta)


def main():
    native = native_rows()
    saved = json.loads((REVIEW/'tracks.json').read_text())
    assert len(saved['included'])==len(native)
    for row in saved['included']:
        raw = native[row['embryo'],row['track']]
        assert row['truth']==raw['truth'] and row['stage']==raw['stage']
        for name in ('ranks','early','minute60','duration','mean_rank','longest_run'):
            np.testing.assert_allclose(raw[name],row[name],atol=2e-13,rtol=0)
    results = json.loads((REVIEW/'summary.json').read_text())
    predictions = json.loads((REVIEW/'predictions.json').read_text())
    assert results['sha256'][PROTOCOL.name]==sha(PROTOCOL)
    maximum, total = 0.,0
    features = {'stage':[],'early':['early'],'duration':['duration'],'early_duration':['early','duration'],
                'minute60':['minute60'],'bookends':['early','minute60'],
                'bookends_duration':['early','minute60','duration'],'mean_rank':['mean_rank'],
                'longest_run':['longest_run']}
    for endpoint in ('any_gata6','gata6_only','single_positive'):
        keys = sorted(k for k,r in native.items() if endpoint!='single_positive' or r['truth']!='DP')
        records = {(r['embryo'],r['track']):r for r in predictions[endpoint]}
        assert set(keys)==set(records)
        ages = np.array([int(native[k]['stage']=='64_128') for k in keys])
        units = np.array([k[0] for k in keys])
        counts = Counter(units)
        w = np.array([1/counts[e] for e in units])
        y = np.array([int(native[k]['truth']!='EPI' if endpoint=='any_gata6' else native[k]['truth']=='PrE')
                      for k in keys])
        assert [records[k]['truth'] for k in keys]==list(y)
        for model,fs in features.items():
            x = np.array([[native[k][feature] for feature in fs] for k in keys],dtype=float)
            p = np.empty(len(y))
            for e in counts:
                p[units==e] = newton_predict(x,ages,y,units!=e,w)
            saved_p = np.array([records[k]['p'][model] for k in keys])
            maximum = max(maximum,float(np.abs(p-saved_p).max()))
            losses = [-np.mean(np.log(np.where(y[units==e],p[units==e],1-p[units==e]))) for e in counts]
            assert abs(np.mean(losses)-results['endpoints'][endpoint]['models'][model]['logloss'])<1e-7
            total += len(keys)
    assert maximum<1e-6
    details = dict(status='passed',verified_cells=len(native),verified_predictions=total,
                   endpoint_definitions=3,models_per_endpoint=9,maximum_probability_difference=maximum,
                   hashes={f:sha(REVIEW/f) for f in ('summary.json','tracks.json','predictions.json','folds.json')})
    (REVIEW/'audit.json').write_text(json.dumps(details,indent=2)+'\n')
    print(json.dumps(details,indent=2))


if __name__ == '__main__':
    main()
