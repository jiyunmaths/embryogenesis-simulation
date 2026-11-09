"""Control-trained cultured-marker classification; no new dynamics or late data."""
from collections import defaultdict
from datetime import datetime, timezone
import itertools
import json
from pathlib import Path
import sys
import time
import numpy as np
from scipy.special import expit, logit

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import observation_bridge as b

ROOT=b.BASE/'endpoint-observation-v1'
CLASSES=['EPI','PRE','DP','DN']
ARMS=['Control','PD03_1']


def load_endpoints():
    prep=b.read(b.INPUT/'preparation.json')
    if prep['protocol_sha256']!=b.digest(HERE/'protocol.json'):raise ValueError('Changed original protocol')
    for name in ['calibration_cells.json','split.json']:
        if b.digest(b.INPUT/name)!=prep['artifacts'][name]:raise ValueError('Changed prepared data')
    records=[r for r in b.read(b.INPUT/'split.json')['records'] if r['split']=='calibration']
    if len(records)!=26 or len({r['collection_date'] for r in records})!=4:raise ValueError('Unexpected endpoint cohort')
    by_id={r['Embryo_ID']:r for r in records}
    rows=[r for r in b.read(b.INPUT/'calibration_cells.json') if r['Embryo_ID'] in by_id and r['TE_ICM']=='ICM']
    seen={};duplicates=0
    for r in rows:
        key=(r['Embryo_ID'],r['Cell_ID']);record=by_id[r['Embryo_ID']]
        if r['Treatment']!=record['Treatment'] or r['Experiment']!=record['Experiment'] or r['Treatment'] not in ARMS:
            raise ValueError('Endpoint metadata mismatch')
        if r['Identity.km'] not in CLASSES:raise ValueError('Missing author class')
        if key in seen:
            if r!=seen[key]:raise ValueError('Conflicting cell ID')
            duplicates+=1
        seen[key]=r
    if {r['Embryo_ID'] for r in rows}!=set(by_id):raise ValueError('Missing endpoint embryo')
    return rows,sorted({r['Experiment'] for r in records}),records,duplicates


def fit_centroids(rows):
    x,_=b.arrays(rows);weights=b.nested_weights(rows)
    scale=np.subtract(*np.quantile(x,[.75,.25],axis=0))
    if np.any(scale<=0):raise ValueError('Zero marker IQR')
    centers={}
    for label in CLASSES:
        mask=np.array([r['Identity.km']==label for r in rows])
        if mask.any():centers[label]=np.average(x[mask],weights=weights[mask],axis=0).tolist()
    return dict(centers=centers,scale=scale.tolist(),unsupported=[c for c in CLASSES if c not in centers])


def predict_centroids(rows,model):
    x,_=b.arrays(rows);classes=[c for c in CLASSES if c in model['centers']]
    centers=np.array([model['centers'][c] for c in classes]);scale=np.array(model['scale'])
    distance=np.sum(((x[:,None,:]-centers[None,:,:])/scale)**2,axis=2)
    return [classes[i] for i in np.argmin(distance,axis=1)]


def evaluate(rows,predictions):
    out={}
    for arm in ARMS:
        indices=[i for i,r in enumerate(rows) if r['Treatment']==arm]
        subset=[rows[i] for i in indices];labels=[predictions[i] for i in indices]
        m=b.metrics(subset,[x=='EPI' for x in labels])
        w=b.nested_weights(subset);confusion={c:{d:0 for d in CLASSES+['non-EPI']} for c in CLASSES}
        recall={}
        for r,p in zip(subset,labels):confusion[r['Identity.km']][p]+=1
        for c in CLASSES:
            mask=np.array([r['Identity.km']==c for r in subset]);correct=np.array([p==c for p in labels])
            recall[c]=float(w[mask & correct].sum()/w[mask].sum()) if mask.any() else None
        m.update(confusion_by_author_class=confusion,per_class_recall=recall)
        out[arm]=m
    effects=[]
    for control in out['Control']['litters']:
        treated=next(r for r in out['PD03_1']['litters'] if r['experiment']==control['experiment'])
        effects.append(dict(experiment=control['experiment'],observed=treated['observed']-control['observed'],
                            predicted=treated['predicted']-control['predicted'],error=treated['error']-control['error']))
    passed=(all(abs(r['error'])<=.1 for arm in ARMS for r in out[arm]['litters']) and
            all(abs(r['error'])<=.1 for r in effects) and
            all(out[a]['balanced_accuracy'] is not None and out[a]['balanced_accuracy']>=.8 for a in ARMS))
    return dict(arms=out,effects=effects,measurement_passed=passed)


def mapping_check(rows,model):
    x,_=b.arrays(rows);base=b.raw_class(x,model['thresholds']);cuts=b.model_cuts();alpha=b.PARAMETERS['alpha']
    preserving=True;bounded=True;sets=0
    for factors in itertools.product([.9,1.,1.1],repeat=2):
        cc=cuts*factors
        for widths in itertools.product(b.WIDTHS,repeat=2):
            y=alpha*expit(logit(cc/alpha)+(x-model['thresholds'])/(np.array(model['iqr'])*widths))
            preserving &= np.array_equal((y[:,0]>cc[0])&(y[:,1]<cc[1]),base)
            bounded &= bool(np.isfinite(y).all() and np.all(y>=0) and np.all(y<=alpha))
            sets+=1
    sensitivity=[]
    for width in b.WIDTHS:
        threshold=np.array(model['thresholds'])
        threshold[0]+=width*model['iqr'][0]*(logit(1.1*cuts[0]/alpha)-logit(cuts[0]/alpha))
        shifted=b.raw_class(x,threshold)
        item=evaluate(rows,['EPI' if p else 'non-EPI' for p in shifted])
        base_summary=evaluate(rows,['EPI' if p else 'non-EPI' for p in base])
        changes=[dict(arm=arm,experiment=r['experiment'],fraction_change=r['predicted']-
                   next(q['predicted'] for q in base_summary['arms'][arm]['litters'] if q['experiment']==r['experiment']))
                 for arm in ARMS for r in item['arms'][arm]['litters']]
        sensitivity.append(dict(N_width_factor=width,raw_N_threshold=float(threshold[0]),changes=changes))
    return dict(choices=sets,classes_preserved=bool(preserving),bounded=bool(bounded),N_cut_sensitivity=sensitivity)


def analyze(rows,experiments):
    folds=[];oof={'rectangle':{},'centroid':{}};baselines=[]
    for omitted in [None]+experiments:
        train=[r for r in rows if r['Treatment']=='Control' and r['Experiment']!=omitted]
        test=rows if omitted is None else [r for r in rows if r['Experiment']==omitted]
        rect=b.fit(train);cent=fit_centroids(train)
        raw=b.raw_class(b.arrays(test)[0],rect['thresholds'])
        predictions=dict(rectangle=['EPI' if p else 'non-EPI' for p in raw],centroid=predict_centroids(test,cent))
        metrics={name:evaluate(test,pred) for name,pred in predictions.items()}
        cells=[dict(embryo=r['Embryo_ID'],cell_id=r['Cell_ID'],experiment=r['Experiment'],arm=r['Treatment'],
                    author_class=r['Identity.km'],**{name:pp[i] for name,pp in predictions.items()}) for i,r in enumerate(test)]
        folds.append(dict(omitted=omitted,rectangle=rect,centroid=cent,metrics=metrics,cells=cells,
                          mapping=mapping_check(test,rect)))
        if omitted is not None:
            for name,pp in predictions.items():
                for r,p in zip(test,pp):oof[name][(r['Embryo_ID'],r['Cell_ID'])]=p
            baselines.append(dict(experiment=omitted,predicted_both_arms=rect['training_mean_fraction'],
                                  observed={a:metrics['rectangle']['arms'][a]['litters'][0]['observed'] for a in ARMS}))
    aggregate={name:evaluate(rows,[pred[(r['Embryo_ID'],r['Cell_ID'])] for r in rows]) for name,pred in oof.items()}
    return dict(folds=folds,out_of_fold=aggregate,control_mean_baseline=baselines,
                non_epi_baseline=evaluate(rows,['non-EPI']*len(rows)),
                concentration_cuts_identified=False)


def run():
    ROOT.mkdir(parents=True,exist_ok=False)
    paths=[Path(__file__),HERE/'ENDPOINT_OBSERVATION.md',HERE/'observation_bridge.py',HERE/'protocol.json',
           HERE.parents[1]/'embryo/regulation.py',HERE.parents[1]/'tests/test_endpoint_observation.py']
    paths += [b.INPUT/n for n in ['preparation.json','calibration_cells.json','split.json']]
    hashes={str(p):b.digest(p) for p in paths}
    b.write_new(ROOT/'registration.json',dict(source_hashes=hashes,registered_utc=datetime.now(timezone.utc).isoformat(),late_evaluation_allowed=False))
    begin=time.monotonic();rows,experiments,records,duplicates=load_endpoints()
    primary=analyze(rows,experiments)
    unique=[];seen=set()
    for r in rows:
        key=tuple(sorted(r.items()))
        if key not in seen:unique.append(r);seen.add(key)
    deduplicated=analyze(unique,experiments)
    result=dict(status='complete',seconds=time.monotonic()-begin,cohort=dict(cells=len(rows),unique_cells=len(unique),
                embryos=len(records),litters=len(experiments),collection_dates=4,duplicate_rows=duplicates),
                primary=primary,deduplicated=deduplicated,late_outcomes_opened=False,biological_prediction_validated=False)
    if any(b.digest(p)!=h for p,h in hashes.items()):raise ValueError('Sources changed')
    b.write_new(ROOT/'result.json',result)
    print(json.dumps(dict(status=result['status'],seconds=result['seconds'],cohort=result['cohort'],
          measurement_gates={k:v['measurement_passed'] for k,v in primary['out_of_fold'].items()}),indent=2))


if __name__=='__main__':run()
