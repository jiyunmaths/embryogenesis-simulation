"""Separate saved-data reconstruction; does not import forecast implementations."""
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
import hashlib
import json
import math
import numpy as np

BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
RAW=BASE/'raw-division-v1'; REF=BASE/'division-forecast-baselines-v1'; OUT=BASE/'division-adjustment-loeo-v1'
HOURS=['hour1','hour2','combined']
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text())
def average(xs):return math.fsum(xs)/len(xs)

def main():
    reg=read(OUT/'registration.json');result=read(OUT/'result.json');cfg=reg['config'];tol=cfg['audit_absolute_tolerance']
    for p,h in reg['source_hashes'].items():assert sha(p)==h,p
    for p,h in result['artifacts'].items():assert sha(p)==h,p
    assert result['status']=='complete'
    names=cfg['development'];markers=cfg['markers'];models=cfg['models']
    assert result['opened_observation_arrays']==[str(RAW/(n+'-observations.npz')) for n in names]
    assert not any(result[k] for k in ['evaluation_arrays_opened','quarantine_arrays_opened','kinetics_fitted'])
    raw={};events={};saved={};refs={}
    for n in names:
        with np.load(RAW/(n+'-observations.npz'),allow_pickle=False) as z:raw[n]=dict(z)
        events[n]=[e for e in read(RAW/(n+'-events.json'))['events'] if e['primary_eligible']]
        assert len(events[n])==cfg['expected_primary_events'][n]
        saved[n]=read(OUT/(n+'-forecasts.json'));refs[n]=read(REF/(n+'-forecasts.json'))
        assert saved[n]['embryo']==n and len(saved[n]['events'])==len(events[n])
    maxima=defaultdict(float);predictions=0;fits_checked=0;minimizer_certificates=0
    def close(a,b,kind):
        error=abs(float(a)-float(b));assert math.isfinite(error)
        maxima[kind]=max(maxima[kind],error);assert error<=tol,(kind,a,b,error)
    def scores_close(a,b):
        for kind in ['mae','bias']:
            for h in HOURS:close(a[kind][h],b[kind][h],'scores')
    def mean_scores(ss):
        return {k:{h:average([s[k][h] for s in ss]) for h in HOURS} for k in ['mae','bias']}
    rebuilt={}
    for n in names:
        offsets={}
        for m in markers:
            fit=saved[n]['fits'][m];training=sorted(set(names)-{n});assert fit['training_embryos']==training
            learned=[]
            for h in range(2):
                distribution=defaultdict(Fraction);count=0;counts={}
                for other in training:
                    eligible=[e for e in events[other] if not e['markers'][m]['reasons']];counts[other]=len(eligible)
                    for e in eligible:
                        source=e['markers'][m];b=float(np.median(raw[other][m][source['pre_observation_indices']]))
                        assert b==source['baseline'] and b>0
                        for d in source['daughter_bin_indices']:
                            ids=d[h];weight=Fraction(1,3*len(eligible)*2*len(ids))
                            for index in ids:
                                distribution[float(raw[other][m][index]/b-1)]+=weight;count+=1
                assert sum(distribution.values())==1
                assert fit['training_events']==counts and fit['observations_per_hour'][h]==count
                ordered=sorted(distribution);cdf=Fraction(0);lo=None;hi=None
                for value in ordered:
                    cdf+=distribution[value]
                    if lo is None and cdf>=Fraction(1,2):lo=value
                    if cdf>Fraction(1,2):hi=value;break
                delta=(lo+hi)/2;learned.append(delta);close(delta,fit['offsets'][h],'offsets')
                # Subgradient certificate for a convex absolute-loss minimum.
                assert sum(w for v,w in distribution.items() if v<delta)<=Fraction(1,2)
                assert sum(w for v,w in distribution.items() if v>delta)<=Fraction(1,2)
                minimizer_certificates+=1
                for model,offset in [('constant',0),('adjusted',delta)]:
                    objective=math.fsum(float(w)*abs(v-offset) for v,w in distribution.items())
                    close(objective,fit['training_mae_'+model][h],'training_objective')
                assert fit['training_mae_adjusted'][h]<=fit['training_mae_constant'][h]+tol
            offsets[m]=learned;fits_checked+=1
        row=next(r for r in result['embryos'] if r['embryo']==n)
        assert row['fits']==saved[n]['fits'] and row['events']==len(events[n])
        event_scores={m:{model:[] for model in models} for m in markers}
        nonpositive={m:{model:0 for model in models} for m in markers}
        for event,forecast,reference in zip(events[n],saved[n]['events'],refs[n]['events']):
            assert event['mother_id']==forecast['mother_id']==reference['mother_id']
            assert forecast['mother_frame']==event['mother_frame']
            assert set(forecast['markers'])=={m for m in markers if not event['markers'][m]['reasons']}
            for m,f in forecast['markers'].items():
                source=event['markers'][m];b=source['baseline'];bins=source['daughter_bin_indices']
                assert f['baseline']==b and f['target_indices']==bins
                for model in models:
                    entry=f['models'][model];deltas=[0,0] if model=='constant' else offsets[m]
                    residuals=[];nonpos=0
                    for d,ids_by_hour in enumerate(bins):
                        daughter=[]
                        for h,ids in enumerate(ids_by_hour):
                            assert len(entry['predictions'][d][h])==len(ids)
                            rr=[]
                            for j,index in enumerate(ids):
                                dt=(int(raw[n]['frame'][index])-event['mother_frame'])*.25
                                assert h<dt<=h+1
                                pred=b*(1+deltas[h]);close(pred,entry['predictions'][d][h][j],'predictions')
                                rr.append((pred-float(raw[n][m][index]))/b);predictions+=1;nonpos+=int(pred<=0)
                            daughter.append(rr)
                        residuals.append(daughter)
                    score={}
                    for kind in ['mae','bias']:
                        vals=[average([average([abs(v) if kind=='mae' else v for v in residuals[d][h]]) for d in range(2)]) for h in range(2)]
                        score[kind]=dict(hour1=vals[0],hour2=vals[1],combined=average(vals))
                    scores_close(score,entry['scores']);event_scores[m][model].append(score)
                    assert nonpos==entry['nonpositive_predictions'];nonpositive[m][model]+=nonpos
                    if model=='constant':
                        original=reference['markers'][m]['models']['constant']
                        assert entry['predictions']==original['predictions'];scores_close(score,original['scores'])
        channels={m:{model:mean_scores(ss) for model,ss in mm.items()} for m,mm in event_scores.items()}
        channels['joint']={model:mean_scores([channels[m][model] for m in cfg['primary_markers']]) for model in models}
        for m in channels:
            for model in models:scores_close(channels[m][model],row['channels'][m][model])
        assert nonpositive==row['nonpositive_predictions'];rebuilt[n]=channels
    aggregate={m:{model:mean_scores([rebuilt[n][m][model] for n in names]) for model in models} for m in markers+['joint']}
    for m in aggregate:
        for model in models:scores_close(aggregate[m][model],result['aggregate'][m][model])
        for h in HOURS:close(aggregate[m]['constant']['mae'][h]-aggregate[m]['adjusted']['mae'][h],result['improvements_constant_minus_adjusted'][m][h],'gains')
    gains={n:rebuilt[n]['joint']['constant']['mae']['combined']-rebuilt[n]['joint']['adjusted']['mae']['combined'] for n in names}
    for n in names:close(gains[n],result['embryo_joint_improvements'][n],'gains')
    gate=dict(aggregate_joint_improves=aggregate['joint']['constant']['mae']['combined']-aggregate['joint']['adjusted']['mae']['combined']>cfg['tie_tolerance'],
        no_embryo_joint_degradation=min(gains.values())>=-cfg['tie_tolerance'],
        neither_primary_marker_degrades=all(aggregate[m]['constant']['mae']['combined']-aggregate[m]['adjusted']['mae']['combined']>=-cfg['tie_tolerance'] for m in cfg['primary_markers']))
    assert gate==result['development_gate_components'] and all(gate.values())==result['development_gate_pass']
    review=dict(status='pass',result_sha256=sha(OUT/'result.json'),reviewer_sha256=sha(__file__),
        folds=4,embryos=names,events=sum(len(e) for e in events.values()),reporter_fits=fits_checked,
        weighted_loss_minimizer_certificates=minimizer_certificates,point_predictions=predictions,
        maximum_absolute_errors=dict(maxima),development_gate_pass=result['development_gate_pass'])
    with (OUT/'review.json').open('x') as f:json.dump(review,f,indent=2);f.write('\n')
    print(json.dumps(review,indent=2))

if __name__=='__main__':main()
