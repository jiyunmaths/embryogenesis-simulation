"""Reconstruct all forecast coefficients/predictions/scores without production helpers."""
from pathlib import Path
import hashlib,json,math
from collections import Counter
import numpy as np
BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
SRC=BASE/'raw-division-v1';ROOT=BASE/'division-forecast-baselines-v1'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def avg(xs):return math.fsum(xs)/len(xs)
def pool(scores):return {k:{h:avg([s[k][h] for s in scores]) for h in ['hour1','hour2','combined']} for k in ['mae','bias']}
def main():
    reg=json.loads((ROOT/'registration.json').read_text());r=json.loads((ROOT/'result.json').read_text());cfg=reg['config']
    for p,h in reg['source_hashes'].items():assert sha(p)==h,p
    for p,h in r['artifacts'].items():assert sha(p)==h,p
    allowed={str(SRC/(n+'-observations.npz')) for n in cfg['development']}
    assert set(r['opened_observation_arrays'])==allowed and len(allowed)==4
    counters=dict(events=0,channel_forecasts=0,native_predictions=0);maxerr=dict(coefficients=0.,predictions=0.,scores=0.)
    def check(a,b,key):
        err=abs(float(a)-float(b));maxerr[key]=max(maxerr[key],err);assert err<=cfg['audit_absolute_tolerance'],(key,err)
    perembryo=[]
    for row in r['embryos']:
        name=row['embryo'];assert name in cfg['development']
        with np.load(SRC/(name+'-observations.npz'),allow_pickle=False) as z:obs=dict(z)
        old=json.loads((SRC/(name+'-events.json')).read_text())['events'];source={e['mother_id']:e for e in old if e['primary_eligible']}
        saved=json.loads((ROOT/(name+'-forecasts.json')).read_text())['events']
        assert len(saved)==cfg['expected_primary_events'][name] and {x['mother_id'] for x in saved}==set(source)
        channels={m:{model:[] for model in cfg['models']} for m in cfg['markers']};counts={m:Counter() for m in cfg['markers']};bad={m:Counter() for m in cfg['markers']}
        for entry in saved:
            e=source[entry['mother_id']];counters['events']+=1
            assert entry['mother_frame']==e['mother_frame']
            for marker,m in entry['markers'].items():
                src=e['markers'][marker];assert not src['reasons']
                assert m['pre_indices']==src['pre_observation_indices'] and m['target_indices']==src['daughter_bin_indices']
                idx=src['pre_observation_indices'];t=(obs['frame'][idx]-e['mother_frame'])*.25;y=obs[marker][idx]
                assert np.all((t>=-2)&(t<=0)) and len(np.unique(t))==len(t)>=2
                b=float(np.median(y));assert b==m['baseline']==src['baseline'] and b>0
                assert m['pre_samples']==len(idx);counts[marker][len(idx)]+=1
                intercept,slope=np.linalg.lstsq(np.column_stack((np.ones(len(t)),t)),y,rcond=None)[0]
                coefficients={'constant':(b,0.),'linear':(float(intercept),float(slope))}
                for model,(a,s) in coefficients.items():
                    counters['channel_forecasts']+=1;fm=m['models'][model]
                    check(a,fm['coefficients']['intercept'],'coefficients');check(s,fm['coefficients']['slope'],'coefficients')
                    neg=0;mae=[[],[]];bias=[[],[]]
                    for d in range(2):
                        for h in range(2):
                            ids=m['target_indices'][d][h];ts=(obs['frame'][ids]-e['mother_frame'])*.25;ys=obs[marker][ids]
                            assert len(ids)>0 and np.all((ts>h)&(ts<=h+1)) and np.isfinite(ys).all()
                            pred=[a+s*float(time) for time in ts];stored=fm['predictions'][d][h]
                            assert len(pred)==len(stored)
                            for p,q in zip(pred,stored):check(p,q,'predictions')
                            counters['native_predictions']+=len(pred);neg+=sum(p<=0 for p in pred)
                            residual=[(p-float(y))/b for p,y in zip(pred,ys)]
                            mae[h].append(avg(list(map(abs,residual))));bias[h].append(avg(residual))
                    score={}
                    for kind,values in [('mae',mae),('bias',bias)]:
                        early=avg(values[0]);late=avg(values[1]);score[kind]=dict(hour1=early,hour2=late,combined=(early+late)/2)
                        for h,v in score[kind].items():check(v,fm['scores'][kind][h],'scores')
                    assert neg==fm['nonpositive_predictions'];bad[marker][model]+=neg;channels[marker][model].append(score)
        reconstructed={}
        for marker,models in channels.items():
            assert row['channels'][marker]['pre_sample_counts']=={str(k):v for k,v in counts[marker].items()}
            assert row['channels'][marker]['nonpositive_predictions']==dict(bad[marker])
            reconstructed[marker]={model:pool(scores) for model,scores in models.items()}
            for model,scores in reconstructed[marker].items():
                assert len(models[model])==row['channels'][marker]['events']
                for k in scores:
                    for h,v in scores[k].items():check(v,row['channels'][marker]['scores'][model][k][h],'scores')
            for h in ['hour1','hour2','combined']:
                check(reconstructed[marker]['constant']['mae'][h]-reconstructed[marker]['linear']['mae'][h],row['channels'][marker]['paired_mae_constant_minus_linear'][h],'scores')
        reconstructed['joint']={model:pool([reconstructed[m][model] for m in cfg['primary_markers']]) for model in cfg['models']}
        for model,scores in reconstructed['joint'].items():
            for k in scores:
                for h,v in scores[k].items():check(v,row['joint'][model][k][h],'scores')
        perembryo.append(reconstructed)
    for channel in cfg['markers']+['joint']:
        combined={model:pool([row[channel][model] for row in perembryo]) for model in cfg['models']}
        summary=r['aggregate'][channel]
        for model,scores in combined.items():
            for k in scores:
                for h,v in scores[k].items():check(v,summary['models'][model][k][h],'scores')
        for h in ['hour1','hour2','combined']:
            check(combined['constant']['mae'][h]-combined['linear']['mae'][h],summary['paired_mae_constant_minus_linear'][h],'scores')
        delta=[x[channel]['constant']['mae']['combined']-x[channel]['linear']['mae']['combined'] for x in perembryo]
        assert summary['linear_lower_loss_embryos']==sum(d>1e-12 for d in delta)
        assert summary['constant_lower_loss_embryos']==sum(d< -1e-12 for d in delta)
    out=dict(status='pass',scope='independent numerical reconstruction of development forecasts only',input_pins_verified=len(reg['source_hashes']),
        output_hashes_verified=len(r['artifacts']),**counters,max_absolute_discrepancies=maxerr,
        reserved_arrays_opened=False,result_sha256=sha(ROOT/'result.json'),reviewer_sha256=sha(Path(__file__)))
    with (ROOT/'review.json').open('x') as fp:json.dump(out,fp,indent=2);fp.write('\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
