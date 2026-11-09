"""Registered development-only forecast comparison; preserves earlier ledgers."""
from pathlib import Path
from datetime import datetime,timezone
from collections import Counter
import hashlib,json,time
import numpy as np
from division_forecast import forecast_event,mean_scores
BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
SRC=BASE/'raw-division-v1';OUT=BASE/'division-forecast-baselines-v1';HERE=Path(__file__).resolve().parent

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,v):
    with p.open('x') as f:json.dump(v,f,indent=2,allow_nan=False);f.write('\n')

def main():
    start=time.perf_counter();cfg=json.loads((HERE/'division_forecast_config.json').read_text())
    source=json.loads((SRC/'result.json').read_text());review=json.loads((SRC/'review.json').read_text())
    assert review['status']=='pass' and review['result_sha256']==sha(SRC/'result.json')
    rawcfg=json.loads((SRC/'registration.json').read_text())['config']
    assert set(cfg['development'])=={k for k,v in rawcfg['recordings'].items() if v['role']=='development'}
    pinpaths=[Path(__file__),HERE/'division_forecast.py',HERE/'DIVISION_FORECAST_BASELINES.md',HERE/'division_forecast_config.json',
        HERE.parents[1]/'tests/test_division_forecast.py',SRC/'registration.json',SRC/'result.json',SRC/'review.json']
    for name in cfg['development']:
        for suffix in ['-observations.npz','-events.json']:
            p=SRC/(name+suffix);assert sha(p)==source['artifacts'][str(p)];pinpaths.append(p)
    pins={str(p):sha(p) for p in pinpaths};OUT.mkdir(exist_ok=False)
    write(OUT/'registration.json',dict(registered_utc=datetime.now(timezone.utc).isoformat(),source_hashes=pins,
        config=cfg,synthetic_tests_passed=13,development_postdivision_summaries_previously_inspected=True))
    rows=[];artifacts={};access=[]
    for name in cfg['development']:
        p=SRC/(name+'-observations.npz');access.append(str(p))
        with np.load(p,allow_pickle=False) as z:obs=dict(z)
        events=json.loads((SRC/(name+'-events.json')).read_text())['events'];events=[e for e in events if e['primary_eligible']]
        assert len(events)==cfg['expected_primary_events'][name]
        forecasts=[]
        for e in events:
            markers={m:forecast_event(obs,e,m,cfg['frame_hours']) for m in cfg['markers'] if not e['markers'][m]['reasons']}
            assert set(cfg['primary_markers'])<=markers.keys()
            forecasts.append(dict(mother_id=e['mother_id'],mother_frame=e['mother_frame'],markers=markers))
        path=OUT/(name+'-forecasts.json');write(path,dict(embryo=name,events=forecasts));artifacts[str(path)]=sha(path)
        channel={}
        for marker in cfg['markers']:
            entries=[f['markers'][marker] for f in forecasts if marker in f['markers']]
            scores={model:mean_scores([e['models'][model]['scores'] for e in entries]) for model in cfg['models']}
            channel[marker]=dict(events=len(entries),scores=scores,
                paired_mae_constant_minus_linear={h:scores['constant']['mae'][h]-scores['linear']['mae'][h] for h in ['hour1','hour2','combined']},
                pre_sample_counts=dict(Counter(str(e['pre_samples']) for e in entries)),
                nonpositive_predictions={model:sum(e['models'][model]['nonpositive_predictions'] for e in entries) for model in cfg['models']})
        joint={model:mean_scores([channel[m]['scores'][model] for m in cfg['primary_markers']]) for model in cfg['models']}
        rows.append(dict(embryo=name,events=len(events),channels=channel,joint=joint,
            joint_paired_mae_constant_minus_linear={h:joint['constant']['mae'][h]-joint['linear']['mae'][h] for h in ['hour1','hour2','combined']}))
    aggregates={}
    for channel in cfg['markers']+['joint']:
        models={model:mean_scores([r['joint'][model] if channel=='joint' else r['channels'][channel]['scores'][model] for r in rows]) for model in cfg['models']}
        delta={h:models['constant']['mae'][h]-models['linear']['mae'][h] for h in ['hour1','hour2','combined']}
        vals=[r['joint_paired_mae_constant_minus_linear']['combined'] if channel=='joint' else r['channels'][channel]['paired_mae_constant_minus_linear']['combined'] for r in rows]
        aggregates[channel]=dict(models=models,paired_mae_constant_minus_linear=delta,
            linear_lower_loss_embryos=sum(v>cfg['tie_tolerance'] for v in vals),constant_lower_loss_embryos=sum(v< -cfg['tie_tolerance'] for v in vals),
            tied_embryos=sum(abs(v)<=cfg['tie_tolerance'] for v in vals),embryos=len(rows))
    assert all(sha(p)==h for p,h in pins.items())
    result=dict(status='complete',embryos=rows,aggregate=aggregates,opened_observation_arrays=access,artifacts=artifacts,
        evaluation_arrays_opened=False,quarantine_arrays_opened=False,kinetics_fitted=False,
        elapsed_seconds=time.perf_counter()-start,reporting_unit='embryo; events nested; unknown litter')
    write(OUT/'result.json',result)
    print(json.dumps(aggregates,indent=2));print('elapsed_seconds',result['elapsed_seconds'])
if __name__=='__main__':main()
