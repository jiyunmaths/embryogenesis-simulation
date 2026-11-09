"""Register and execute the bounded LOEO observation forecast."""
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import time
import numpy as np
from division_adjustment import fit_fold, predict_record
from division_forecast import mean_scores

BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
RAW=BASE/'raw-division-v1'; REF=BASE/'division-forecast-baselines-v1'
OUT=BASE/'division-adjustment-loeo-v1'; HERE=Path(__file__).resolve().parent
HOURS=['hour1','hour2','combined']

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,value):
    with p.open('x') as f:json.dump(value,f,indent=2,allow_nan=False);f.write('\n')

def main():
    start=time.perf_counter();cfg=json.loads((HERE/'division_adjustment_config.json').read_text())
    pins=[Path(__file__),HERE/'division_adjustment.py',HERE/'division_forecast.py',
          HERE/'division_adjustment_config.json',HERE/'DIVISION_ADJUSTMENT_LOEO.md',
          HERE/'review_division_adjustment.py',HERE.parents[1]/'tests/test_division_adjustment.py']
    results={}
    for root in [RAW,REF]:
        result=json.loads((root/'result.json').read_text());review=json.loads((root/'review.json').read_text())
        assert review['status']=='pass' and review['result_sha256']==sha(root/'result.json')
        results[root]=result;pins.extend(root/f for f in ['registration.json','result.json','review.json'])
    for name in cfg['development']:
        for root,suffix in [(RAW,'-observations.npz'),(RAW,'-events.json'),(REF,'-forecasts.json')]:
            p=root/(name+suffix);assert sha(p)==results[root]['artifacts'][str(p)];pins.append(p)
    hashes={str(p):sha(p) for p in pins};OUT.mkdir(exist_ok=False)
    write(OUT/'registration.json',dict(registered_utc=datetime.now(timezone.utc).isoformat(),config=cfg,
        source_hashes=hashes,synthetic_tests_passed=13,development_summaries_previously_inspected=True))
    dataset={};references={};opened=[]
    for name in cfg['development']:
        p=RAW/(name+'-observations.npz');opened.append(str(p))
        with np.load(p,allow_pickle=False) as z:obs=dict(z)
        events=[e for e in json.loads((RAW/(name+'-events.json')).read_text())['events'] if e['primary_eligible']]
        assert len(events)==cfg['expected_primary_events'][name]
        refs=json.loads((REF/(name+'-forecasts.json')).read_text())['events']
        references[name]={e['mother_id']:e for e in refs};dataset[name]=[]
        for e in events:
            markers={}
            for marker in cfg['markers']:
                src=e['markers'][marker]
                if src['reasons']:continue
                ref=references[name][e['mother_id']]['markers'][marker]
                assert src['baseline']==ref['baseline']==float(np.median(obs[marker][src['pre_observation_indices']]))
                assert src['daughter_bin_indices']==ref['target_indices']
                markers[marker]=dict(baseline=src['baseline'],target_indices=src['daughter_bin_indices'],
                    observed=[[obs[marker][ids].tolist() for ids in daughter] for daughter in src['daughter_bin_indices']])
            assert set(cfg['primary_markers'])<=markers.keys()
            dataset[name].append(dict(mother_id=e['mother_id'],mother_frame=e['mother_frame'],markers=markers))
    rows=[];artifacts={}
    for name in cfg['development']:
        fits={m:fit_fold(dataset,name,m) for m in cfg['markers']};forecasts=[]
        for event in dataset[name]:
            markers={}
            for marker,record in event['markers'].items():
                models={'constant':predict_record(record,[0,0]),'adjusted':predict_record(record,fits[marker]['offsets'])}
                reference=references[name][event['mother_id']]['markers'][marker]['models']['constant']
                assert models['constant']['predictions']==reference['predictions']
                assert models['constant']['scores']==reference['scores']
                markers[marker]=dict(baseline=record['baseline'],target_indices=record['target_indices'],models=models)
            forecasts.append(dict(mother_id=event['mother_id'],mother_frame=event['mother_frame'],markers=markers))
        p=OUT/(name+'-forecasts.json');write(p,dict(embryo=name,fits=fits,events=forecasts));artifacts[str(p)]=sha(p)
        channels={m:{model:mean_scores([e['markers'][m]['models'][model]['scores'] for e in forecasts if m in e['markers']])
                     for model in cfg['models']} for m in cfg['markers']}
        channels['joint']={model:mean_scores([channels[m][model] for m in cfg['primary_markers']]) for model in cfg['models']}
        rows.append(dict(embryo=name,events=len(forecasts),fits=fits,channels=channels,
            nonpositive_predictions={m:{model:sum(e['markers'][m]['models'][model]['nonpositive_predictions'] for e in forecasts if m in e['markers'])
                for model in cfg['models']} for m in cfg['markers']}))
    aggregate={m:{model:mean_scores([r['channels'][m][model] for r in rows]) for model in cfg['models']}
               for m in cfg['markers']+['joint']}
    improvements={m:{h:aggregate[m]['constant']['mae'][h]-aggregate[m]['adjusted']['mae'][h] for h in HOURS}
                  for m in aggregate}
    embryo_gains={r['embryo']:r['channels']['joint']['constant']['mae']['combined']-r['channels']['joint']['adjusted']['mae']['combined'] for r in rows}
    tol=cfg['tie_tolerance']
    gates=dict(aggregate_joint_improves=improvements['joint']['combined']>tol,
        no_embryo_joint_degradation=all(v>=-tol for v in embryo_gains.values()),
        neither_primary_marker_degrades=all(improvements[m]['combined']>=-tol for m in cfg['primary_markers']))
    assert all(sha(p)==h for p,h in hashes.items())
    result=dict(status='complete',embryos=rows,aggregate=aggregate,improvements_constant_minus_adjusted=improvements,
        embryo_joint_improvements=embryo_gains,development_gate_components=gates,development_gate_pass=all(gates.values()),
        artifacts=artifacts,opened_observation_arrays=opened,evaluation_arrays_opened=False,quarantine_arrays_opened=False,
        kinetics_fitted=False,elapsed_seconds=time.perf_counter()-start,reporting_unit='embryo; events nested; unknown litter')
    write(OUT/'result.json',result)
    print(json.dumps({k:result[k] for k in ['aggregate','embryo_joint_improvements','development_gate_components','elapsed_seconds']},indent=2))

if __name__=='__main__':main()
