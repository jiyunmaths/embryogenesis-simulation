"""Execute the frozen same-time control protocol using development arrays only."""
from pathlib import Path
from datetime import datetime,timezone
from collections import Counter
import hashlib,json,time
import numpy as np
from raw_division import topology
from division_forecast import mean_scores
from nondividing_forecast import uninterrupted,control_pair,summarize
BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
RAW=BASE/'raw-division-v1';FORE=BASE/'division-forecast-baselines-v1';OUT=BASE/'nondividing-forecast-control-v1';HERE=Path(__file__).resolve().parent

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,v):
    with p.open('x') as f:json.dump(v,f,indent=2,allow_nan=False);f.write('\n')

def main():
    start=time.perf_counter();cfg=json.loads((HERE/'division_forecast_config.json').read_text())
    source=json.loads((FORE/'result.json').read_text());rawresult=json.loads((RAW/'result.json').read_text())
    for root in [RAW,FORE]:
        review=json.loads((root/'review.json').read_text());assert review['status']=='pass' and review['result_sha256']==sha(root/'result.json')
    pins=[Path(__file__),HERE/'nondividing_forecast.py',HERE/'NONDIVIDING_FORECAST_CONTROL.md',HERE/'raw_division.py',HERE/'division_forecast.py',
        HERE/'division_forecast_config.json',HERE.parents[1]/'tests/test_nondividing_forecast.py',HERE.parents[1]/'tests/test_division_forecast.py',
        RAW/'result.json',RAW/'review.json',FORE/'result.json',FORE/'review.json']
    for name in cfg['development']:
        for p,result in [(RAW/(name+'-observations.npz'),rawresult),(RAW/(name+'-events.json'),rawresult),(FORE/(name+'-forecasts.json'),source)]:
            assert sha(p)==result['artifacts'][str(p)];pins.append(p)
    hashes={str(p):sha(p) for p in pins};OUT.mkdir(exist_ok=False)
    write(OUT/'registration.json',dict(registered_utc=datetime.now(timezone.utc).isoformat(),source_hashes=hashes,config=cfg,
        targeted_tests_passed=21,window_half_frames=8,matching='same embryo/frame and target native schedules'))
    results=[];artifacts={};access=[]
    for name in cfg['development']:
        path=RAW/(name+'-observations.npz');access.append(str(path))
        with np.load(path,allow_pickle=False) as z:obs=dict(z)
        frames,parents,children=topology(obs['Name'],obs['edge_index'])
        events=[e for e in json.loads((RAW/(name+'-events.json')).read_text())['events'] if e['primary_eligible']]
        saved={e['mother_id']:e for e in json.loads((FORE/(name+'-forecasts.json')).read_text())['events']}
        assert len(events)==cfg['expected_primary_events'][name] and set(saved)=={e['mother_id'] for e in events}
        window_cache={};pairs=[];reuse=Counter();scored_nodes=set();failed=Counter()
        for e in events:
            f=e['mother_frame'];anchors=np.flatnonzero(frames==f);controls=[];rejections=[];structural=0
            for a in anchors:
                a=int(a)
                if a not in window_cache:window_cache[a]=uninterrupted(a,frames,parents,children,obs['quality'])
                chain=window_cache[a]
                if chain is None:continue
                structural+=1;pair,why=control_pair(obs,e,chain,a,cfg['markers'])
                if pair is None:
                    rejections.append(dict(anchor_id=str(obs['Name'][a]),marker_failures=why));failed.update(why.values());continue
                controls.append(pair);reuse[pair['anchor_id']]+=1
                for m in pair['markers'].values():
                    scored_nodes.update(i for d in m['target_indices'] for ids in d for i in ids)
            pairs.append(dict(target=saved[e['mother_id']],frame=f,anchor_nodes=len(anchors),structural_candidates=structural,
                rejected_primary_pairs=rejections,controls=controls))
        report=summarize(pairs,cfg['markers']);counts=dict(target_divisions=len(events),matched_targets=sum(bool(p['controls']) for p in pairs),
            unmatched_target_ids=[p['target']['mother_id'] for p in pairs if not p['controls']],target_control_pairs=sum(len(p['controls']) for p in pairs),
            unique_control_windows=len(reuse),reused_control_windows=sum(v>1 for v in reuse.values()),maximum_window_reuse=max(reuse.values(),default=0),
            unique_scored_control_node_observations=len(scored_nodes),primary_rejection_reasons=dict(failed))
        path=OUT/(name+'-pairs.json');write(path,dict(embryo=name,counts=counts,pairs=pairs));artifacts[str(path)]=sha(path)
        results.append(dict(embryo=name,counts=counts,channels=report))
    aggregate={}
    for marker in cfg['markers']+['joint']:
        values=[r['channels'][marker] for r in results if r['channels'][marker]['matched_targets']]
        if not values:aggregate[marker]=dict(embryos=0);continue
        scores={side:{model:mean_scores([v['scores'][side][model] for v in values]) for model in cfg['models']} for side in ['target','control']}
        penalties={s:{h:scores[s]['linear']['mae'][h]-scores[s]['constant']['mae'][h] for h in ['hour1','hour2','combined']} for s in scores}
        excess={h:penalties['target'][h]-penalties['control'][h] for h in penalties['target']}
        aggregate[marker]=dict(embryos=len(values),scores=scores,linear_penalty=penalties,excess_linear_penalty=excess,
            positive_excess_embryos=sum(v['excess_linear_penalty']['combined']>cfg['tie_tolerance'] for v in values),
            negative_excess_embryos=sum(v['excess_linear_penalty']['combined']< -cfg['tie_tolerance'] for v in values))
    assert all(sha(p)==h for p,h in hashes.items())
    result=dict(status='complete',embryos=results,aggregate=aggregate,artifacts=artifacts,opened_observation_arrays=access,
        reserved_arrays_opened=False,quarantine_arrays_opened=False,mechanistic_fits=False,elapsed_seconds=time.perf_counter()-start)
    write(OUT/'result.json',result)
    for r in results:print(r['embryo'],json.dumps(r['counts']),json.dumps(r['channels']['joint']))
    print('JOINT',json.dumps(aggregate['joint'],indent=2));print('elapsed_seconds',result['elapsed_seconds'])
if __name__=='__main__':main()
