"""Matched pooled-calibration test with immutable prefit/future boundaries."""
from pathlib import Path
from datetime import datetime,timezone
from concurrent.futures import ProcessPoolExecutor,as_completed
import argparse,hashlib,json,time
from shared_optics_identifiability import fit_group,forecast_model
HERE=Path(__file__).resolve().parent
BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
OUT=BASE/'shared-optics-identifiability-v1'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,v):
    with p.open('x') as f:json.dump(v,f,indent=2,allow_nan=False);f.write('\n')

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--workers',type=int,default=4);args=parser.parse_args()
    if args.workers<1:raise ValueError('Positive worker count required')
    start=time.perf_counter();cfg=json.loads((HERE/'shared_optics_identifiability_config.json').read_text())
    assert not cfg['experimental_arrays_permitted']
    prior=BASE/'synthetic-identifiability-v1';review=json.loads((prior/'review.json').read_text())
    assert review['status']=='pass' and review['result_sha256']==sha(prior/'result.json')
    paths=[Path(__file__),HERE/'shared_optics_identifiability.py',HERE/'shared_optics_identifiability_config.json',
        HERE/'SHARED_OPTICS_IDENTIFIABILITY.md',HERE/'review_shared_optics_identifiability.py',
        HERE.parents[1]/'tests/test_shared_optics_identifiability.py',HERE.parents[1]/'embryo/regulation.py',prior/'result.json',prior/'review.json']
    hashes={str(p):sha(p) for p in paths};OUT.mkdir(exist_ok=False)
    jobs=[]
    for n in cfg['cell_counts']:
        for diversity in cfg['diversity']:
            for schedule in cfg['schedules']:jobs.append((cfg,len(jobs),n,diversity,schedule))
    assert len(jobs)==8
    write(OUT/'registration.json',dict(registered_utc=datetime.now(timezone.utc).isoformat(),source_hashes=hashes,
        config=cfg,workers=args.workers,synthetic_tests_passed=12,cases=16,experimental_arrays_opened=[],
        reporting_unit='synthetic group; not independent embryo histories'))
    fits={};artifacts={}
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        pending={pool.submit(fit_group,j):j for j in jobs}
        for future in as_completed(pending):
            group=future.result()
            for fit in group:
                p=OUT/(fit['id']+'-fit.json');write(p,fit);artifacts[str(p)]=sha(p);fits[fit['id']]=fit
            print('fit_groups_frozen',len(fits)//2,'/',len(jobs),group[0]['id'].rsplit('__',1)[0],flush=True)
    write(OUT/'fit_freeze.json',dict(frozen_utc=datetime.now(timezone.utc).isoformat(),fit_artifacts=dict(artifacts)))
    rows=[]
    for case_id in sorted(fits):
        fit=fits[case_id];fp=OUT/(case_id+'-fit.json');forecast=forecast_model(fit,cfg,sha(fp));p=OUT/(case_id+'-forecast.json')
        write(p,forecast);artifacts[str(p)]=sha(p)
        rows.append(dict(id=case_id,n=fit['n'],diversity=fit['diversity'],schedule=fit['schedule'],optics=fit['optics'],
            fit_file=str(fp),forecast_file=str(p),unknown_parameters=fit['unknown_parameters'],local_rank=fit['local_rank'],failures=fit['failures'],
            optimizer_successes=sum(c['source']=='multistart' and c['optimizer']['success'] for c in fit['candidates']),
            tubes={name:dict(candidates=len(t['candidate_ids']),maximum_pair_forecast_separation=t['maximum_pair_forecast_separation'],
                first_four_forecast_separation=t['first_four_forecast_separation'],ambiguous=t['ambiguous'],witness=t['witness']) for name,t in forecast['tubes'].items()}))
        print('forecast_scored',case_id,'widths',{name:t['maximum_pair_forecast_separation'] for name,t in forecast['tubes'].items()},flush=True)
    artifacts[str(OUT/'fit_freeze.json')]=sha(OUT/'fit_freeze.json')
    assert all(sha(p)==h for p,h in hashes.items())
    result=dict(status='complete',cases=rows,artifacts=artifacts,elapsed_seconds=time.perf_counter()-start,
        opened_experimental_arrays=[],production_code_changed=False,experimental_forecast_ready=False,
        interpretation='bounded synthetic found envelopes; absent witnesses do not prove uniqueness')
    write(OUT/'result.json',result);print('complete elapsed_seconds',result['elapsed_seconds'],flush=True)

if __name__=='__main__':main()
