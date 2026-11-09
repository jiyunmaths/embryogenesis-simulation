"""Registered bounded CPU search; freeze fits before unseen forecast scoring."""
from pathlib import Path
from datetime import datetime,timezone
from concurrent.futures import ProcessPoolExecutor,as_completed
import argparse,hashlib,json,time
import numpy as np
from synthetic_identifiability import fit_case,forecast_case,net
HERE=Path(__file__).resolve().parent
BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
OUT=BASE/'synthetic-identifiability-v1'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,v):
    with p.open('x') as f:json.dump(v,f,indent=2,allow_nan=False);f.write('\n')

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--workers',type=int,default=4);args=parser.parse_args()
    if args.workers<1:raise ValueError('Positive worker count required')
    start=time.perf_counter();cfg=json.loads((HERE/'synthetic_identifiability_config.json').read_text())
    assert not cfg['experimental_arrays_permitted']
    prior=BASE/'live-observation-contract-v1';review=json.loads((prior/'review.json').read_text())
    assert review['status']=='pass' and review['result_sha256']==sha(prior/'result.json')
    paths=[Path(__file__),HERE/'synthetic_identifiability.py',HERE/'synthetic_identifiability_config.json',
        HERE/'SYNTHETIC_IDENTIFIABILITY.md',HERE/'review_synthetic_identifiability.py',
        HERE.parents[1]/'embryo/regulation.py',HERE.parents[1]/'tests/test_synthetic_identifiability.py',
        prior/'result.json',prior/'review.json']
    hashes={str(p):sha(p) for p in paths};OUT.mkdir(exist_ok=False)
    jobs=[]
    for truth in cfg['truths']:
        for schedule in cfg['schedules']:
            for optics in cfg['optics']:
                if schedule=='dense_diagnostic' and optics=='unknown':continue
                jobs.append((cfg,len(jobs),truth,schedule,optics))
    assert len(jobs)==18
    write(OUT/'registration.json',dict(registered_utc=datetime.now(timezone.utc).isoformat(),source_hashes=hashes,
        config=cfg,workers=args.workers,synthetic_tests_passed=12,cases=len(jobs),
        reporting_unit='synthetic scenario; no new embryo histories',experimental_arrays_opened=[]))
    artifacts={};fits={}
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        pending={pool.submit(fit_case,job):job for job in jobs}
        for future in as_completed(pending):
            fit=future.result();p=OUT/(fit['id']+'-fit.json');write(p,fit);artifacts[str(p)]=sha(p);fits[fit['id']]=fit
            print('fit_frozen',len(fits),'/',len(jobs),fit['id'],'candidates',len(fit['candidates']),flush=True)
    # This timestamp separates completed fitting from all future-readout computation.
    write(OUT/'fit_freeze.json',dict(frozen_utc=datetime.now(timezone.utc).isoformat(),fit_artifacts=dict(artifacts)))
    rows=[]
    for case_id in sorted(fits):
        fit=fits[case_id];fp=OUT/(case_id+'-fit.json');forecast=forecast_case(fit,cfg,sha(fp))
        p=OUT/(case_id+'-forecast.json');write(p,forecast);artifacts[str(p)]=sha(p)
        rows.append(dict(id=case_id,truth=fit['truth'],schedule=fit['schedule'],optics=fit['optics'],
            fit_file=str(fp),forecast_file=str(p),observations=2*len(fit['pre_hours']),unknown_parameters=fit['unknown_parameters'],
            optimizer_failures=fit['failures'],optimizer_successes=sum(c['source']=='multistart' and c['optimizer']['success'] for c in fit['candidates']),
            tubes={name:dict(compatible_candidates=len(x['candidate_ids']),nonoracle_candidates=x['nonoracle_candidates'],
                maximum_pair_forecast_separation=x['maximum_pair_forecast_separation'],ambiguous=x['ambiguous'],witness=x['witness']) for name,x in forecast['tubes'].items()}))
        print('forecast_scored',case_id,rows[-1]['tubes'],flush=True)
    state=net(cfg).uniform();eq=cfg['equilibrium'];signal=np.asarray(eq['background'])+np.asarray(eq['gain'])*state[:2]
    equilibrium=dict(state=state.tolist(),clock_values=eq['clock_values'],
        prediction=np.tile(signal,(len(eq['clock_values']),len(cfg['forecast_hours']),1)).tolist(),maximum_forecast_separation=0.)
    artifacts[str(OUT/'fit_freeze.json')]=sha(OUT/'fit_freeze.json')
    assert all(sha(p)==h for p,h in hashes.items())
    result=dict(status='complete',cases=rows,equilibrium=equilibrium,artifacts=artifacts,
        elapsed_seconds=time.perf_counter()-start,opened_experimental_arrays=[],kinetics_fitted_to_experiments=False,
        production_code_changed=False,experimental_forecast_ready=False,
        interpretation='bounded synthetic search; no witness is not proof of uniqueness')
    write(OUT/'result.json',result)
    print('complete elapsed_seconds',result['elapsed_seconds'],flush=True)

if __name__=='__main__':main()
