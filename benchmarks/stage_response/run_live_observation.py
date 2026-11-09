"""Synthetic observation qualification; never loads experimental arrays."""
from datetime import datetime,timezone
from pathlib import Path
import hashlib,json,sys
import numpy as np
from scipy.integrate import solve_ivp
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]))
from embryo.regulation import RegulatoryNetwork
from live_observation import mean_fluorescence,relative_forecast,partition_nuclear_pool
BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
OUT=BASE/'live-observation-contract-v1'
META=BASE/'live-reporter-python-reader-v1/extraction-v2/result.json'
PREVIOUS=BASE/'division-adjustment-loeo-v1'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,v):
    with p.open('x') as f:json.dump(v,f,indent=2,allow_nan=False);f.write('\n')

def main():
    cfg=json.loads((HERE/'live_observation_config.json').read_text())
    assert not cfg['experimental_arrays_permitted'] and not cfg['kinetic_fitting_permitted']
    prior=json.loads((PREVIOUS/'review.json').read_text())
    assert prior['status']=='pass' and prior['result_sha256']==sha(PREVIOUS/'result.json')
    paths=[Path(__file__),HERE/'live_observation.py',HERE/'review_live_observation.py',HERE/'live_observation_config.json',
           HERE/'LIVE_OBSERVATION_CONTRACT.md',HERE.parents[1]/'embryo/regulation.py',
           HERE.parents[1]/'tests/test_live_observation.py',META,PREVIOUS/'result.json',PREVIOUS/'review.json']
    pins={str(p):sha(p) for p in paths};OUT.mkdir(exist_ok=False)
    write(OUT/'registration.json',dict(registered_utc=datetime.now(timezone.utc).isoformat(),config=cfg,
        source_hashes=pins,synthetic_tests_passed=15,source_paper='https://pmc.ncbi.nlm.nih.gov/articles/PMC12406577/'))
    metadata=json.loads(META.read_text());schema={}
    for name in cfg['development']:
        matches=[r for r in metadata['files'] if Path(r['file']).name.startswith(name+'_')]
        row=max(matches,key=lambda r:r['structure']['nodes'])
        assert row['status']=='structural_pass'
        schema[name]=dict(file=row['file'],node_columns=row['node_columns'])
    net=RegulatoryNetwork(np.eye(1),**cfg['parameters']);hours=np.asarray(cfg['hours']);k=cfg['illustrative_clock_per_hour']
    cases={}
    for name,case in cfg['cases'].items():
        y0=np.asarray(case['state']);g=np.asarray(cfg['gain'])*case['gain_factor'];b=np.asarray(cfg['background'])
        sol=solve_ivp(lambda t,y:k*net.rhs(y),(hours[0],hours[-1]),y0,t_eval=hours,method='DOP853',rtol=cfg['rtol'],atol=cfg['atol'])
        assert sol.success and np.isfinite(sol.y).all() and np.all(sol.y>0)
        pred=mean_fluorescence(sol.y[:2].T,1,g,b)
        via_relative=relative_forecast(sol.y[:2].T,y0[:2],pred[0],b/pred[0])
        assert np.max(abs(via_relative-pred))<=cfg['algebra_tolerance']
        cases[name]=dict(state=sol.y.T.tolist(),fluorescence=pred.tolist(),
            initial_state_derivative_per_hour=(k*net.rhs(y0)).tolist(),
            initial_fluorescence_derivative_per_hour=(g*k*net.rhs(y0)[:2]).tolist(),
            end_relative_change=(pred[-1]/pred[0]-1).tolist())
    initial=[v['fluorescence'][0] for v in cases.values()]
    assert all(np.array_equal(x,initial[0]) for x in initial)
    q,v=partition_nuclear_pool(20,10,.3,.3)
    partition=dict(mother_amount=20,mother_volume=10,daughter_amounts=q.tolist(),daughter_volumes=v.tolist(),
        mother_fluorescence=float(mean_fluorescence(20,10,3,1)),daughter_fluorescence=mean_fluorescence(q,v,3,1).tolist())
    assert all(sha(p)==h for p,h in pins.items())
    result=dict(status='complete',scope='synthetic initial-value examples, not experimental forecasts',
        schema_metadata=schema,hours=hours.tolist(),cases=cases,partition=partition,
        background_example=dict(latent_relative_change=.5,no_background_observed_change=.5,half_background_observed_change=.25),
        opened_experimental_arrays=[],kinetics_fitted=False,production_code_changed=False,
        experimental_forecast_ready=False,
        outstanding=['preforecast ICM eligibility','gain/background or explicit uncertainty assumptions',
          'reporter response approximation','N/G/F initialization with full ligand dynamics','reception and physical clock'])
    write(OUT/'result.json',result)
    print(json.dumps({n:{'initial_derivative':c['initial_fluorescence_derivative_per_hour'],
        'end_relative_change':c['end_relative_change']} for n,c in cases.items()},indent=2))
    print('metadata',json.dumps(schema));print('experimental_forecast_ready',False)

if __name__=='__main__':main()
