"""Independent scalar RHS and observation reconstruction for synthetic cases."""
from pathlib import Path
import hashlib,json
import numpy as np
from scipy.integrate import solve_ivp
BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
OUT=BASE/'live-observation-contract-v1'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def main():
    reg=json.loads((OUT/'registration.json').read_text());r=json.loads((OUT/'result.json').read_text());cfg=reg['config']
    for p,h in reg['source_hashes'].items():assert sha(p)==h,p
    assert r['status']=='complete' and r['opened_experimental_arrays']==[] and not r['kinetics_fitted']
    assert not r['production_code_changed'] and not r['experimental_forecast_ready']
    p=cfg['parameters'];k=cfg['illustrative_clock_per_hour'];t=np.asarray(cfg['hours']);maximum_state=0.;maximum_algebra=0.
    def rhs(t,y):
        n,g,f=y
        return k*np.array([p['alpha']/(1+(f*g/p['K']**2)**2)-n,
                           (f/(1+n*n)-g)/p['tau_g'],(n-f)/p['tau_f']])
    for name,spec in cfg['cases'].items():
        saved=r['cases'][name];y0=np.asarray(spec['state']);gain=np.asarray(cfg['gain'])*spec['gain_factor'];bg=np.asarray(cfg['background'])
        sol=solve_ivp(rhs,(t[0],t[-1]),y0,t_eval=t,method='Radau',rtol=cfg['rtol']*.1,atol=cfg['atol']*.1)
        assert sol.success and np.isfinite(sol.y).all() and np.all(sol.y>0)
        err=float(np.max(abs(sol.y.T-np.asarray(saved['state']))));maximum_state=max(maximum_state,err)
        assert err<=cfg['solver_state_tolerance']
        state=np.asarray(saved['state']);expected=bg+gain*state[:,:2]
        values=[np.max(abs(expected-np.asarray(saved['fluorescence']))),
            np.max(abs(rhs(0,y0)-saved['initial_state_derivative_per_hour'])),
            np.max(abs(gain*rhs(0,y0)[:2]-saved['initial_fluorescence_derivative_per_hour'])),
            np.max(abs(expected[-1]/expected[0]-1-saved['end_relative_change']))]
        maximum_algebra=max(maximum_algebra,*[float(v) for v in values]);assert maximum_algebra<=cfg['algebra_tolerance']
    low=r['cases']['low_ligand'];high=r['cases']['high_ligand'];scaled=r['cases']['rescaled_state']
    assert low['fluorescence'][0]==high['fluorescence'][0]==scaled['fluorescence'][0]
    assert low['initial_state_derivative_per_hour'][1]<0<high['initial_state_derivative_per_hour'][1]
    assert any(abs(a-b)>cfg['solver_state_tolerance'] for a,b in zip(low['end_relative_change'],scaled['end_relative_change']))
    partition=r['partition'];assert sum(partition['daughter_amounts'])==partition['mother_amount']
    assert sum(partition['daughter_volumes'])==partition['mother_volume']
    for amount,volume,signal in zip(partition['daughter_amounts'],partition['daughter_volumes'],partition['daughter_fluorescence']):
        assert abs(amount/volume-partition['mother_amount']/partition['mother_volume'])<cfg['algebra_tolerance']
        assert signal==partition['mother_fluorescence']==1+3*amount/volume
    meta=json.loads((BASE/'live-reporter-python-reader-v1/extraction-v2/result.json').read_text())
    for name,entry in r['schema_metadata'].items():
        rows=[x for x in meta['files'] if Path(x['file']).name.startswith(name+'_')]
        row=sorted(rows,key=lambda x:x['structure']['nodes'])[-1]
        assert entry==dict(file=row['file'],node_columns=row['node_columns'])
    review=dict(status='pass',result_sha256=sha(OUT/'result.json'),reviewer_sha256=sha(__file__),
        synthetic_cases=3,maximum_state_difference=maximum_state,maximum_algebra_error=maximum_algebra,
        ligand_changes_initial_G_derivative_sign=True,experimental_forecast_ready=False,
        caveat='instantaneous ambiguity; no full-prehistory identifiability inference')
    with (OUT/'review.json').open('x') as f:json.dump(review,f,indent=2);f.write('\n')
    print(json.dumps(review,indent=2))

if __name__=='__main__':main()
