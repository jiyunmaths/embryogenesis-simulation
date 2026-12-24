"""Freeze the e2 junction and both baselines before reading held-out volumes."""
import hashlib
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
PREV = HERE.parent/'2026-12-03-independent-pocket-forecast'
MODEL = HERE.parent/'2026-12-03-junction-opening'
FIT = HERE.parent/'2026-12-03-e2-junction-pair/fit_results.json'
sys.path.insert(0, str(MODEL))
from simulate import Case, ReceivingPocket, run

LOCK = 'e859362936e637e74285b8e92ff2ec959930bae09ac0e685dfce5df4bbb1d8e2'
T = [1,2,2.5,3,4,4.5,5,30,31,33,35]
def digest(p):
    with Path(p).open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()
def record(p, data):
    blob = json.dumps(data,indent=2,allow_nan=False)+'\n'
    if p.exists():
        assert p.read_text()==blob, f'Frozen record differs: {p}'
    else:
        with p.open('x') as f: f.write(blob)

def crossings(t,v):
    """Transitions to/from strictly B>A. Ties with no change of leader are skipped."""
    d = np.diff(v,axis=1)[:,0]
    nz=np.flatnonzero(d)
    events=[]
    for i,j in zip(nz[:-1],nz[1:]):
        if (d[i]>0)!=(d[j]>0):
            when=t[i]-d[i]*(t[j]-t[i])/(d[j]-d[i]) if j==i+1 else t[j-1]
            events.append(dict(minute=float(when),leader='B' if d[j]>0 else 'A'))
    return events

def solve(job):
    key, n, method, initial, start = job
    fit=json.loads(FIT.read_text())['scenarios'][1]['receiver']
    r=run((Case('peel'),n,method), inventory=start[0], receiver=ReceivingPocket(start[1],
          fit['stiffness_Pa_per_pL'],fit['supply_pL_min']),duration_s=2040)
    clock=np.asarray(r['seconds'])/60+1
    assert clock[0]==1 and clock[-1]==35
    volumes=np.c_[r['donor_pL'],r['neighbor_pL']]
    budget=np.max(np.abs(volumes.sum(axis=1)+r['stored_pL']-sum(start)-fit['supply_pL_min']*(clock-1)))
    assert np.min(volumes)>0 and max(budget,r['water_residual_pL'])<1e-6
    at=np.rint((np.array(T)-1)*60).astype(int)
    return key,f'{n}-{method}',dict(volumes=volumes[at].tolist(),rank_events=crossings(clock,volumes),
                water_error_pL=float(max(budget,r['water_residual_pL'])),minimum_pL=float(np.min(volumes)))

def main():
    assert digest(HERE/'protocol.md')==LOCK
    prior=json.loads((PREV/'forecast.json').read_text())['inputs']
    cases={}
    jobs=[]
    for k in ('1.5','1.8','2.1'):
        a,b=[np.array(row['groups']['tissue'][k]['volumes']) for row in prior]
        assert a[0]>a[1] and b[0]>b[1]
        t=np.arange(2041)/60+1
        linear=np.maximum(0,b+(t-1)[:,None]*(b-a))
        cases[k]=dict(initial=a.tolist(),origin=b.tolist(), early_rate_pL_min=(b-a).tolist(),
                      constant={'volumes':[b.tolist() for _ in T],'rank_events':[]},
                      linear={'volumes':linear[np.rint((np.array(T)-1)*60).astype(int)].tolist(),
                              'rank_events':crossings(t,linear)},junction={})
        for n,m in [(96,'BDF'),(192,'BDF'),(192,'Radau')]: jobs.append((k,n,m,a,b))
    with ProcessPoolExecutor(4) as pool:
        for key,m,row in pool.map(solve,jobs): cases[key]['junction'][m]=row
    for c in cases.values():
        ref=c['junction']['192-BDF']
        for s in c['junction'].values():
            err=np.abs(np.array(s['volumes'])[1:]-np.array(ref['volumes'])[1:])/(np.array(T[1:])-1)[:,None]
            assert err.max()<.005
            assert [e['leader'] for e in ref['rank_events']]==[e['leader'] for e in s['rank_events']]
            assert all(abs(a['minute']-b['minute'])<.1 for a,b in zip(ref['rank_events'],s['rank_events']))
            s['max_rate_diff_pL_min']=float(err.max())
    p=HERE/'forecast.json'
    record(p,dict(embryo='201123_e4', protocol=LOCK,fit_sha256=digest(FIT), solver_sha256=digest(MODEL/'simulate.py'),
                  runner_sha256=digest(__file__),input_record_sha256=digest(PREV/'forecast.json'),minute=T,cases=cases))
    record(HERE/'receipt.json',dict(forecast_sha256=digest(p)))
if __name__=='__main__': main()
