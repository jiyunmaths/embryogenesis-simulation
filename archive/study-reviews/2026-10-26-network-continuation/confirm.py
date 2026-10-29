import json
from pathlib import Path
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.integrate import solve_ivp

from embryo.network_review import sha,system,measurements,integrate_case

ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/network-continuation')


def perturb(task):
    folder,job,settings,control,sign=task;folder=Path(folder);folder.mkdir()
    n=len(job['volumes']);v=np.array(job['volumes']);control=np.array(control)
    initial=control.reshape(2,n).copy();amount=initial@v
    initial*=np.exp(sign*.01*np.sin(np.arange(2*n).reshape(2,n)+1))
    initial*=amount[:,None]/(initial@v)[:,None];paths={};times=np.arange(0,242,2.)
    for method in ['Radau','BDF']:
        sol=solve_ivp(lambda t,y:system(y,.01,job,settings)[0],(0,240),initial.ravel(),t_eval=times,
                      jac=lambda t,y:system(y,.01,job,settings)[1],method=method,rtol=1e-12,atol=1e-14)
        assert sol.success and np.isfinite(sol.y).all() and np.all(sol.y>0)
        paths[method]=sol.y.T
    error=float(abs(np.log(paths['BDF']/paths['Radau'])).max())
    end=paths['BDF'][-1];distance=float(np.sqrt(np.sum(v[None,:]*np.log(end.reshape(2,n)/control.reshape(2,n))**2)/(2*v.sum())))
    m=measurements(end,.01,job,settings)
    passed=error<1e-5 and distance<1e-4 and m['residual']<1e-6 and m['growth']<-1e-8
    np.savez_compressed(folder/'paths.npz',times=times,control=control,initial=initial,**paths)
    result=dict(job=job['key'],sign=sign,passed=bool(passed),solver_log_error=error,return_log_rms=distance,**m,arrays_sha256=sha(folder/'paths.npz'))
    (folder/'result.json').write_text(json.dumps(result,indent=2)+'\n');return result


def main():
    out=ROOT/'review/confirmation'
    if out.exists():raise FileExistsError(out)
    original=json.loads((ROOT/'review/review.json').read_text());assert original['passed']
    p=json.loads((ROOT/'protocol.json').read_text());jobs={j['key']:j for j in p['jobs']}
    settings=next(s for s in p['config']['slices'] if s['name']=='withdrawal')
    selected=[r for r in original['dynamics'] if r['slice']=='withdrawal' and r['outcome']=='pattern']
    assert {(r['history'],r['branch'],r['start']) for r in selected}=={(1102,'off','exact'),(1103,'off','exact'),(1103,'tension_adhesion','exact')}
    out.mkdir();pins={str(q.resolve()):sha(q) for q in [Path(__file__),Path('embryo/network_review.py'),Path('docs/network_continuation_confirmation.md'),ROOT/'protocol.json',ROOT/'summary.json',ROOT/'review/review.json']}
    record=dict(selected=selected,sha256=pins,decision='All exceptions selected; thresholds fixed in design before runs')
    (out/'protocol.json').write_text(json.dumps(record,indent=2)+'\n');started=time.monotonic();coarse_tasks=[]
    for r in selected:
        key=r['job'].replace('_fine','_coarse');job=jobs[key]
        with np.load(ROOT/f"{key}_withdrawal_exact_ds0.02/branch.npz") as arrays:initial=arrays['states'][0].copy()
        coarse_tasks.append((str(out/key),job,settings,'exact',initial))
    with ProcessPoolExecutor(3) as pool:coarse=list(pool.map(integrate_case,coarse_tasks))
    pairs=[];tasks=[]
    for a,b in zip(selected,coarse):
        error=float(abs(np.log(np.array(a['endpoint'])/b['endpoint'])).max())
        pairs.append(dict(history=a['history'],branch=a['branch'],passed=a['outcome']==b['outcome']=='pattern' and error<.001,endpoint_log_error=error))
        for r in [a,b]:
            for sign in [-1,1]:tasks.append((str(out/f"{r['job']}_perturb_{sign}"),jobs[r['job']],settings,r['endpoint'],sign))
    with ProcessPoolExecutor(4) as pool:perturbed=list(pool.map(perturb,tasks))
    for q,h in pins.items():assert sha(q)==h,q
    result=dict(passed=all(p['passed'] for p in pairs) and all(p['passed'] for p in perturbed),pairs=pairs,coarse=coarse,perturbations=perturbed,
                seconds=time.monotonic()-started,protocol_sha256=sha(out/'protocol.json'))
    (out/'review.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ['coarse','perturbations']},indent=2))


if __name__=='__main__':main()
