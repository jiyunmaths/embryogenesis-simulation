"""Fixed CPU accuracy ladder on saved geometry; no GPU/production imports."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
import fcntl
import importlib.util
from itertools import combinations, product
import json
from multiprocessing import get_context
import os
from pathlib import Path
import platform
import sys
import time
import traceback

import numpy as np
import scipy
from scipy.integrate import solve_ivp

REPO = Path(__file__).resolve().parents[3]
SOURCE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/fresh-regulatory-pilot')
DEST = SOURCE.with_name('fresh-regulatory-reference-recovery')
REF_PATH = REPO/'archive/study-reviews/2026-10-29-amount-reference/recovery.py'
spec = importlib.util.spec_from_file_location('fresh_reference_equations', REF_PATH)
REF = importlib.util.module_from_spec(spec); spec.loader.exec_module(REF)
read, write, sha, logerr = REF.read, REF.write, REF.sha, REF.log_error
now = lambda: datetime.now(timezone.utc).isoformat()


def integrate(geo, state, q, u, chemistry, method, rtol, atol, max_step):
    if len(geo.t) == 1:
        return state[None,:].copy(), state[None,:].copy(), [0,0,0]
    rhs, jac = REF.equations(geo,q,u,chemistry)
    scale = np.r_[atol*REF.scales(geo.v.min(0),chemistry['eta']), [atol]*3]
    sol = solve_ivp(rhs,(geo.t[0],geo.t[-1]),state,method=method,jac=jac,
                    rtol=rtol,atol=scale,max_step=max_step,dense_output=True)
    if not sol.success:
        raise FloatingPointError(sol.message)
    return sol.sol(geo.t).T, sol.y.T, [sol.nfev,sol.njev,sol.nlu]


def birth(state, transfer, old_v, new_v, q, u, eta):
    n = len(old_v); amounts = state[:3*n].reshape(3,n)
    new = amounts@transfer.T
    errors = dict(event=float(np.max(abs(new.sum(1)-amounts.sum(1))/np.maximum(1.,abs(amounts.sum(1))))),
        birth=logerr(new/REF.scales(new_v,eta).reshape(3,-1),
                     (amounts/REF.scales(old_v,eta).reshape(3,-1))@(transfer>0).T),
        volume=float(abs(transfer@old_v/new_v-1).max()))
    new_q,new_u = transfer@q,transfer@u
    for before,after in ((q,new_q),(u,new_u)):
        errors['event'] = max(errors['event'],float(abs(after.sum()-before.sum())/max(1.,abs(before.sum()))))
    return np.r_[new.ravel(),state[-3:]],new_q,new_u,errors


def compare(a,b):
    maximum=dict(max_log=-1.)
    with np.load(a) as x,np.load(b) as y:
        assert set(x.files)==set(y.files)
        epochs=len([k for k in x.files if k.startswith('times_')])
        for epoch in range(epochs):
            t,ids=x[f'times_{epoch}'],x[f'ids_{epoch}']
            np.testing.assert_array_equal(t,y[f'times_{epoch}']);np.testing.assert_array_equal(ids,y[f'ids_{epoch}'])
            aa,bb=x[f'amount_states_{epoch}'][:,:-3],y[f'amount_states_{epoch}'][:,:-3]
            if not(np.isfinite(aa).all() and np.isfinite(bb).all() and np.all(aa>0) and np.all(bb>0)):
                raise FloatingPointError('Invalid reference amounts')
            errors=abs(np.log(aa/bb)); i,j=np.unravel_index(errors.argmax(),errors.shape)
            if errors[i,j]>maximum['max_log']:
                maximum=dict(max_log=float(errors[i,j]),epoch=epoch,time=float(t[i]),
                    species=('N','G','F')[j//len(ids)],cell_id=int(ids[j%len(ids)]))
    return maximum


def verify(p):
    for file,expected in p['pinned_sha256'].items():
        if sha(file)!=expected:
            raise ValueError('Changed input/source: '+file)


def prepare():
    if DEST.exists():
        raise FileExistsError('Never overwrite an earlier attempt: '+str(DEST))
    original=read(SOURCE/'protocol.json'); prior=read(REPO/'docs/fresh_regulatory_pilot_assessment.json')
    assert read(SOURCE/'status.json')['state']=='failed' and prior['scientific_acceptance'] is False
    pins=dict(original['pinned_sha256'])
    inputs=[SOURCE/name for name in ('protocol.json','status.json','launch.json','pairs/control.json')]
    for job in original['jobs']:
        folder=SOURCE/job['key']
        inputs += [folder/name for name in ('history.json','events.json','mechanical-events.json','native-geometry.npz','result.json')]
        inputs += list((folder/'reference').glob('*/*.json'))+list((folder/'reference').glob('*/*.npz'))
    for file in inputs:
        actual=sha(file)
        assert actual==prior['pinned_sha256'][str(file)],str(file)
        pins[str(file)]=actual
    extras=[Path(__file__),REF_PATH,REPO/'docs/fresh_regulatory_reference_recovery.md',
        REPO/'docs/fresh_regulatory_pilot_assessment.json',REPO/'docs/fresh_regulatory_pilot_assessment.md',
        REPO/'tests/test_fresh_regulatory_reference.py',Path(__file__).with_name('tests.log')]
    pins.update({str(f):sha(f) for f in extras})
    tolerance={'strict':[1e-11,1e-13],'stricter':[1e-12,1e-14]}
    caps={'original_step':.01875,'quarter_step':.0046875}
    jobs=[]
    for source,method,tol,cap in product(original['jobs'],('Radau','BDF'),tolerance,caps):
        jobs.append(dict(key=f'{source["clock"]}_{method}_{tol}_{cap}',source=source['key'],clock=source['clock'],
            method=method,tolerance=tol,rtol=tolerance[tol][0],atol=tolerance[tol][1],cap=cap,max_step=caps[cap]))
    p=dict(created_utc=now(),source=str(SOURCE),root=str(DEST),jobs=jobs,workers=4,chemistry=original['config']['chemistry'],
        limits=original['config']['limits'],source_protocol_sha256=sha(SOURCE/'protocol.json'),
        independent_histories=[1201],branch='control',pinned_sha256=pins,
        design='docs/fresh_regulatory_reference_recovery.md',gpu_required=False,
        scope='CPU reference recovery only; original failed attempt preserved; no new histories or mechanical paths',
        environment=dict(python=sys.version,executable=sys.executable,numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform()))
    verify(p)
    DEST.mkdir();(DEST/'sources').mkdir()
    for f in extras:(DEST/'sources'/f.name).write_bytes(f.read_bytes())
    write(DEST/'protocol.json',p);write(DEST/'status.json',dict(state='prepared',protocol_sha256=sha(DEST/'protocol.json'),updated_utc=now()))
    print(json.dumps(dict(root=str(DEST),jobs=len(jobs),pins=len(pins))),flush=True)


def solve(job):
    p=read(DEST/'protocol.json');c=p['chemistry'];lim=p['limits'];src=SOURCE/job['source'];folder=DEST/job['key']
    folder.mkdir();begin=time.monotonic()
    try:
        history=read(src/'history.json');events=read(src/'events.json');mechanics=read(src/'mechanical-events.json')
        with np.load(src/'native-geometry.npz') as z:arrays=dict(z)
        geos=[REF.Geometry(arrays,i) for i in range(len(events)+1)];maps=[REF.transfer(e) for e in mechanics]
        assert len(events)==len(mechanics)==31 and len(history)==161
        for i,(e,m,T) in enumerate(zip(events,mechanics,maps)):
            assert e['time']==m['time']==geos[i].t[-1]==geos[i+1].t[0] and e['parent']==m['parent']
            assert e['ids_before']==geos[i].ids and e['ids_after']==geos[i+1].ids
            np.testing.assert_array_equal(T,e['transfer'])
            np.testing.assert_array_equal(e['volumes_before'],geos[i].v[-1]);np.testing.assert_array_equal(e['volumes_after'],geos[i+1].v[0])
        records=[dict(time=h['time'],ids=h['ids'],values=np.array(h['paths']['2']['concentrations'])[0]) for h in history]
        for e in events:
            for side in ('before','after'):
                values=np.array(e['paths']['2'][side])[0]/REF.scales(np.array(e['volumes_'+side]),c['eta']).reshape(3,-1)
                records.append(dict(time=e['time'],ids=e['ids_'+side],values=values))
        initial=np.array(history[0]['paths']['2']['amounts'])[0].ravel();state=np.r_[initial,0.,0.,0.]
        initial_ligand=initial[2:].sum();q=np.array(history[0]['q']);u=np.array(history[0]['u'])
        native={};samples=[];errors=dict(online=0.,budget=0.,event=0.,birth=0.,volume=0.);stats=np.zeros(3,dtype=np.int64)
        for epoch,geo in enumerate(geos):
            n=len(geo.ids)
            states,internal,counts=integrate(geo,state,q,u,c,job['method'],job['rtol'],job['atol'],job['max_step']);stats+=counts
            for values in (states,internal):
                if not np.isfinite(values).all() or np.any(values[:,:-3]<=0):
                    raise FloatingPointError('Nonpositive/nonfinite independent state')
                production,bulk,uptake=values[:,-3:].T
                denominator=np.maximum(1.,np.maximum(initial_ligand,np.maximum(abs(production),abs(bulk)+abs(uptake))))
                errors['budget']=max(errors['budget'],float((abs(values[:,2*n:3*n].sum(1)-initial_ligand-production+bulk+uptake)/denominator).max()))
            native[f'times_{epoch}']=geo.t;native[f'ids_{epoch}']=np.array(geo.ids);native[f'amount_states_{epoch}']=states
            for record in records:
                if record['ids']!=geo.ids:continue
                i=int(np.argmin(abs(geo.t-record['time'])));assert abs(geo.t[i]-record['time'])<1e-9
                y=(states[i,:3*n]/REF.scales(geo.v[i],c['eta'])).reshape(3,n)
                errors['online']=max(errors['online'],logerr(y,record['values']))
                samples.append(dict(time=record['time'],ids=geo.ids,concentrations=y.tolist(),budget=states[i,-3:].tolist()))
            state=states[-1].copy()
            if epoch<len(events):
                np.testing.assert_allclose(q,events[epoch]['q_before'],rtol=0,atol=1e-13)
                np.testing.assert_allclose(u,events[epoch]['u_before'],rtol=0,atol=1e-13)
                state,q,u,err=birth(state,maps[epoch],geo.v[-1],geos[epoch+1].v[0],q,u,c['eta'])
                for k,v in err.items():errors[k]=max(errors[k],v)
                np.testing.assert_allclose(q,events[epoch]['q_after'],rtol=0,atol=1e-13)
                np.testing.assert_allclose(u,events[epoch]['u_after'],rtol=0,atol=1e-13)
            write(folder/'progress.json',dict(epoch=epoch+1,epochs=len(geos),time=float(geo.t[-1]),seconds=time.monotonic()-begin,updated_utc=now()))
        assert len(samples)==len(records)==223
        np.savez_compressed(folder/'native.npz',**native);write(folder/'samples.json',samples)
        bounds=dict(online=lim['online_reference_log'],budget=lim['continuous_budget'],event=lim['event_budget'],birth=lim['birth_log'],volume=lim['event_volume_adjustment'])
        checks={k:errors[k]<v for k,v in bounds.items()}
        result=dict(job=job,complete=True,passed=all(checks.values()),errors=errors,checks=checks,nfev=int(stats[0]),njev=int(stats[1]),nlu=int(stats[2]),
            matched_records=len(samples),epochs=len(geos),native_knots=sum(len(g.t) for g in geos),seconds=time.monotonic()-begin,completed_utc=now(),
            files={f:sha(folder/f) for f in ('native.npz','samples.json')})
        write(folder/'result.json',result);return result
    except Exception:
        write(folder/'failure.json',dict(error=traceback.format_exc(),seconds=time.monotonic()-begin,updated_utc=now()))
        raise


def assess(p,results):
    comparisons=[];old_comparisons=[]
    for clock in ('fine','refined'):
        rows=[x for x in results if x['job']['clock']==clock]
        for a,b in combinations(rows,2):
            aa,bb=a['job']['key'],b['job']['key'];err=compare(DEST/aa/'native.npz',DEST/bb/'native.npz')
            comparisons.append(dict(clock=clock,first=aa,second=bb,passed=err['max_log']<p['limits']['solver_log'],**err))
        reference=next(x for x in rows if x['job']['method']=='Radau' and x['job']['tolerance']=='stricter' and x['job']['cap']=='quarter_step')
        for tolerance,method in product(('original','tighter'),('Radau','BDF')):
            file=SOURCE/reference['job']['source']/'reference'/tolerance/(method+'.npz')
            old_comparisons.append(dict(clock=clock,old=str(file),new=reference['job']['key'],**compare(file,DEST/reference['job']['key']/'native.npz')))
    result=dict(complete=len(results)==len(p['jobs']),passed=all(x['passed'] for x in results+comparisons),
        results=results,comparisons=comparisons,old_reference_diagnostics=old_comparisons,
        protocol_sha256=sha(DEST/'protocol.json'),separate_saved_data_review_required=True,
        original_attempt_stays_failed=True,cell_specific_trajectory_qualified=False,completed_utc=now())
    write(DEST/'assessment.json',result)
    return result


def run():
    with (DEST/'coordinator.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        p=read(DEST/'protocol.json');status=read(DEST/'status.json')
        assert status['state']=='prepared' and status['protocol_sha256']==sha(DEST/'protocol.json')
        for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
            assert os.environ.get(name)=='1',name
        verify(p);begin=time.monotonic();results=[];failures=[]
        try:
            write(DEST/'status.json',dict(state='running',completed=0,total=len(p['jobs']),updated_utc=now()))
            with ProcessPoolExecutor(p['workers'],mp_context=get_context('spawn')) as pool:
                futures={pool.submit(solve,job):job for job in p['jobs']}
                for future in as_completed(futures):
                    try:
                        row=future.result();results.append(row)
                        print(json.dumps(dict(job=row['job']['key'],passed=row['passed'],seconds=row['seconds'],online=row['errors']['online'])),flush=True)
                    except Exception:
                        failures.append(dict(job=futures[future],error=traceback.format_exc()))
                    write(DEST/'status.json',dict(state='running',completed=len(results),failures=failures,total=len(p['jobs']),seconds=time.monotonic()-begin,updated_utc=now()))
            if failures:raise RuntimeError('Worker failures: '+str(failures))
            write(DEST/'status.json',dict(state='comparing_native_arrays',completed=len(results),total=len(p['jobs']),seconds=time.monotonic()-begin,updated_utc=now()))
            result=assess(p,results);verify(p)
            write(DEST/'status.json',dict(state='complete_pending_review' if result['passed'] else 'failed',passed=result['passed'],completed=len(results),seconds=time.monotonic()-begin,updated_utc=now()))
            print(json.dumps(dict(complete=True,passed=result['passed'],max_pair_log=max(x['max_log'] for x in result['comparisons']),seconds=time.monotonic()-begin)),flush=True)
        except Exception:
            write(DEST/'status.json',dict(state='failed',passed=False,error=traceback.format_exc(),seconds=time.monotonic()-begin,updated_utc=now()))
            raise


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=('prepare','run'));args=parser.parse_args()
    prepare() if args.action=='prepare' else run()
