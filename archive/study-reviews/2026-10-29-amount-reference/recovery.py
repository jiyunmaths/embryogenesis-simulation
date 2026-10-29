"""Independent NumPy amount reference. No production or concentration RHS imports."""
from pathlib import Path
import argparse
import hashlib
import json
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

REPO = Path(__file__).resolve().parents[3]
SOURCE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/online-regulation')
PRIOR = SOURCE/'native-knot-reference'
DEST = SOURCE/'amount-reference-recovery'
OLD = REPO/'archive/study-reviews/2026-10-28-online-regulation'
read = lambda p: json.loads(Path(p).read_text())
now = lambda: datetime.now(timezone.utc).isoformat()


def write(path, value):
    path = Path(path); temp = path.with_suffix(path.suffix+'.tmp')
    temp.write_text(json.dumps(value, indent=2)+'\n'); temp.replace(path)


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def log_error(a, b):
    a,b = np.asarray(a),np.asarray(b)
    assert a.shape == b.shape and np.isfinite(a).all() and np.isfinite(b).all()
    assert np.all(a>0) and np.all(b>0)
    return float(np.max(abs(np.log(a/b))))


class Geometry:
    def __init__(self, data, epoch):
        self.t = data[f'times_{epoch}']; self.v = data[f'volumes_{epoch}']
        self.g = data[f'graphs_{epoch}']; self.ids = data[f'ids_{epoch}'].tolist()
        assert np.all(np.diff(self.t)>0) and np.all(self.v>0)
        assert np.isfinite(self.v).all() and np.isfinite(self.g).all() and np.all(self.g>=0)
        assert self.v.shape == (len(self.t),len(self.ids))
        assert self.g.shape == (len(self.t),len(self.ids),len(self.ids))
        np.testing.assert_array_equal(self.g,self.g.transpose(0,2,1))
        assert np.all(np.diagonal(self.g,axis1=1,axis2=2)==0)

    def sample(self,t):
        eps = 8*np.finfo(float).eps*max(1.,abs(self.t[0]),abs(self.t[-1]))
        if not self.t[0]-eps <= t <= self.t[-1]+eps:
            raise ValueError('Geometry extrapolation outside epoch')
        k = min(max(int(np.searchsorted(self.t,t,side='right'))-1,0),len(self.t)-2)
        w = min(1.,max(0.,(t-self.t[k])/(self.t[k+1]-self.t[k])))
        return (1-w)*self.v[k]+w*self.v[k+1],(1-w)*self.g[k]+w*self.g[k+1]


def equations(geo,q,u,c):
    n=len(q); ii=np.arange(n)
    def unpack(t,y):
        v,g=geo.sample(t); E=c['eta']*v
        A,B,Q=y[:3*n].reshape(3,n)
        return v,E,np.diag(g.sum(1))-g,A,B,Q,A/v,B/v,Q/E
    def rhs(t,y):
        v,E,L,A,B,Q,N,G,F=unpack(t,y)
        production=q*N/c['tau_f']; bulk=c['theta']*Q/c['tau_f']; uptake=u*F/c['tau_f']
        return np.r_[v*c['alpha']/(1+(F*G/c['K']**2)**2)-A,
                     (v*F/(1+N*N)-B)/c['tau_g'],
                     production-bulk-uptake-c['length_squared']*(L@F)/c['tau_f'],
                     production.sum(),bulk.sum(),uptake.sum()]
    def jac(t,y):
        v,E,L,A,B,Q,N,G,F=unpack(t,y)
        z=F*G/c['K']**2; slope=-2*c['alpha']*z/(1+z*z)**2/c['K']**2
        J=np.zeros((3*n+3,3*n+3))
        J[ii,ii]=-1; J[ii,n+ii]=slope*F; J[ii,2*n+ii]=v/E*slope*G
        J[n+ii,ii]=-2*F*N/(1+N*N)**2/c['tau_g']; J[n+ii,n+ii]=-1/c['tau_g']
        J[n+ii,2*n+ii]=v/E/(1+N*N)/c['tau_g']
        J[2*n+ii,ii]=q/v/c['tau_f']
        J[2*n:3*n,2*n:3*n]=-c['length_squared']*L/E[None,:]/c['tau_f']
        J[2*n+ii,2*n+ii]-=(c['theta']+u/E)/c['tau_f']
        J[3*n,ii]=q/v/c['tau_f']; J[3*n+1,2*n+ii]=c['theta']/c['tau_f']
        J[3*n+2,2*n+ii]=u/E/c['tau_f']
        return J
    return rhs,jac


def transfer(event):
    before,after=event['ids_before'],event['ids_after']; children=event['children']
    v=np.asarray(event['volumes_after']); child_v=v[[after.index(x) for x in children]]
    first=child_v[0]/child_v.sum()
    fraction=(first,1-first)
    T=np.zeros((len(after),len(before)))
    for i,cell in enumerate(after):
        if cell in children:
            T[i,before.index(event['parent'])]=fraction[children.index(cell)]
        else:
            T[i,before.index(cell)]=1.
    return T


def scales(volumes,eta):
    return np.concatenate((volumes,volumes,eta*volumes),axis=-1)


def prepare():
    assert not DEST.exists(),'Never overwrite an earlier attempt'
    previous=read(PRIOR/'protocol.json'); assessment=read(PRIOR/'assessment.json')
    expected=dict(previous['pinned_sha256'])
    expected[str(PRIOR/'protocol.json')]=assessment['protocol_sha256']
    for case in assessment['cases']:
        for row in case['results']:
            expected[row['native_file']]=row['native_sha256']
            expected[str(Path(row['native_file']).with_suffix('.json'))]=row['samples_sha256']
    for path,digest in expected.items(): assert sha(path)==digest,path
    extras=[Path(__file__),REPO/'docs/online_amount_reference.md',REPO/'tests/test_online_amount_reference.py',
            PRIOR/'assessment.json',SOURCE/'preflight.json']
    extras += [REPO/'docs/online_amount_reference_recovery.md',REPO/'tests/test_online_amount_reference_recovery.py',
               Path(__file__).with_name('run.py')]
    extras += sorted(f for f in (SOURCE/'amount-reference').rglob('*') if f.is_file())
    expected.update({str(f):sha(f) for f in extras})
    DEST.mkdir(); (DEST/'sources').mkdir()
    for path in extras[:3]+extras[5:8]: (DEST/'sources'/path.name).write_bytes(path.read_bytes())
    write(DEST/'protocol.json',dict(created_utc=now(),original_protocol=previous['original_protocol'],
          pinned_sha256=expected,tolerances={'original':[1e-9,1e-11],'tighter':[1e-10,1e-12]},
          methods=['Radau','BDF'],workers=8,max_step=.01875,limits=previous['limits'],
          design='docs/online_amount_reference.md',recovery='docs/online_amount_reference_recovery.md',
          original_attempt=str(SOURCE/'amount-reference'),source_sha256=sha(__file__)))
    write(DEST/'status.json',dict(state='prepared',created_utc=now()))
    print(json.dumps(dict(state='prepared',pinned_files=len(expected),root=str(DEST))),flush=True)


def solve_job(args):
    clock,start,tolerance=args; folder=DEST/f'{clock}_{start}_{tolerance}'; folder.mkdir()
    begin=time.monotonic()
    try:
        p=read(DEST/'protocol.json'); old=p['original_protocol']; c=old['chemistry']; lim=p['limits']
        rtol,atol=p['tolerances'][tolerance]; j=('near_uniform','patterned').index(start)
        with np.load(SOURCE/clock/'native-geometry.npz') as data: arrays=dict(data)
        geos=[Geometry(arrays,i) for i in range(17)]
        history=read(SOURCE/clock/'history.json'); events=read(SOURCE/clock/'events.json')
        mechanics=read(SOURCE/clock/'mechanical-events.json'); maps=[transfer(e) for e in mechanics]
        assert len(history)==161 and len(events)==len(maps)==16
        for k,(e,m,T) in enumerate(zip(events,mechanics,maps)):
            assert e['time']==m['time'] and e['parent']==m['parent']
            assert e['ids_before']==geos[k].ids and e['ids_after']==geos[k+1].ids
            np.testing.assert_array_equal(T,e['transfer'])
        with np.load(old['formation']) as z: initial=z['Radau'][0 if j==0 else -1].copy()
        records=[dict(time=r['elapsed'],ids=r['ids'],one=np.array(r['paths']['1']['concentrations'])[j],
                      two=np.array(r['paths']['2']['concentrations'])[j]) for r in history]
        for e in events:
            for side in ('before','after'):
                scale=scales(np.asarray(e['volumes_'+side]),c['eta']).reshape(3,-1)
                records.append(dict(time=e['time']-history[0]['time'],ids=e['ids_'+side],
                                    one=np.asarray(e['paths']['1'][side])[j]/scale,
                                    two=np.asarray(e['paths']['2'][side])[j]/scale))
        results=[]
        for method in p['methods']:
            state=np.r_[initial*scales(geos[0].v[0],c['eta']),0.,0.,0.]
            initial_ligand=float(state[2*len(geos[0].ids):-3].sum())
            q=c['eta']*geos[0].v[0]; u=(1-c['theta'])*q
            native={}; samples=[]; stats=np.zeros(3,dtype=np.int64)
            budget_error=event_error=birth_error=volume_adjustment=0.
            for epoch,geo in enumerate(geos):
                n=len(geo.ids); rhs,jac=equations(geo,q,u,c)
                amount_atol=np.r_[atol*scales(geo.v.min(0),c['eta']),[atol]*3]
                sol=solve_ivp(rhs,(geo.t[0],geo.t[-1]),state,method=method,jac=jac,
                              rtol=rtol,atol=amount_atol,max_step=p['max_step'],dense_output=True)
                assert sol.success,sol.message
                assert np.isfinite(sol.y).all() and np.all(sol.y[:-3]>0)
                states=sol.sol(geo.t).T
                assert np.isfinite(states).all() and np.all(states[:,:-3]>0)
                stats += (sol.nfev,sol.njev,sol.nlu)
                concentrations=states[:,:3*n]/scales(geo.v,c['eta'])
                for values in (states,sol.y.T):
                    Q=values[:,2*n:3*n].sum(1); production,bulk,uptake=values[:,-3:].T
                    denominator=np.maximum(1.,np.maximum(initial_ligand,np.maximum(abs(production),abs(bulk)+abs(uptake))))
                    budget_error=max(budget_error,float((abs(Q-initial_ligand-production+bulk+uptake)/denominator).max()))
                native[f'times_{epoch}']=geo.t; native[f'ids_{epoch}']=geo.ids
                native[f'amount_states_{epoch}']=states
                for record in records:
                    if record['ids']!=geo.ids: continue
                    ix=int(np.argmin(abs(geo.t-record['time'])))
                    assert abs(geo.t[ix]-record['time'])<1e-9
                    samples.append(dict(time=record['time'],ids=geo.ids,
                                        concentrations=concentrations[ix].reshape(3,n).tolist(),
                                        budget=states[ix,-3:].tolist()))
                state=sol.y[:,-1]
                if epoch<16:
                    T=maps[epoch]; vnew=geos[epoch+1].v[0]
                    assert abs(geo.t[-1]-geos[epoch+1].t[0])<1e-10
                    amounts=state[:3*n].reshape(3,n); new_amounts=amounts@T.T
                    event_error=max(event_error,float((abs(new_amounts.sum(1)-amounts.sum(1))/np.maximum(1.,abs(amounts.sum(1)))).max()))
                    birth_error=max(birth_error,log_error(new_amounts/scales(vnew,c['eta']).reshape(3,-1),
                        (amounts/scales(geo.v[-1],c['eta']).reshape(3,-1))@(T>0).T))
                    volume_adjustment=max(volume_adjustment,float(abs(T@geo.v[-1]/vnew-1).max()))
                    for name,value in (('q',q),('u',u)):
                        np.testing.assert_allclose(value,events[epoch][name+'_before'],rtol=0,atol=1e-13)
                        remapped=T@value
                        np.testing.assert_allclose(remapped,events[epoch][name+'_after'],rtol=0,atol=1e-13)
                        event_error=max(event_error,float(abs(remapped.sum()-value.sum())/max(1.,abs(value.sum()))))
                    q,u=T@q,T@u
                    state=np.r_[new_amounts.ravel(),state[-3:]]
                write(folder/'progress.json',dict(method=method,epoch=epoch+1,epochs=17,
                      seconds=time.monotonic()-begin,updated_utc=now()))
            assert len(samples)==len(records)==193
            file=folder/f'{method}.npz'; np.savez_compressed(file,**native); write(folder/f'{method}.json',samples)
            comparisons={key:max(log_error(s['concentrations'],r[key]) for s in samples for r in records
                                if s['time']==r['time'] and s['ids']==r['ids']) for key in ('one','two')}
            checks=dict(online_reference=comparisons['two']<lim['chemical_log'],budget=budget_error<lim['continuous_budget'],
                        event=event_error<lim['event_budget'],birth=birth_error<lim['birth_log'],
                        volume_adjustment=volume_adjustment<lim['event_volume_adjustment'])
            results.append(dict(method=method,passed=all(checks.values()),checks=checks,online_log=comparisons,
                           budget_error=budget_error,event_error=event_error,birth_log=birth_error,
                           volume_adjustment=volume_adjustment,nfev=int(stats[0]),njev=int(stats[1]),nlu=int(stats[2]),
                           native_file=str(file),native_sha256=sha(file),samples_sha256=sha(folder/f'{method}.json')))
        result=dict(clock=clock,start=start,tolerance=tolerance,results=results,seconds=time.monotonic()-begin,completed_utc=now())
        write(folder/'result.json',result); return result
    except Exception:
        write(folder/'failure.json',dict(failed_utc=now(),traceback=traceback.format_exc())); raise


def native_error(a,b,geometry,eta,b_concentration=False):
    maximum=0.
    with np.load(a) as x,np.load(b) as y,np.load(geometry) as g:
        for epoch in range(17):
            for key in (f'times_{epoch}',f'ids_{epoch}'):
                np.testing.assert_array_equal(x[key],y[key]); np.testing.assert_array_equal(x[key],g[key])
            scale=scales(g[f'volumes_{epoch}'],eta)
            ca=x[f'amount_states_{epoch}'][:,:-3]/scale
            cb=y[f'states_{epoch}'][:,:-3] if b_concentration else y[f'amount_states_{epoch}'][:,:-3]/scale
            maximum=max(maximum,log_error(ca,cb))
    return maximum


def assess():
    p=read(DEST/'protocol.json'); lim=p['limits']; c=p['original_protocol']['chemistry']
    for f,h in p['pinned_sha256'].items(): assert sha(f)==h,f
    cases=[]; refinement=[]; profiles=[]
    x=brentq(lambda z:c['alpha']/(1+(z*z/(c['K']**2*(1+z*z)))**2)-z,1e-12,c['alpha'])
    gs=x/(1+x*x); xm=c['alpha']/(1+(2*c['K'])**-4)
    def labels(values,low,high):
        N,G,_=np.asarray(values)
        return np.where((N>high*xm)&(G<gs),1,np.where((N<low*xm)&(G>gs),-1,0))
    for clock in ('fine','refined'):
        geometry=SOURCE/clock/'native-geometry.npz'
        history=read(SOURCE/clock/'history.json'); events=read(SOURCE/clock/'mechanical-events.json')
        family={ch:e['parent'] for e in events for ch in e['children']}
        mothers=[history[0]['ids'].index(family[ch]) for ch in history[-1]['ids']]
        for j,start in enumerate(('near_uniform','patterned')):
            for tol in p['tolerances']:
                folder=DEST/f'{clock}_{start}_{tol}'; result=read(folder/'result.json')
                for r in result['results']:
                    assert sha(r['native_file'])==r['native_sha256']
                    assert sha(folder/f"{r['method']}.json")==r['samples_sha256']
                    r['concentration_reference_log']={oldtol:native_error(r['native_file'],PRIOR/f'{clock}_{start}_{oldtol}'/'Radau.npz',
                        geometry,c['eta'],True) for oldtol in p['tolerances']}
                    r['checks']['concentration_reference']=max(r['concentration_reference_log'].values())<lim['solver_log']
                    r['passed']=all(r['checks'].values())
                    samples=read(folder/f"{r['method']}.json")
                    first=next(s for s in samples if s['time']==0); last=next(s for s in samples if s['time']==12)
                    assert first['ids']==history[0]['ids'] and last['ids']==history[-1]['ids']
                    online=np.asarray(history[-1]['paths']['2']['concentrations'])[j]
                    outcomes={}
                    for low,high in ((.15,.85),(.2,.8),(.25,.75)):
                        mother=labels(first['concentrations'],low,high)[mothers]; final=labels(last['concentrations'],low,high)
                        outcomes[f'{low:g}/{high:g}']=dict(N_high=int((final==1).sum()),G_high=int((final==-1).sum()),
                              intermediate=int((final==0).sum()),resolved_maternal=int((mother!=0).sum()),
                              retained_resolved=int(((mother!=0)&(mother==final)).sum()),online_labels_equal=bool(np.array_equal(final,labels(online,low,high))))
                    profiles.append(dict(clock=clock,start=start,tolerance=tol,method=r['method'],profiles=outcomes))
                result['solver_log']=native_error(folder/'Radau.npz',folder/'BDF.npz',geometry,c['eta'])
                result['passed']=result['solver_log']<lim['solver_log'] and all(r['passed'] for r in result['results'])
                cases.append(result)
            for method in p['methods']:
                err=native_error(DEST/f'{clock}_{start}_original'/f'{method}.npz',
                                 DEST/f'{clock}_{start}_tighter'/f'{method}.npz',geometry,c['eta'])
                refinement.append(dict(clock=clock,start=start,method=method,max_log=err,passed=err<lim['solver_log']))
    old=read(OLD/'review.json'); previous=read(PRIOR/'assessment.json')
    carried_checks=all(v for r in old['results'] for k,v in r['checks'].items() if k not in ('solvers','native_reference','budget'))
    carried_checks=carried_checks and all(r['passed'] for r in old['source_clock']) and read(SOURCE/'summary.json')['passed'] and read(SOURCE/'preflight.json')['passed']
    stable_radau=all(r['passed'] for r in previous['refinement'] if r['method']=='Radau')
    out=dict(passed=carried_checks and stable_radau and all(r['passed'] for r in cases+refinement),cases=cases,refinement=refinement,
             profiles=profiles,original_nonreference_checks_passed=carried_checks,concentration_radau_refinement_passed=stable_radau,
             historical_failed_audits_preserved=True,independent_histories=[1101],new_histories=0,assessed_utc=now(),
             protocol_sha256=sha(DEST/'protocol.json'),source_sha256=sha(__file__))
    write(DEST/'assessment.json',out); write(REPO/'docs/online_amount_reference_assessment.json',out)
    lines=['# Independent amount-reference assessment','',f"The new reference method **{'passes' if out['passed'] else 'fails'}** all registered combined criteria.",
           'The two prior failed audits remain unchanged. No GPU mechanics was rerun.','',
           '| Clock | Preparation | Tolerance | Amount Radau/BDF | Amount/concentration reference | Online half-step/reference | Ligand budget | Result |',
           '| --- | --- | --- | ---: | ---: | ---: | ---: | --- |']
    for r in cases:
        lines.append(f"| {r['clock']} | {r['start']} | {r['tolerance']} | {r['solver_log']:.6g} | "
                     f"{max(max(a['concentration_reference_log'].values()) for a in r['results']):.6g} | "
                     f"{max(a['online_log']['two'] for a in r['results']):.6g} | "
                     f"{max(a['budget_error'] for a in r['results']):.6g} | {'Pass' if r['passed'] else 'Fail'} |")
    lines += ['',f"Maximum new tolerance-refinement discrepancy: {max(r['max_log'] for r in refinement):.6g} (limit 1e-5).",
              'Solver and amount/concentration agreement use 1e-5; online agreement uses 0.001; ligand accounting uses 1e-8.','',
              'Scope: one reused history, physical time 258–270, geometry feeding a regulatory circuit without feedback to mechanics.',
              'No new identity, physical transport or developmental-history claim follows.','',
              '[Registered method](online_amount_reference.md) · [Complete results](online_amount_reference_assessment.json).','']
    (REPO/'docs/online_amount_reference_assessment.md').write_text('\n'.join(lines))
    write(DEST/'status.json',dict(state='complete_reviewed',passed=out['passed'],assessed_utc=out['assessed_utc']))
    return out


def run():
    p=read(DEST/'protocol.json')
    for f,h in p['pinned_sha256'].items(): assert sha(f)==h,f
    started=time.monotonic(); completed=0
    write(DEST/'status.json',dict(state='running',started_utc=now(),workers=p['workers'],jobs=8))
    jobs=[(clock,start,tol) for clock in ('fine','refined') for start in ('near_uniform','patterned') for tol in p['tolerances']]
    try:
        with ProcessPoolExecutor(p['workers']) as pool:
            futures=[pool.submit(solve_job,job) for job in jobs]
            for future in as_completed(futures):
                r=future.result(); completed+=1
                print(json.dumps(dict(completed=completed,clock=r['clock'],start=r['start'],tolerance=r['tolerance'],seconds=r['seconds'])),flush=True)
                write(DEST/'status.json',dict(state='running',completed=completed,jobs=8,seconds=time.monotonic()-started,updated_utc=now()))
        result=assess(); elapsed=time.monotonic()-started
        write(DEST/'runtime.json',dict(seconds=elapsed,completed_utc=now()))
        print(json.dumps(dict(passed=result['passed'],seconds=elapsed)),flush=True)
    except Exception:
        write(DEST/'failure.json',dict(failed_utc=now(),traceback=traceback.format_exc()))
        write(DEST/'status.json',dict(state='execution_failed',failed_utc=now())); raise


if __name__=='__main__':
    parser=argparse.ArgumentParser(); parser.add_argument('stage',choices=['prepare','run','assess'])
    {'prepare':prepare,'run':run,'assess':assess}[parser.parse_args().stage]()
