"""Registered bounded replay; reusable dynamics live in embryo modules."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]))
import argparse,json,time,shutil,multiprocessing
from datetime import datetime,timezone
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
from scipy.integrate import solve_ivp
from embryo.compartment_replay import CompartmentReplay
from embryo.frozen_assays import digest,write


def read(path):return json.loads(Path(path).read_text())
def logerr(a,b):
    assert np.all(a>0) and np.all(b>0)
    return float(np.max(abs(np.log(a/b))))
def verify(p):
    for group in ('source_sha256','input_sha256'):
        for f,h in p[group].items():
            if digest(f)!=h:raise ValueError('Changed pinned file: '+f)


def prepare(config):
    c=read(config);root=Path(c['root'])
    if root.exists():raise FileExistsError(root)
    geometry=Path(c['geometry_root']);chemistry=Path(c['chemistry_root'])
    ga=read('docs/inheritance_pilot_assessment.json')
    aa=read('docs/extracellular_amount_assessment.json')
    ca=read('docs/extracellular_regulation_assessment.json')
    assert ga['accepted_bounded_inheritance_pilot'] and aa['scoped_numerical_acceptance'] and ca['partial_scoped_acceptance']
    assert digest(ga['saved_data_audit'])==ga['audit_sha256']
    assert digest(aa['review_path'])==aa['review_sha256']
    assert digest(chemistry/'protocol.json')==ca['protocol_sha256']
    assert digest(chemistry/'summary.json')==ca['summary_sha256']
    assert digest(ca['review_path'])==ca['review_sha256']
    cp=read(chemistry/'protocol.json')
    c['length_squared']=cp['config']['length_squared_by_mode']['extended']
    formation=chemistry/'h1101_extended_fast/formation_fine.npz'
    family=read(formation.parent/'result.json');assert family['formation_gate']['passed'] and family['stages']['mature']['eligible']
    jobs=[];inputs=[geometry/'protocol.json',geometry/'summary.json',Path(ga['saved_data_audit']),Path(aa['review_path']),
        chemistry/'protocol.json',chemistry/'summary.json',Path(ca['review_path']),formation,formation.parent/'result.json',
        Path('docs/inheritance_pilot_assessment.json'),Path('docs/extracellular_amount_assessment.json'),Path('docs/extracellular_regulation_assessment.json')]
    sources={}
    for clock in ('fine','refined'):
        folder=geometry/f'h1101_zero_noise_{clock}'
        sources[clock]=dict(rows=str(folder/'history.json'),events=str(folder/'events.json'))
        inputs.extend([folder/'history.json',folder/'events.json',folder/'short-result.json',folder/'result.json'])
        assert read(folder/'short-result.json')['passed'] and read(folder/'result.json')['passed']
        replay=CompartmentReplay(read(folder/'history.json'),read(folder/'events.json'),c['duration'])
        assert replay.volume_adjustment<c['limits']['event_volume_adjustment']
        with np.load(formation) as z:assert list(z['ids'])==replay.initial_ids
        for start in ('near_uniform','patterned'):
            for arm in ('moving','division_only'):
                jobs.append(dict(key=f'{clock}_{start}_{arm}',clock=clock,start=start,arm=arm,stride=1,refine=True))
            if clock=='refined':jobs.append(dict(key=f'{clock}_{start}_moving_sparse',clock=clock,start=start,arm='moving',stride=2,refine=False))
    files=[Path(__file__),Path('embryo/compartment_replay.py'),Path('embryo/extracellular_amount.py'),Path('embryo/extracellular.py'),
        Path('embryo/regulation.py'),Path('embryo/population_assays.py'),Path('embryo/frozen_assays.py'),Path('tests/test_compartment_replay.py'),Path(c['design']),Path(config)]
    p=dict(created_utc=datetime.now(timezone.utc).isoformat(),config=c,sources=sources,formation=str(formation),jobs=jobs,
           independent_histories=[1101],new_histories=0,source_sha256={str(f.resolve()):digest(f) for f in files},
           input_sha256={str(f.resolve()):digest(f) for f in inputs})
    root.mkdir(parents=True)
    for f in files:
        dest=root/'source_snapshot'/f.resolve().relative_to(Path.cwd());dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(f,dest)
    write(root/'protocol.json',p);write(root/'status.json',dict(state='prepared',jobs=len(jobs),protocol_sha256=digest(root/'protocol.json')))
    print('Prepared',len(jobs),'bounded CPU replay jobs',flush=True)


def solve(replay,initial,c,method,dt=None):
    ell=c['length_squared'];ids=replay.initial_ids.copy();m=replay.model(0,ids,c,ell);state=m.amounts(initial)
    common=np.linspace(0,c['duration'],int(round(c['duration']/c['interval']))+1)
    times=[];leaves=[];out={};budget=0.;events=[]
    for k,(lo,hi) in enumerate(zip(replay.knots[:-1],replay.knots[1:])):
        samples=np.r_[lo,common[(common>lo+1e-9)&(common<hi-1e-9)],hi]
        pieces=[lo,hi] if dt is None else np.unique(np.r_[lo,samples,lo+np.arange(1,int(np.ceil((hi-lo)/dt)))*dt,hi])
        pieces=[x for x in pieces if lo-1e-10<=x<=hi+1e-10]
        samples_native=[];cursor=0
        out[f'start_{k}']=state.copy()
        for left,right in zip(pieces[:-1],pieces[1:]):
            if right-left<1e-12:continue
            snapshot=replay.model((left+right)/2,ids,c,ell) if dt is not None else None
            def rhs(t,a):return (snapshot or replay.model(t,ids,c,ell)).rhs(a)
            def jac(t,a):return (snapshot or replay.model(t,ids,c,ell)).jacobian(a)
            sol=solve_ivp(rhs,(left,right),state,method=method,jac=jac,rtol=c['rtol'],atol=c['atol'],dense_output=True)
            if not sol.success:raise RuntimeError(sol.message)
            while cursor<len(samples) and samples[cursor]<=right+1e-10:
                samples_native.append(sol.sol(samples[cursor]));cursor+=1
            state=sol.y[:,-1]
        assert cursor==len(samples)
        for t,a in zip(samples,samples_native):
            if not np.isfinite(a).all() or np.any(a<=0):raise FloatingPointError('Nonpositive replay')
            times.append(t);leaves.append(replay.leaf_concentrations(a,t,ids,c,ell))
        out[f'end_{k}']=state.copy();out[f'ids_{k}']=np.array(ids)
        event=next((e for e in replay.events if abs(e['time']-replay.origin-hi)<1e-9),None)
        if event is not None:
            T=replay.event_transfer(event);before=replay.model(hi,ids,c,ell);after=replay.model(hi,event['ids_after'],c,ell)
            new=replay.split(state,event)
            pairs=[(state.reshape(3,-1).sum(1),new.reshape(3,-1).sum(1))]
            pairs.extend((getattr(before,key).sum(),getattr(after,key).sum()) for key in ('volumes','capacities','secretion','uptake'))
            err=max(float(np.max(abs(b-a)/np.maximum(1.,abs(a)))) for a,b in pairs);budget=max(budget,err)
            j=len(events);out[f'event_before_{j}']=state;out[f'event_after_{j}']=new;out[f'event_map_{j}']=T
            events.append(dict(time=hi,error=err));state=new;ids=event['ids_after']
    times=np.array(times);leaves=np.array(leaves)
    # Use right-hand states at common times; subdivision events are also saved separately.
    index=[np.flatnonzero(abs(times-t)<1e-9)[-1] for t in common]
    out.update(times=times,leaf=leaves,common_times=common,common_leaf=leaves[index],knots=replay.knots,
               event_budget=np.array(budget),volume_adjustment=np.array(replay.volume_adjustment))
    return out


def work(args):
    root,job=args;root=Path(root);p=read(root/'protocol.json');verify(p);c=p['config'];s=p['sources'][job['clock']]
    replay=CompartmentReplay(read(s['rows']),read(s['events']),c['duration'],job['stride'],job['arm']=='division_only')
    z=np.load(p['formation']);initial=z['Radau'][0 if job['start']=='near_uniform' else -1].copy()
    began=time.monotonic();paths={};records={};folder=root/job['key'];folder.mkdir()
    runs=[('Radau',None),('BDF',None)]+([('Radau',dt) for dt in c['dt']] if job['refine'] else [])
    for method,dt in runs:
        name=method if dt is None else f'dt_{dt:g}'
        out=solve(replay,initial,c,method,dt);path=folder/(name+'.npz');np.savez_compressed(path,**out)
        paths[name]=out;records[name]=dict(path=str(path),sha256=digest(path))
    reference=paths['Radau'];error=logerr(reference['leaf'],paths['BDF']['leaf'])
    refinement=[dict(dt=dt,max_log=logerr(reference['leaf'],paths[f'dt_{dt:g}']['leaf'])) for dt in c['dt']] if job['refine'] else []
    frozen_error=None
    if job['arm']=='division_only':
        m=replay.model(0,replay.initial_ids,c,c['length_squared']);a=m.amounts(initial)
        sol=solve_ivp(lambda t,a:m.rhs(a),(0,c['duration']),a,method='Radau',jac=lambda t,a:m.jacobian(a),
                      rtol=c['rtol'],atol=c['atol'],t_eval=reference['common_times'])
        assert sol.success
        _,C=replay.maps(replay.initial_ids);native=(sol.y.T/m.scale).reshape(-1,3,m.n);expected=native@C
        frozen_error=logerr(reference['common_leaf'],expected)
        np.savez_compressed(folder/'frozen16.npz',times=sol.t,amounts=sol.y.T,expected_leaf=expected)
        records['frozen16']=dict(path=str(folder/'frozen16.npz'),sha256=digest(folder/'frozen16.npz'))
    maxbudget=max(float(x['event_budget']) for x in paths.values())
    limits=c['limits'];passed=error<limits['solver_log'] and maxbudget<limits['event_budget'] and replay.volume_adjustment<limits['event_volume_adjustment']
    if refinement:passed &= refinement[-1]['max_log']<limits['finest_log']
    if frozen_error is not None:passed &= frozen_error<limits['frozen_log']
    result=dict(job=job,passed=bool(passed),solver_log=error,event_budget=maxbudget,volume_adjustment=replay.volume_adjustment,
                refinement=refinement,frozen_log=frozen_error,files=records,seconds=time.monotonic()-began)
    write(folder/'result.json',result);return result


def run(root):
    root=Path(root);p=read(root/'protocol.json');verify(p)
    assert read(root/'status.json')['state']=='prepared'
    began=time.monotonic();results=[]
    write(root/'status.json',dict(state='running',complete=0,total=len(p['jobs'])))
    try:
        with ProcessPoolExecutor(p['config']['workers'],mp_context=multiprocessing.get_context('spawn')) as pool:
            futures=[pool.submit(work,(str(root),j)) for j in p['jobs']]
            for f in as_completed(futures):
                r=f.result();results.append(r)
                write(root/'status.json',dict(state='running',complete=len(results),total=len(p['jobs']),seconds=time.monotonic()-began,last=r['job']['key']))
                print(r['job']['key'],r['passed'],'solver',r['solver_log'],'refinement',[x['max_log'] for x in r['refinement']],flush=True)
        checks=[]
        for start in ('near_uniform','patterned'):
            for arm in ('moving','division_only'):
                a=np.load(root/f'fine_{start}_{arm}/Radau.npz');b=np.load(root/f'refined_{start}_{arm}/Radau.npz')
                err=logerr(a['common_leaf'],b['common_leaf']);checks.append(dict(kind='source_clock',start=start,arm=arm,max_log=err,passed=err<p['config']['limits']['source_clock_log']))
            a=np.load(root/f'refined_{start}_moving/Radau.npz');b=np.load(root/f'refined_{start}_moving_sparse/Radau.npz')
            err=logerr(a['common_leaf'],b['common_leaf']);checks.append(dict(kind='snapshot',start=start,max_log=err,passed=err<p['config']['limits']['snapshot_log']))
        verify(p);summary=dict(results=results,comparisons=checks,passed=all(r['passed'] for r in results+checks),seconds=time.monotonic()-began,protocol_sha256=digest(root/'protocol.json'))
        write(root/'summary.json',summary);write(root/'status.json',dict(state='completed_pending_review',passed=summary['passed'],seconds=summary['seconds']))
        print(json.dumps(dict(passed=summary['passed'],seconds=summary['seconds'],comparisons=checks),indent=2))
    except BaseException as e:
        write(root/'status.json',dict(state='stopped',error=repr(e)));raise


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run']);parser.add_argument('--config',default='docs/extracellular_geometry_replay_config.json');parser.add_argument('--root')
    args=parser.parse_args()
    if args.action=='prepare':prepare(args.config)
    else:run(args.root or read(args.config)['root'])
