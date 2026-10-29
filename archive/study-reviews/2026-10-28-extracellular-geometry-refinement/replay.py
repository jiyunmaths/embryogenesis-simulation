"""Use the registered amount solver on recorded, event-resolved geometry."""
from pathlib import Path
import sys,importlib.util
sys.path.insert(0,str(Path(__file__).resolve().parents[3]))
import argparse,json,time,shutil,multiprocessing
from datetime import datetime,timezone
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
from scipy.integrate import solve_ivp
from embryo.event_compartment_replay import EventCompartmentReplay
from embryo.frozen_assays import digest,write

OLD=Path(__file__).resolve().parents[1]/'2026-10-28-extracellular-geometry-replay/run.py'
spec=importlib.util.spec_from_file_location('registered_amount_replay',OLD)
engine=importlib.util.module_from_spec(spec);spec.loader.exec_module(engine)
read=engine.read;verify=engine.verify;logerr=engine.logerr

def prepare(parent):
    parent=Path(parent);gp=read(parent/'geometry-protocol.json');gs=read(parent/'geometry-summary.json');verify(gp)
    assert gs['passed'] and gs['protocol_sha256']==digest(parent/'geometry-protocol.json')
    root=parent/'chemistry'
    if root.exists():raise FileExistsError(root)
    oldroot=Path(gp['config']['parent']);prior=read(oldroot/'protocol.json');verify(prior)
    old_assessment=read('docs/extracellular_geometry_replay_assessment.json')
    assert digest(OLD.with_name('review.py'))==old_assessment['review_source_sha256']
    c=dict(prior['config']);c.update(root=str(root),dt=gp['config']['dt'],workers=gp['config']['workers'],design=gp['config']['design'])
    sources={};jobs=[];inputs=[parent/'geometry-protocol.json',parent/'geometry-summary.json',oldroot/'protocol.json',oldroot/'summary.json',Path(prior['formation'])]
    for clock in ('fine','refined'):
        rec=gs['results'][clock]
        assert rec['passed'] and rec['full_endpoint_bitwise_equal'] and rec['observer_prefix_passed']
        for f in rec['files'].values():assert digest(f['path'])==f['sha256'];inputs.append(Path(f['path']))
        sources[clock]=dict(rows=str(parent/clock/'history.json'),events=str(parent/clock/'events.json'),sides=str(parent/clock/'event-graphs.json'))
        for start in ('near_uniform','patterned'):
            for arm in ('moving','division_only'):
                jobs.append(dict(key=f'{clock}_{start}_{arm}',clock=clock,start=start,arm=arm,stride=1,refine=arm=='moving'))
            if clock=='refined':
                for stride in (2,4):jobs.append(dict(key=f'{clock}_{start}_moving_s{stride}',clock=clock,start=start,arm='moving',stride=stride,refine=False))
    for start in ('near_uniform','patterned'):inputs.append(oldroot/f'refined_{start}_moving/Radau.npz')
    files=[Path(__file__),OLD,OLD.with_name('review.py'),Path('embryo/compartment_replay.py'),Path('embryo/event_compartment_replay.py'),
        Path('embryo/extracellular_amount.py'),Path('embryo/extracellular.py'),Path('embryo/regulation.py'),Path('embryo/population_assays.py'),
        Path('embryo/frozen_assays.py'),Path('tests/test_event_compartment_replay.py'),Path('tests/test_dense_replay_workflow.py'),Path(c['design']),Path(__file__).with_name('review.py')]
    p=dict(created_utc=datetime.now(timezone.utc).isoformat(),config=c,sources=sources,formation=prior['formation'],jobs=jobs,
        original_replay=str(oldroot),geometry_parent=str(parent),independent_histories=[1101],new_histories=0,
        source_sha256={str(f.resolve()):digest(f) for f in files},input_sha256={str(f.resolve()):digest(f) for f in inputs})
    root.mkdir()
    for f in files:
        dest=root/'source_snapshot'/f.resolve().relative_to(Path.cwd());dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(f,dest)
    write(root/'protocol.json',p);write(root/'status.json',dict(state='prepared',jobs=len(jobs)))
    print('Prepared',len(jobs),'event-resolved CPU jobs',flush=True)

def work(args):
    root,job=args;root=Path(root);p=read(root/'protocol.json');verify(p);c=p['config'];s=p['sources'][job['clock']]
    replay=EventCompartmentReplay(read(s['rows']),read(s['events']),read(s['sides']),c['duration'],job['stride'],job['arm']=='division_only')
    assert replay.volume_adjustment<c['limits']['event_volume_adjustment']
    with np.load(p['formation']) as z:initial=z['Radau'][0 if job['start']=='near_uniform' else -1].copy()
    began=time.monotonic();paths={};records={};folder=root/job['key'];folder.mkdir()
    for method,dt in [('Radau',None),('BDF',None)]+([('Radau',dt) for dt in c['dt']] if job['refine'] else []):
        name=method if dt is None else f'dt_{dt:g}'
        out=engine.solve(replay,initial,c,method,dt);file=folder/(name+'.npz');np.savez_compressed(file,**out)
        paths[name]=out;records[name]=dict(path=str(file),sha256=digest(file))
    reference=paths['Radau'];error=logerr(reference['leaf'],paths['BDF']['leaf'])
    refinement=[dict(dt=dt,max_log=logerr(reference['leaf'],paths[f'dt_{dt:g}']['leaf'])) for dt in c['dt']] if job['refine'] else []
    frozen_error=None
    if job['arm']=='division_only':
        m=replay.model(0,replay.initial_ids,c,c['length_squared']);a=m.amounts(initial)
        sol=solve_ivp(lambda t,a:m.rhs(a),(0,c['duration']),a,method='Radau',jac=lambda t,a:m.jacobian(a),rtol=c['rtol'],atol=c['atol'],t_eval=reference['common_times'])
        assert sol.success
        _,C=replay.maps(replay.initial_ids);expected=(sol.y.T/m.scale).reshape(-1,3,m.n)@C
        frozen_error=logerr(reference['common_leaf'],expected)
        file=folder/'frozen16.npz';np.savez_compressed(file,times=sol.t,amounts=sol.y.T,expected_leaf=expected)
        records['frozen16']=dict(path=str(file),sha256=digest(file))
    budget=max(float(x['event_budget']) for x in paths.values());lim=c['limits']
    passed=error<lim['solver_log'] and budget<lim['event_budget']
    if refinement:passed &= refinement[-1]['max_log']<lim['finest_log']
    if frozen_error is not None:passed &= frozen_error<lim['frozen_log']
    rec=dict(job=job,passed=bool(passed),solver_log=error,event_budget=budget,volume_adjustment=replay.volume_adjustment,
        refinement=refinement,frozen_log=frozen_error,files=records,seconds=time.monotonic()-began)
    write(folder/'result.json',rec);return rec

def comparisons(root,p):
    checks=[];diagnostics=[]
    def values(key):return np.load(root/key/'Radau.npz')['common_leaf']
    for start in ('near_uniform','patterned'):
        for arm in ('moving','division_only'):
            err=logerr(values(f'fine_{start}_{arm}'),values(f'refined_{start}_{arm}'))
            checks.append(dict(kind='source_clock',start=start,arm=arm,max_log=err,passed=err<p['config']['limits']['source_clock_log']))
        dense=values(f'refined_{start}_moving');middle=values(f'refined_{start}_moving_s2');coarse=values(f'refined_{start}_moving_s4')
        err=logerr(dense,middle);checks.append(dict(kind='snapshot_0075_015',start=start,max_log=err,passed=err<p['config']['limits']['snapshot_log']))
        old=np.load(Path(p['original_replay'])/f'refined_{start}_moving/Radau.npz')['common_leaf']
        fixed=values(f'refined_{start}_division_only')
        diagnostics.append(dict(start=start,snapshot_015_03=logerr(middle,coarse),event_graph_effect_at_03=logerr(coarse,old),
            moving_vs_division_only=logerr(dense,fixed),final_moving_vs_division_only=logerr(dense[-1],fixed[-1])))
    return checks,diagnostics

def run(parent):
    root=Path(parent)/'chemistry';p=read(root/'protocol.json');verify(p)
    assert read(root/'status.json')['state']=='prepared'
    results=[];began=time.monotonic()
    try:
        with ProcessPoolExecutor(p['config']['workers'],mp_context=multiprocessing.get_context('spawn')) as pool:
            futures=[pool.submit(work,(str(root),j)) for j in p['jobs']]
            for f in as_completed(futures):
                rec=f.result();results.append(rec);write(root/'status.json',dict(state='running',complete=len(results),total=len(p['jobs']),last=rec['job']['key'],seconds=time.monotonic()-began))
                print(rec['job']['key'],rec['passed'],'finest',rec['refinement'][-1:] or rec['frozen_log'],flush=True)
        checks,diagnostics=comparisons(root,p);verify(p)
        s=dict(results=results,comparisons=checks,diagnostics=diagnostics,passed=all(r['passed'] for r in results+checks),seconds=time.monotonic()-began,protocol_sha256=digest(root/'protocol.json'))
        write(root/'summary.json',s);write(root/'status.json',dict(state='completed_pending_review',passed=s['passed'],seconds=s['seconds']))
    except BaseException as e:
        write(root/'status.json',dict(state='stopped',error=repr(e)));raise

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run']);parser.add_argument('--root',default=read('docs/extracellular_geometry_refinement_config.json')['root'])
    args=parser.parse_args()
    if args.action=='prepare':prepare(args.root)
    else:run(args.root)
