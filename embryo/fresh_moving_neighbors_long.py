"""Registered 72-unit moving/frozen withdrawal experiment on matched fine starts."""
import argparse
import fcntl
import math
import os
from pathlib import Path
import time
import numpy as np
import torch
from scipy.integrate import solve_ivp
from . import fresh_moving_neighbors as q
from .development_gpu import library
from .qualify_development_gpu import read,write,pin,digest,verify,exact,row
from .fresh_zygote_mature_clock_fix import elapsed_steps
from .fresh_zygote_mature_qualification import invariant
from .qualify_repeated_development import path_quality,spectrum,homologous_errors
from .attribute_persistence import rhs
from .fresh_finite_neighbors import target_transport
from .fresh_withdrawal_map import scale_at

ROOT=Path('output/studies/fresh-moving-neighbors-long')
DURATION=72.
INTERVAL=.15
LEVELS=(('fine',.001875),('refined',.0009375))


def classify(times,low,high,cell):
    """Finite late-window target separation, not equilibrium or identity."""
    times=np.asarray(times)
    if low.shape!=high.shape or low.shape!=(len(times),2,16) or np.any(low<=0) or np.any(high<=0):
        raise ValueError('Positive matched chemistry required')
    if not np.isfinite(low).all() or not np.isfinite(high).all():raise ValueError('Nonfinite chemistry')
    if len(times)!=481 or not np.allclose(times,np.arange(481)*INTERVAL,rtol=0,atol=1e-10):
        raise ValueError('Complete registered observation window required')
    separation=np.sqrt(np.mean(np.log(low[:,:,cell]/high[:,:,cell])**2,axis=1))
    late=separation[times>=48.-1e-10]
    label=('sustained-late-separation' if float(late.min())>.1 else
           'late-target-convergence' if float(late.max())<=.001 else 'unresolved')
    return dict(classification=label,late_min=float(late.min()),late_max=float(late.max()),
                endpoint=float(separation[-1]),separation=separation.tolist())


def frozen_solve(initial,delta,cell,duration,sf,times,method):
    """Carry each solver's own state across the exact ramp endpoint."""
    times=np.asarray(times);initial=np.asarray(initial)
    if times[0]!=0 or np.any(np.diff(times)<=0):raise ValueError('Increasing times beginning at zero required')
    cuts=sorted(set([0.,float(times[-1])]+([duration] if 0<duration<times[-1] else [])))
    result=np.empty((len(times),*initial.shape));result[0]=initial;state=initial.copy()
    def fun(t,y):return rhs(target_transport(delta,cell,scale_at(t,duration,sf)),2.,.02,.55)(t,y)
    for lo,hi in zip(cuts[:-1],cuts[1:]):
        selected=np.flatnonzero((times>lo)&(times<=hi))
        evaluations=np.unique(np.r_[lo,times[selected],hi])
        sol=solve_ivp(fun,(lo,hi),state.ravel(),method=method,t_eval=evaluations,rtol=1e-12,atol=1e-14)
        if not sol.success or not np.isfinite(sol.y).all() or np.any(sol.y<=0):raise FloatingPointError('Frozen solver failure')
        result[selected]=sol.y[:,np.searchsorted(evaluations,times[selected])].T.reshape(len(selected),*initial.shape)
        state=sol.y[:,-1].reshape(initial.shape)
    return result


def prepare(root):
    if root.exists():raise FileExistsError(root)
    acceptance_files=[Path('docs/fresh_moving_neighbors_qualification_assessment.json'),Path('docs/fresh_moving_neighbors_refinement_assessment.json')]
    qa,ra=map(read,acceptance_files)
    if not qa['scoped_six_unit_qualification_accepted'] or not ra['scoped_refinement_accepted']:raise ValueError('Missing acceptance')
    inputs=[*acceptance_files,Path('docs/fresh_moving_neighbors_long.md')]
    for a,parent in [(qa,q.ROOT),(ra,Path('output/studies/fresh-moving-neighbors-refinement'))]:
        if digest(a['review_path'])!=a['review_sha256'] or digest(parent/'protocol.json')!=a['protocol_sha256']:raise ValueError('Acceptance hash drift')
        verify(read(parent/'protocol.json'))
        inputs.extend([Path(a['review_path']),parent/'protocol.json'])
    parent=read(q.ROOT/'protocol.json');review=read(qa['review_path']);jobs=[]
    for j in parent['jobs']:
        if j['level']!='fine':continue
        source=q.ROOT/j['key']/'prepared.npz'
        if digest(source)!=review['original_files_sha256'][str(source.resolve())]:raise ValueError('Prepared source changed')
        inputs.append(source)
        for level,dt in LEVELS:
            key=f"h{j['seed']}_{j['schedule']}_{j['start_branch']}_{level}"
            jobs.append(dict(j,key=key,level=level,dt=dt,prepared_source=str(source.resolve())))
    jobs.sort(key=lambda j:(j['seed'],j['schedule'],j['start_branch'],j['dt']*-1))
    p={k:parent[k] for k in ['physical_limits','prefix_limits','gpu_uuid','runtime_binary_sha256','prefix_steps']}
    p.update(jobs=jobs,duration=DURATION,interval=INTERVAL,restart_elapsed=[12.,36.],restart_steps=8,
       homologous_limits=dict(parent['homologous_limits'],chemical_log_max=.005),
       late_window=[48.,72.],separation_threshold=.1,convergence_threshold=.001,
       input_sha256=pin(inputs),source_sha256=pin([*Path('embryo').glob('*.py'),Path('tests/test_fresh_moving_neighbors_long.py')]),
       independent_histories=3,paired_initial_state='identical qualified fine prepared checkpoint for each clock')
    root.mkdir(parents=True);write(root/'protocol.json',p)
    write(root/'status.json',dict(state='prepared',protocol_sha256=digest(root/'protocol.json')))


def start(j):
    sim=q.WithdrawalGpu.restore(j['prepared_source']);c=sim.config
    if sim.time!=258. or c.dt!=.001875 or sim.host.divisions or len(sim.ids)!=16:raise ValueError('Wrong prepared state')
    if sim.withdrawal!=dict(cell_id=j['cell_id'],origin=258.,duration=j['duration'],final_scale=j['final_scale']):raise ValueError('Schedule drift')
    np.testing.assert_array_equal(torch.stack((sim.activator,sim.inhibitor)).cpu().numpy(),j['initial'])
    c.dt=j['dt'];c.steps=elapsed_steps(258.+DURATION,c.dt);c.save_every=elapsed_steps(INTERVAL,c.dt)
    sim.step_number=elapsed_steps(sim.time,c.dt);sim.host.step_number=sim.step_number;c.validate()
    return sim


def run_path(root,j,p):
    folder=root/j['key'];folder.mkdir();began=time.monotonic();sim=start(j);clone=None
    try:
        # Same independent full-state reference as the qualified adapter.
        q.prefix(folder,j,p,sim)
        del sim;torch.cuda.empty_cache();sim=q.WithdrawalGpu.restore(folder/'prepared.npz')
        unchanged=invariant(sim);target=sim.target.clone();initial_step=sim.step_number
        raw_delta=q.DevelopmentGpu.matrices(sim)[1].cpu().numpy()
        cell=list(sim.ids).index(j['cell_id']);states=[];history=[];crossing=[];restarts=[]
        maxima=dict(max_volume_error=0.,min_radius=1e100,max_clipping=0.,dilution_amount_error=0.)
        max_conservation=0.;n=elapsed_steps(DURATION,sim.config.dt);obs=elapsed_steps(INTERVAL,sim.config.dt)
        restart_steps={elapsed_steps(t,sim.config.dt):t for t in p['restart_elapsed']}
        corner=int(math.floor(j['duration']/sim.config.dt)) if j['duration'] else -2
        for k in range(n+1):
            if sim.time!=(initial_step+k)*sim.config.dt:raise ValueError('Physical clock drift')
            audit=sim.audit()
            for name,v in maxima.items():maxima[name]=(min if name=='min_radius' else max)(v,audit[name])
            if not path_quality(maxima,p['physical_limits']):raise FloatingPointError('Physical gate failed')
            u=torch.stack((sim.activator,sim.inhibitor))
            if not bool(torch.isfinite(u).all() & (u>0).all()):raise FloatingPointError('Chemical positivity')
            if sim.host.divisions or len(sim.ids)!=16 or not torch.equal(target,sim.target):raise ValueError('Cell/target change')
            if k in [corner,corner+1]:
                elapsed=sim.time-258.;s=scale_at(elapsed,j['duration'],j['final_scale'])
                crossing.append(dict(elapsed=elapsed,step=sim.step_number,scale=s,chemistry=u.cpu().numpy().tolist()))
                write(folder/'ramp-crossing.json',crossing)
            if k%obs==0:
                h=row(sim,True);h.update(elapsed=k*sim.config.dt,parents=sim.host.parents.tolist())
                h['spectrum']=spectrum(h['volumes'],h['delta']).tolist()
                if h['boundary_occupancy']>=p['physical_limits']['boundary_max'] or any(x!=1 for x in h['nondividing_components']):raise FloatingPointError('Boundary/connectivity')
                if invariant(sim)!=unchanged:raise ValueError('Lineage or RNG drift')
                d=np.asarray(h['delta']);v=np.asarray(h['volumes']);res=float(abs(v@d).max());max_conservation=max(max_conservation,res)
                if res>1e-10 or abs(d.sum(1)).max()>1e-10:raise FloatingPointError('Transport conservation')
                history.append(h);states.append(u.cpu().numpy())
                write(folder/'history.json',history)
                write(folder/'progress.json',dict(elapsed=k*sim.config.dt,horizon=DURATION,seconds=time.monotonic()-began,audit=maxima))
            if k in restart_steps:
                if clone is not None:raise ValueError('Overlapping replays')
                elapsed=restart_steps[k];cp=folder/f'restart-e{int(elapsed)}.npz';sim.checkpoint(cp)
                clone=q.WithdrawalGpu.restore(cp);exact(sim,clone);left=p['restart_steps']
            if k==n:break
            sim.step()
            if clone is not None:
                clone.step();exact(sim,clone)
                if sim.withdrawal!=clone.withdrawal:raise ValueError('Restart schedule drift')
                left-=1
                if left==0:restarts.append(elapsed);clone=None
        if restarts!=p['restart_elapsed'] or len(history)!=481:raise ValueError('Incomplete history/restarts')
        if j['duration'] and (len(crossing)!=2 or not crossing[0]['elapsed']<=j['duration']<crossing[1]['elapsed'] or abs(crossing[1]['scale']-j['final_scale'])>1e-14):raise ValueError('Ramp endpoint bracket failed')
        times=np.array([h['elapsed'] for h in history]);initial=np.asarray(j['initial'])
        controls=[frozen_solve(initial,raw_delta,cell,j['duration'],j['final_scale'],times,method) for method in ['DOP853','Radau']]
        error=float(abs(np.log(controls[0]/controls[1])).max())
        if error>1e-5:raise FloatingPointError('Frozen solver disagreement')
        np.savez_compressed(folder/'chemistry.npz',times=times,moving=states,frozen=controls[0])
        sim.checkpoint(folder/'final.npz')
        result=dict(passed=True,job=j,seconds=time.monotonic()-began,audit=maxima,conservative_residual=max_conservation,
           exact_restart_elapsed=restarts,ramp_crossing=crossing,frozen_solver_log_error=error,final_time=sim.time,
           protocol_sha256=digest(root/'protocol.json'),evidence_sha256=pin([*folder.glob('*.npz'),folder/'history.json',folder/'prefix.json']))
        write(folder/'result.json',result);return result
    except Exception as e:
        sim.checkpoint(folder/'failure.npz');write(folder/'failure.json',dict(error=repr(e),time=sim.time,seconds=time.monotonic()-began));raise
    finally:
        del sim,clone;torch.cuda.empty_cache()


def compare_pair(root,jobs,p):
    a,b=[read(root/j['key']/'history.json') for j in jobs]
    if len(a)!=481 or len(b)!=481 or any(abs(x['time']-y['time'])>1e-10 for x,y in zip(a,b)):raise ValueError('Unmatched observation times')
    errors,missing=homologous_errors(a,b)
    failed={k:v for k,v in errors.items() if v>p['homologous_limits'][k]}
    result=dict(cases=[j['key'] for j in jobs],errors=errors,missing=missing,failed=failed)
    write(root/(jobs[0]['key']+'-comparison.json'),result)
    if failed or missing:raise FloatingPointError('Full-horizon timestep gate failed')
    return result


def assess_states(root,p):
    reports=[]
    for seed in [1101,1102,1103]:
        for schedule in ['intact','abrupt','ramp10']:
            available=[]
            for level,_ in LEVELS:
                names=[f'h{seed}_{schedule}_{branch}_{level}' for branch in ['low','high']]
                if not all((root/name/'result.json').exists() for name in names):break
                j=next(j for j in p['jobs'] if j['key']==names[0]);h=read(root/names[0]/'history.json');cell=h[0]['ids'].index(j['cell_id'])
                with np.load(root/names[0]/'chemistry.npz') as a,np.load(root/names[1]/'chemistry.npz') as b:
                    available.append(dict(level=level,moving=classify(a['times'],a['moving'],b['moving'],cell),frozen=classify(a['times'],a['frozen'],b['frozen'],cell)))
            if len(available)==2:
                agree=all(available[0][arm]['classification']==available[1][arm]['classification'] for arm in ['moving','frozen'])
                reports.append(dict(history=seed,schedule=schedule,time_classifications_agree=agree,levels=available))
                if not agree:
                    write(root/'state-comparisons.json',reports);raise FloatingPointError('Outcome changes with timestep')
    write(root/'state-comparisons.json',reports);return reports


def run(root):
    p=read(root/'protocol.json');s=read(root/'status.json')
    if s['state']!='prepared' or s['protocol_sha256']!=digest(root/'protocol.json'):raise ValueError('Not a fresh launch')
    verify(p)
    if os.environ.get('CUDA_VISIBLE_DEVICES')!=p['gpu_uuid']:raise ValueError('Wrong GPU')
    torch.set_num_threads(1)
    if digest(library().binary_path)!=p['runtime_binary_sha256']:raise ValueError('CUDA binary drift')
    began=time.monotonic();done=0;pairs=[]
    with (root/'run.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        try:
            for i in range(0,len(p['jobs']),2):
                jobs=p['jobs'][i:i+2]
                for j in jobs:
                    write(root/'status.json',dict(state='running',completed=done,total=36,current=j['key'],seconds=time.monotonic()-began))
                    run_path(root,j,p);done+=1
                pairs.append(compare_pair(root,jobs,p));write(root/'pairs.json',pairs);assess_states(root,p)
            verify(p);outcomes=assess_states(root,p)
            if len(outcomes)!=9:raise ValueError('Incomplete outcome comparisons')
            write(root/'status.json',dict(state='completed_pending_review',completed=done,seconds=time.monotonic()-began))
        except Exception as e:
            write(root/'status.json',dict(state='stopped',completed=done,error=repr(e),seconds=time.monotonic()-began));raise


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run']);parser.add_argument('--root',type=Path,default=ROOT)
    a=parser.parse_args();globals()[a.action](a.root)
