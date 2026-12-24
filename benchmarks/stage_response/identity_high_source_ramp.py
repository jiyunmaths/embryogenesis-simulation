"""Run the registered higher-source ligand-inclusive mode-ramp assay."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import json
import os
from pathlib import Path
import platform
import resource
import sys
import time

import numpy as np
import scipy
from scipy.integrate import solve_ivp
from scipy.optimize import linear_sum_assignment

from embryo import identity_mode_ramp as M
from embryo.reporting import write_json

ROOT = Path(__file__).resolve().parents[2]
PROTOCOL = ROOT/'docs/identity_high_source_ramp_protocol.json'
PARENT = ROOT/'docs/fresh_identity_protocol.json'
SOURCES = (Path(__file__).resolve(), ROOT/'embryo/identity_mode_ramp.py',
           ROOT/'embryo/network_formation.py', ROOT/'embryo/spatial_ligand.py',
           ROOT/'embryo/tristable.py', ROOT/'tests/test_identity_mode_ramp.py',
           ROOT/'tests/test_identity_mode_ramp_runner.py', ROOT/'tests/test_identity_high_source_ramp.py', ROOT/'embryo/reporting.py', ROOT/'benchmarks/stage_response/identity_high_source_analysis.py', ROOT/'docs/identity_state_map_assessment.md', PROTOCOL, PARENT)
N = 16
# Full ligand dynamics are unchanged; override only the externally imposed source.
# Save the original callables before binding wrappers, avoiding recursive calls.
_BASE_SOURCE = M.source
_BASE_INTEGRAL = M.source_integral
PEAK_SOURCE = 0.008

def high_source(t, enabled):
    return _BASE_SOURCE(t, enabled, peak=PEAK_SOURCE)

def high_source_integral(t, enabled):
    return _BASE_INTEGRAL(t, enabled, peak=PEAK_SOURCE)

def install_high_source():
    # Also installed in every worker; does not depend on the start method.
    M.source = high_source
    M.source_integral = high_source_integral

def worker_source_probe():
    return M.source(100., True)

TIMES = np.arange(0., 401., 2.)
BREAKS = (0., 100., 200., 300., 400.)
PROFILES = ('uniform', 'common', 'alternating_plus', 'alternating_minus', 'long_plus', 'long_minus')


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(1 << 20), b''): h.update(block)
    return h.hexdigest()


def pins(): return {str(p): sha(p) for p in SOURCES}


def write(path, data):
    if Path(path).exists():
        raise FileExistsError(path)
    write_json(path, data, sort_keys=True)


def solve_segments(fun, jac, y0, method, t_end=400., rtol=1e-10, atol=1e-12):
    """Explicitly stop at source kinks and retain every accepted state."""
    times, states, samples, nfev = [], [], [], 0
    current = np.asarray(y0, float).copy()
    grid = TIMES[TIMES <= t_end]
    boundaries = [x for x in BREAKS if x <= t_end]
    if boundaries[-1] != t_end: boundaries.append(float(t_end))
    for a,b in zip(boundaries[:-1], boundaries[1:]):
        solution=solve_ivp(fun, (a,b), current, method=method, jac=jac, rtol=rtol,
                           atol=atol, max_step=1., dense_output=True)
        if not solution.success or solution.t[-1] != b:
            raise RuntimeError(f'{method} integration failed at {solution.t[-1]}: {solution.message}')
        if not np.isfinite(solution.y).all(): raise FloatingPointError('nonfinite solver state')
        select=(grid>=a if a==0 else grid>a)&(grid<=b)
        samples.append(solution.sol(grid[select]).T)
        times.extend(solution.t if a == 0 else solution.t[1:])
        states.extend(solution.y.T if a == 0 else solution.y.T[1:])
        current=solution.y[:,-1].copy();nfev+=solution.nfev
    return dict(times=grid, state=np.vstack(samples), internal_times=np.array(times),
                internal_state=np.asarray(states), nfev=nfev)


def max_budget(states,times,context,initial_total):
    signal = states[:,4*N] * N if context=='shared' else np.sum(states[:,4*N:5*N],axis=1)
    prod,loss=states[:,-2],states[:,-1]
    return signal,prod,loss


def case_job(task, parent, output):
    context, arm, name, solver=task
    model,g=M.make_model(parent,context,N)
    y0=M.initial(parent,context,name)
    fun,jac=M.functions(model,g,context,arm=='ramp',N)
    started=time.monotonic()
    result=solve_segments(fun,jac,y0,solver)
    t,y=result['times'],result['state']
    fields=y[:,:4*N].reshape(-1,N,4)
    scales=model.cell.upper_bounds
    norm=fields/scales
    ranges=np.ptp(norm[:,:,:2],axis=1)
    centered=norm[:,:,:2]-norm[:,:,:2].mean(axis=1,keepdims=True)
    covariance=np.mean(centered[:,:,0]*centered[:,:,1],axis=1)
    late=t>=380
    signal,prod,loss=max_budget(result['internal_state'],result['internal_times'],context,N*parent['common_signal'])
    external=N*np.array([M.source_integral(x,arm=='ramp') for x in result['internal_times']])
    residual=signal-N*parent['common_signal']-prod+loss-external
    scale=np.maximum.reduce([np.full_like(prod,N*parent['common_signal']),abs(prod),abs(loss),abs(external),np.full_like(prod,1e-12)])
    physical=result['internal_state'][:,:model.n_variables]
    cells=physical[:,:4*N].reshape(-1,N,4)
    ligand=physical[:,4*N:]
    shared_bound=model.reference.signal_upper_bound if context=='shared' else model.signal_upper_bound
    ligand_bound=shared_bound+PEAK_SOURCE/parent['ligand_parameters']['kdf']
    physical_violation=max(float(np.max(-cells)),float(np.max(cells-scales)),
                           float(np.max(-ligand)),float(np.max(ligand-ligand_bound)))
    spread=float(np.max(np.ptp(norm,axis=1)))
    namefile='-'.join(task)
    path=Path(output)/'cases'/f'{namefile}.npz'
    np.savez_compressed(path,**result,initial=y0)
    report=dict(task=task,sha256=sha(path),nfev=result['nfev'],seconds=time.monotonic()-started,
        max_ligand_budget_relative=float(np.max(abs(residual)/scale)), physical_box_violation=max(0.,physical_violation),
        uniform_spread=spread, peak_ranges=ranges.max(axis=0).tolist(),final_ranges=ranges[-1].tolist(),
        late_min_ranges=ranges[late].min(axis=0).tolist(),late_max_covariance=float(covariance[late].max()),
        sustained_opposition=bool(np.all(ranges[late]>.001) and np.all(covariance[late]<0)),
        terminal_mean_cells=fields[-1].mean(axis=0).tolist(),
        terminal_mean_signal=float(np.mean(y[-1,4*N:5*N] if context=='ring' else y[-1,4*N:4*N+1])))
    write(path.with_suffix('.json'),report)
    return report


def mode_job(task,parent,output):
    arm,mode,solver=task
    model,_=M.make_model(parent,'shared',1)
    cell=np.asarray(parent['initial_cell']);F=parent['common_signal'];
    d=4 if mode=='shared_transverse' else 5
    scale=np.r_[model.cell.upper_bounds,model.reference.signal_upper_bound+PEAK_SOURCE/parent['ligand_parameters']['kdf']][:d]
    lam=0. if mode=='shared_transverse' else 2*.0825*(1-np.cos(2*np.pi*int(mode)/N))
    y0=np.r_[cell,F,np.eye(d).ravel()]
    def rhs(t,y):
        base=model.rhs(t,y[:5]);base[-1]+=M.source(t,arm=='ramp')
        full,A=M.blocks(model,y[:4],y[4],lam)
        J=A if d==4 else full
        J=J/scale[:,None]*scale[None,:]
        return np.r_[base,(J@y[5:].reshape(d,d)).ravel()]
    result=solve_segments(rhs,None,y0,solver)
    phis=result['state'][:,5:].reshape(-1,d,d)
    gain=np.linalg.svd(phis,compute_uv=False)[:,0]
    instantaneous=[]
    for row in result['state']:
        full,A=M.blocks(model,row[:4],row[4],lam)
        instantaneous.append(float(np.max(np.linalg.eigvals(A if d==4 else full).real)))
    path=Path(output)/'modes'/f'{arm}-{mode}-{solver}.npz'
    np.savez_compressed(path,**result,gain=gain,instantaneous=np.asarray(instantaneous),initial=y0)
    report=dict(task=task,sha256=sha(path),maximum_gain=float(gain.max()),peak_time=float(TIMES[np.argmax(gain)]),
                final_gain=float(gain[-1]),maximum_instantaneous_real=float(max(instantaneous)),
                last_instantaneous_real=float(instantaneous[-1]))
    write(path.with_suffix('.json'),report)
    return report


def spectrum_audit(parent):
    single,_=M.make_model(parent,'shared',1)
    x=np.asarray(parent['initial_cell']);F=parent['common_signal']
    uniform,trans=M.blocks(single,x,F)
    out={}
    for context in ('shared','ring'):
        model,g=M.make_model(parent,context,N)
        y=M.initial(parent,context,'uniform')[:model.n_variables]
        actual=np.linalg.eigvals(model.jacobian(0,y) if context=='shared' else model.jacobian(0,y,g))
        if context=='shared': predicted=np.r_[np.linalg.eigvals(uniform),np.tile(np.linalg.eigvals(trans),N-1)]
        else:
            predicted=np.concatenate([np.linalg.eigvals(M.blocks(single,x,F,2*.0825*(1-np.cos(2*np.pi*k/N)))[0]) for k in range(N)])
        i,j=linear_sum_assignment(abs(predicted[:,None]-actual[None,:]))
        out[context]=float(np.max(abs(predicted[i]-actual[j])))
    return out


def compare(output,cases,modes):
    normalized_max=0.
    parent=json.loads(PARENT.read_text());model,_=M.make_model(parent,'shared',1)
    scales=model.cell.upper_bounds
    per=[]
    for context in ('shared','ring'):
        for arm in ('baseline','ramp'):
            for name in PROFILES:
                a=np.load(Path(output)/'cases'/f'{context}-{arm}-{name}-Radau.npz')
                b=np.load(Path(output)/'cases'/f'{context}-{arm}-{name}-BDF.npz')
                x=a['state'][:,:4*N].reshape(-1,N,4);y=b['state'][:,:4*N].reshape(-1,N,4)
                cell_error=float(np.max(abs((x-y)/scales)))
                fa=a['state'][:,4*N:-2];fb=b['state'][:,4*N:-2]
                fscale=model.reference.signal_upper_bound+PEAK_SOURCE/parent['ligand_parameters']['kdf']
                signal_error=float(np.max(abs(fa-fb))/fscale)
                error=max(cell_error,signal_error);normalized_max=max(normalized_max,error)
                per.append(dict(context=context,arm=arm,profile=name,error=error))
                a.close();b.close()
    mode_errors=[]
    for arm in ('baseline','ramp'):
        for mode in (*range(9),'shared_transverse'):
            with np.load(Path(output)/'modes'/f'{arm}-{mode}-Radau.npz') as a, np.load(Path(output)/'modes'/f'{arm}-{mode}-BDF.npz') as b:
                mode_errors.append(float(np.max(abs(a['gain']-b['gain'])/np.maximum(1.,abs(a['gain'])))))
    spectrum=spectrum_audit(parent)
    exact_uniform=[c for c in cases if c['task'][2]=='uniform']
    checks=dict(case_coverage=len(cases)==48,mode_coverage=len(modes)==40,
        solver_path=normalized_max<=1e-6,mode_solver=max(mode_errors)<=1e-6,
        ligand_budget=max(c['max_ligand_budget_relative'] for c in cases)<=1e-9,
        physical_box=max(c['physical_box_violation'] for c in cases)<=1e-9,
        exact_uniform=max(c['uniform_spread'] for c in exact_uniform)<=1e-10,
        full_mode_spectrum=max(spectrum.values())<=1e-7)
    return dict(checks=checks,passed=all(checks.values()),failed_checks=[k for k,v in checks.items() if not v],
        maximum_normalized_solver_error=normalized_max,maximum_mode_solver_error=max(mode_errors),
        maximum_budget_error=max(c['max_ligand_budget_relative'] for c in cases),
        maximum_uniform_spread=max(c['uniform_spread'] for c in exact_uniform),spectrum_errors=spectrum,
        per_case_solver_errors=per)


def main(output,workers):
    install_high_source()
    soft, hard = resource.getrlimit(resource.RLIMIT_AS)
    if soft == resource.RLIM_INFINITY or soft > 6 * 1024**3:
        raise RuntimeError('requires an inherited per-process RLIMIT_AS <= 6 GiB')
    if os.environ.get('IDENTITY_EXTERNAL_TIMEOUT_SECONDS') != '600':
        raise RuntimeError('requires registered external timeout wrapper')
    output=Path(output).resolve();output.mkdir(parents=True,exist_ok=False)
    (output/'cases').mkdir();(output/'modes').mkdir()
    start=time.monotonic();before=pins()
    cfg=json.loads(PROTOCOL.read_text());parent=json.loads(PARENT.read_text())
    if cfg['ramp']['source_max_per_capacity'] != PEAK_SOURCE or cfg['cases']!=48 or len(PROFILES)!=6 or cfg['cells']!=N:raise ValueError('protocol mismatch')
    write(output/'manifest.json',dict(version=cfg['version'],source_hashes=before,protocol=cfg,
        python=sys.version,numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform(),workers=workers,
        thread_env={k:os.environ.get(k) for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS')},
        resources={'rlimit_as_soft_bytes':soft,'rlimit_as_hard_bytes':hard,
                   'external_wall_timeout_seconds':600, 'workers':workers}))
    branch=M.continue_branch(parent);write(output/'equilibrium_branch.json',branch)
    print('Branch map complete; running paired nonlinear and variational paths',flush=True)
    tasks=[(context,arm,profile,solver) for context in ('shared','ring') for arm in ('baseline','ramp') for profile in PROFILES for solver in ('Radau','BDF')]
    mtasks=[(arm,mode,solver) for arm in ('baseline','ramp') for mode in (*range(9),'shared_transverse') for solver in ('Radau','BDF')]
    results,modes,errors=[],[],[]
    with ProcessPoolExecutor(max_workers=workers, initializer=install_high_source) as pool:
        pending={pool.submit(case_job,task,parent,str(output)):('case',task) for task in tasks}
        pending.update({pool.submit(mode_job,task,parent,str(output)):('mode',task) for task in mtasks})
        for future in as_completed(pending):
            kind,task=pending[future]
            try:
                (results if kind=='case' else modes).append(future.result())
                print(f'{kind} {task} complete',flush=True)
            except Exception as exc:
                errors.append(dict(kind=kind,task=task,error=repr(exc)))
                print(f'{kind} {task} ERROR {exc!r}',flush=True)
    after=pins()
    if not errors and len(results)==48 and len(modes)==40:
        decision=compare(output,results,modes)
    else:
        decision=dict(passed=False,failed_checks=['incomplete_paths'],checks={'incomplete_paths':False})
    if before != after:
        decision['passed']=False;decision['failed_checks'].append('source_pins_changed')
    summary=dict(version=cfg['version'],case_count=len(results),mode_count=len(modes),cases=results,modes=modes,
                 branch_count=len(branch['rows']),branch_stops=branch['stops'],errors=errors,pins_unchanged=before==after,
                 decision=decision,elapsed_seconds=time.monotonic()-start,
                 scope='fixed chemical ring/shared pool; imposed source; no mechanics, division, new developmental history or biological identity claim')
    write(output/'result.json',summary)
    print(json.dumps({k:summary[k] for k in ('case_count','mode_count','errors','decision','elapsed_seconds')},indent=2),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);p.add_argument('--workers',type=int,choices=(1,2),default=2)
    a=p.parse_args();main(a.output,a.workers)
