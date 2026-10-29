"""Same-prepared-state refinement of the sensitive moving withdrawal cases."""
import argparse
import fcntl
import os
import time
from pathlib import Path
import numpy as np
import torch
from . import fresh_moving_neighbors as q
from .fresh_moving_neighbors import WithdrawalGpu, DevelopmentGpu, prefix, frozen
from .qualify_development_gpu import read, write, digest, pin, verify, exact, row
from .fresh_zygote_mature_clock_fix import elapsed_steps
from .fresh_zygote_mature_qualification import invariant
from .qualify_repeated_development import path_quality, spectrum, homologous_errors
from .development_gpu import library
ROOT=Path('output/studies/fresh-moving-neighbors-refinement')
PARENT=q.ROOT
DURATION=6.
DT=.0009375


def retimed_clock(time_value, old_dt, dt, steps, save_every):
    if time_value != 258. or old_dt != .001875 or dt != DT:
        raise ValueError('Unregistered refinement clock')
    if abs(steps*old_dt-264.)>1e-10 or abs(save_every*old_dt-.15)>1e-10:
        raise ValueError('Unexpected parent horizon')
    return dict(dt=dt,step_number=elapsed_steps(time_value,dt),
                steps=elapsed_steps(time_value+DURATION,dt),save_every=elapsed_steps(.15,dt))


def start(job):
    sim=WithdrawalGpu.restore(job['prepared_source'])
    c=sim.config
    clock=retimed_clock(sim.time,c.dt,job['dt'],c.steps,c.save_every)
    c.dt=clock['dt'];c.steps=clock['steps'];c.save_every=clock['save_every']
    sim.step_number=clock['step_number'];sim.host.step_number=sim.step_number
    c.validate()
    if sim.withdrawal!=dict(cell_id=job['cell_id'],origin=258.,duration=0.,final_scale=.01):
        raise ValueError('Unexpected intervention')
    np.testing.assert_array_equal(torch.stack((sim.activator,sim.inhibitor)).cpu().numpy(),job['initial'])
    return sim


def prepare(root):
    if root.exists():raise FileExistsError(root)
    ap=Path('docs/fresh_moving_neighbors_qualification_assessment.json');a=read(ap)
    if not a['scoped_six_unit_qualification_accepted']:raise ValueError('Parent not accepted')
    if digest(a['review_path'])!=a['review_sha256'] or digest(PARENT/'protocol.json')!=a['protocol_sha256']:
        raise ValueError('Acceptance hash mismatch')
    parent=read(PARENT/'protocol.json');verify(parent);review=read(a['review_path'])
    jobs=[];inputs=[ap,Path(a['review_path']),PARENT/'protocol.json',PARENT/'pairs.json',Path('docs/fresh_moving_neighbors_refinement.md')]
    for seed in [1101,1102]:
        key=f'h{seed}_abrupt_low_fine';j=next(x for x in parent['jobs'] if x['key']==key)
        prepared=PARENT/key/'prepared.npz'
        for f in [prepared,PARENT/key/'history.json',PARENT/key/'result.json']:
            if digest(f)!=review['original_files_sha256'][str(f.resolve())]:raise ValueError('Reviewed evidence changed')
            inputs.append(f)
        original=next(x for x in review['pairs'] if key in x['cases'])['errors']['chemical_log_max']
        jobs.append(dict(j,key=f'h{seed}_abrupt_low_refined',level='refined',dt=DT,
                    reference_case=key,prepared_source=str(prepared.resolve()),original_chemical_error=original))
    root.mkdir(parents=True)
    p={k:parent[k] for k in ['prefix_steps','interval','physical_limits','prefix_limits','gpu_uuid','runtime_binary_sha256']}
    p.update(jobs=jobs,duration=DURATION,homologous_limits=dict(parent['homologous_limits'],chemical_log_max=.005),
             independent_histories=2,source_sha256=pin([*Path('embryo').glob('*.py'),Path('tests/test_fresh_moving_neighbors_refinement.py')]),input_sha256=pin(inputs))
    write(root/'protocol.json',p);write(root/'status.json',dict(state='prepared',protocol_sha256=digest(root/'protocol.json')))


def run_path(root, job, p):
    folder = root/job['key']; folder.mkdir()
    began = time.monotonic(); sim = start(job)
    try:
        prefix(folder, job, p, sim)
        del sim; torch.cuda.empty_cache()
        sim = WithdrawalGpu.restore(folder/'prepared.npz')
        initial_invariant = invariant(sim)
        raw_delta = DevelopmentGpu.matrices(sim)[1].cpu().numpy()
        job = dict(job, cell_index=list(sim.ids).index(job['cell_id']))
        history = []; states = []; maximum = 0.; initial_step = sim.step_number
        n = elapsed_steps(DURATION, sim.config.dt)
        clone = None
        for k in range(n+1):
            if sim.time != (initial_step+k)*sim.config.dt: raise ValueError('Clock drift')
            if not path_quality(sim.audit(), p['physical_limits']): raise FloatingPointError('Physical gate failed')
            u = torch.stack((sim.activator, sim.inhibitor))
            if not bool(torch.isfinite(u).all() & (u>0).all()): raise FloatingPointError('Positivity failed')
            if k % elapsed_steps(.15, sim.config.dt) == 0:
                h = row(sim, True); h['elapsed'] = k*sim.config.dt
                h['parents'] = sim.host.parents.tolist()
                h['spectrum'] = spectrum(h['volumes'], h['delta']).tolist()
                if h['boundary_occupancy'] >= p['physical_limits']['boundary_max'] or any(x != 1 for x in h['nondividing_components']):
                    raise FloatingPointError('Boundary/connectivity failed')
                if invariant(sim) != initial_invariant: raise ValueError('Lineage/RNG drift')
                d = np.asarray(h['delta']); v = np.asarray(h['volumes'])
                residual = float(abs(v@d).max()); maximum = max(maximum, residual)
                if residual > 1e-10 or abs(d.sum(1)).max()>1e-10: raise FloatingPointError('Transport conservation failed')
                history.append(h); states.append(u.cpu().numpy())
                write(folder/'history.json', history)
                write(folder/'progress.json', dict(elapsed=k*sim.config.dt, seconds=time.monotonic()-began))
            if k == elapsed_steps(3., sim.config.dt):
                sim.checkpoint(folder/'restart.npz'); clone = WithdrawalGpu.restore(folder/'restart.npz'); exact(sim, clone)
                left = 8
            if k == n: break
            sim.step()
            if clone is not None:
                clone.step(); exact(sim, clone)
                if sim.withdrawal != clone.withdrawal: raise ValueError('Schedule restart drift')
                left -= 1
                if left == 0: clone = None
        times = np.array([h['elapsed'] for h in history])
        control, error = frozen(job, raw_delta, times)
        np.savez_compressed(folder/'chemistry.npz', times=times, moving=states, frozen=control)
        sim.checkpoint(folder/'final.npz')
        report = dict(passed=True, seconds=time.monotonic()-began, conservative_residual=maximum,
                      frozen_solver_error=error, evidence_sha256=pin(folder.glob('*.npz')))
        write(folder/'result.json', report)
        return report
    except Exception as e:
        sim.checkpoint(folder/'failure.npz')
        write(folder/'failure.json', dict(error=repr(e), seconds=time.monotonic()-began))
        raise
    finally:
        del sim
        torch.cuda.empty_cache()


def compare(root,j,p):
    a=read(PARENT/j['reference_case']/'history.json');b=read(root/j['key']/'history.json')
    if len(a)!=41 or len(b)!=41 or any(abs(x['time']-y['time'])>1e-10 for x,y in zip(a,b)):
        raise ValueError('Observation mismatch')
    errors,missing=homologous_errors(a,b)
    failed={k:v for k,v in errors.items() if v>p['homologous_limits'][k]}
    if errors['chemical_log_max']>=j['original_chemical_error']:
        failed['no_chemical_improvement']=errors['chemical_log_max']
    # Save per-observation errors for transient versus endpoint interpretation.
    curve=[dict(elapsed=x['elapsed'],chemical_log_max=float(abs(np.log(np.array(x['chemistry'])/np.array(y['chemistry']))).max())) for x,y in zip(a,b)]
    report=dict(history=j['seed'],passed=not failed and not missing,errors=errors,missing=missing,failed=failed,
                original_chemical_error=j['original_chemical_error'],curve=curve)
    write(root/(j['key']+'-comparison.json'),report)
    if not report['passed']:raise FloatingPointError('Refinement failed')
    return report


def run(root):
    p=read(root/'protocol.json');s=read(root/'status.json')
    if s['state']!='prepared' or s['protocol_sha256']!=digest(root/'protocol.json'):raise ValueError('Not fresh')
    verify(p)
    if os.environ.get('CUDA_VISIBLE_DEVICES')!=p['gpu_uuid']:raise ValueError('Wrong GPU')
    torch.set_num_threads(1)
    if digest(library().binary_path)!=p['runtime_binary_sha256']:raise ValueError('CUDA binary changed')
    began=time.monotonic();done=0;reports=[]
    with (root/'run.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        try:
            for j in p['jobs']:
                write(root/'status.json',dict(state='running',completed=done,total=2,current=j['key'],seconds=time.monotonic()-began))
                run_path(root,j,p);reports.append(compare(root,j,p));done+=1
                write(root/'comparisons.json',reports)
            verify(p)
            write(root/'status.json',dict(state='completed_pending_review',completed=done,seconds=time.monotonic()-began))
        except Exception as e:
            write(root/'status.json',dict(state='stopped',completed=done,error=repr(e),seconds=time.monotonic()-began));raise


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run'])
    parser.add_argument('--root',type=Path,default=ROOT);a=parser.parse_args();globals()[a.action](a.root)
