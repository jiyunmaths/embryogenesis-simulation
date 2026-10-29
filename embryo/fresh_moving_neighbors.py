"""Qualification of conservative target-contact withdrawal during live mechanics.

An isolated adapter: the pinned DevelopmentGpu mechanics and chemistry are unchanged.
This six-unit screen does not establish long-term persistence or bistability.
"""
import argparse
import fcntl
import json
import os
from pathlib import Path
import time
import numpy as np
import torch
from scipy.integrate import solve_ivp
from .development_gpu import DevelopmentGpu, library
from .development_reference import ReferenceDevelopment
from .qualify_development_gpu import read, write, digest, pin, verify, reference, exact, row
from .fresh_zygote_mature_qualification import invariant
from .fresh_zygote_mature_clock_fix import elapsed_steps
from .qualify_repeated_development import path_quality, spectrum
from .fresh_finite_neighbors import target_transport
from .fresh_withdrawal_map import scale_at
from .attribute_persistence import rhs
from .transport import conservative_transport, transport_graph

ROOT = Path('output/studies/fresh-moving-neighbors-qualification')
PARENT = Path('archive/study-runs/2026-10-14-fresh-finite-neighbors')
MAINTENANCE = Path('output/studies/fresh-zygote-maintenance')
DESIGN = Path('docs/fresh_moving_neighbors_qualification.md')
DURATION = 6.
SCHEDULES = [('intact', 1., 0.), ('abrupt', .01, 0.), ('ramp10', .01, 10.)]


def scaled_conductance(g, cell, scale):
    if not 0 <= scale <= 1 or not 0 <= cell < len(g):
        raise ValueError('Invalid contact intervention')
    out = g.clone()
    out[cell, :] *= scale
    out[:, cell] *= scale
    out.fill_diagonal_(0)
    return out


class WithdrawalGpu(DevelopmentGpu):
    """Chemical permeability changes only; polarity/adhesion graphs stay physical."""
    withdrawal = None

    def matrices(self):
        contact, delta, normalized, conductance = super().matrices()
        if self.withdrawal is None:
            return contact, delta, normalized, conductance
        w = self.withdrawal
        cell = list(self.ids).index(w['cell_id'])
        s = scale_at(self.time - w['origin'], w['duration'], w['final_scale'])
        conductance = scaled_conductance(conductance, cell, s)
        delta = (conductance - torch.diag(conductance.sum(1))) / self.geometry[:, 0, None]
        return contact, delta, normalized, conductance

    def checkpoint(self, path):
        if self.withdrawal is None:
            raise ValueError('Intervention metadata required')
        super().checkpoint(path)
        with np.load(path, allow_pickle=False) as z:
            data = {k: z[k] for k in z.files}
        data['withdrawal'] = np.array(json.dumps(self.withdrawal))
        tmp = Path(str(path) + '.withdrawal.npz')
        np.savez_compressed(tmp, **data)
        tmp.replace(path)

    @classmethod
    def restore(cls, path, device='cuda:0'):
        with np.load(path, allow_pickle=False) as z:
            if 'withdrawal' not in z:
                raise ValueError('Use explicit preparation for the first intervention')
            w = json.loads(str(z['withdrawal']))
        sim = super().restore(path, device)
        sim.withdrawal = w
        if w['cell_id'] not in sim.ids or sim.time < w['origin']:
            raise ValueError('Invalid restored schedule')
        return sim


class WithdrawalReference(ReferenceDevelopment):
    def signaling_graph(self, contacts=None):
        graph = super().signaling_graph(contacts)
        w = self.withdrawal
        cell = list(self.ids).index(w['cell_id'])
        s = scale_at(self.time-w['origin'], w['duration'], w['final_scale'])
        # Independent NumPy construction from symmetric conductances.
        g = graph.weights.copy()
        g[cell, :] *= s
        g[:, cell] *= s
        np.fill_diagonal(g, 0)
        return transport_graph(conservative_transport(g, self.volumes()))


def prepare(root):
    if root.exists():
        raise FileExistsError(root)
    a = read('docs/fresh_finite_neighbors_assessment.json')
    assert a['scoped_numerical_acceptance']
    assert digest(a['review_path']) == a['review_sha256']
    assert digest(PARENT/'protocol.json') == a['protocol_sha256']
    fp = read(PARENT/'protocol.json'); verify(fp)
    assert digest(PARENT/'summary.json') == read(a['review_path'])['summary_sha256']
    ma = read('docs/fresh_zygote_maintenance_assessment.json')
    assert ma['scoped_maintenance_timestep_accepted']
    mr = ma['independent_review']
    assert digest(mr['path']) == mr['sha256']
    assert digest(MAINTENANCE/'protocol.json') == ma['protocol_sha256']
    mp = read(MAINTENANCE/'protocol.json')
    accepted = read(mr['path'])['original_files_sha256']
    inputs = [Path('docs/fresh_finite_neighbors_assessment.json'), Path(a['review_path']),
              PARENT/'protocol.json', PARENT/'summary.json', Path('docs/fresh_zygote_maintenance_assessment.json'),
              Path(mr['path']), MAINTENANCE/'protocol.json', DESIGN]
    jobs = []
    root.mkdir(parents=True)
    for j in fp['jobs']:
        source = MAINTENANCE/j['job_key']/'gpu-e180.npz'
        assert digest(source) == accepted[str(source.absolute())]
        inputs.extend([source, Path(j['intact_source']), Path(j['clamped_result'])])
        with np.load(j['intact_source']) as z:
            state = z['untouched_control'][0].copy(); ids = z['ids'].copy()
        clamped = read(j['clamped_result'])
        cell = list(ids).index(j['selection']['ids'][0])
        for name, sf, dur in SCHEDULES:
            for branch in ['low', 'high']:
                key = f"h{j['seed']}_{name}_{branch}_{j['level']}"
                trial = next(t for t in clamped['trials'] if t['final_scale'] == sf and
                             t['duration'] == dur and t['start_branch'] == branch)
                initial = state.copy(); initial[:, cell] = trial['initial']
                jobs.append(dict(key=key, seed=j['seed'], level=j['level'], source=str(source.resolve()),
                    initial=initial.tolist(), base_initial=state.tolist(), cell_id=int(ids[cell]),
                    schedule=name, start_branch=branch, duration=dur, final_scale=sf))
    # Adjacent clocks let each pair gate progress before the next pair starts.
    jobs.sort(key=lambda j: (j['seed'], j['schedule'], j['start_branch'], j['level']))
    p = dict(jobs=jobs, duration=DURATION, prefix_steps=8, interval=.15,
             source_sha256=pin([*Path('embryo').glob('*.py'), Path('tests/test_fresh_moving_neighbors.py')]),
             input_sha256=pin(inputs), physical_limits=mp['physical_limits'], prefix_limits=mp['prefix_limits'],
             homologous_limits=mp['homologous_limits'], gpu_uuid=mp['gpu_uuid'],
             runtime_binary_sha256=mp['runtime_binary_sha256'], independent_histories=3,
             status_scope='qualification only; ramp10 is incomplete at six units')
    write(root/'protocol.json', p)
    write(root/'status.json', dict(state='prepared', protocol_sha256=digest(root/'protocol.json')))


def start(job):
    sim = DevelopmentGpu.restore(job['source'])
    assert sim.time == 258. and len(sim.ids) == 16 and not sim.host.divisions
    initial = np.asarray(job['initial'], dtype=np.float64)
    sim.activator.copy_(torch.as_tensor(initial[0], device=sim.device))
    sim.inhibitor.copy_(torch.as_tensor(initial[1], device=sim.device))
    # A deliberate new chemical state has no inherited chemical roundoff residual.
    sim.chemical_correction.zero_()
    sim.config.steps = sim.step_number + elapsed_steps(DURATION, sim.config.dt)
    sim.config.save_every = elapsed_steps(.15, sim.config.dt)
    sim.__class__ = WithdrawalGpu
    sim.withdrawal = dict(cell_id=job['cell_id'], origin=258., duration=job['duration'], final_scale=job['final_scale'])
    return sim


def prefix(folder, job, p, sim):
    sim.checkpoint(folder/'prepared.npz')
    cpu = reference(folder/'prepared.npz'); cpu.__class__ = WithdrawalReference
    cpu.withdrawal = dict(sim.withdrawal)
    clone = WithdrawalGpu.restore(folder/'prepared.npz'); exact(sim, clone)
    errors = dict.fromkeys(p['prefix_limits'], 0.)
    for _ in range(p['prefix_steps']):
        sim.step(); cpu.step(); clone.step(); exact(sim, clone)
        assert sim.withdrawal == clone.withdrawal
        gp = sim.phi.cpu().numpy(); gc = sim.phase_carry.cpu().numpy()
        gu = torch.stack((sim.activator, sim.inhibitor)).cpu().numpy()
        cu = np.stack((cpu.activator, cpu.inhibitor))
        gv = sim.geometry[:, 0].cpu().numpy(); cv = cpu.volumes()
        gd = sim.matrices()[1].cpu().numpy(); cd = cpu.signaling_graph(cpu.contacts()[0]).delta
        current = dict(phase_abs_max=float(abs(gp-cpu.phi).max()),
            effective_phase_abs_max=float(abs(gp.astype(float)+gc-cpu.phi.astype(float)-cpu.phase_carry).max()),
            chemical_log_max=float(abs(np.log(gu/cu)).max()),
            polarity_abs_max=float(abs(sim.polarity.cpu().numpy()-cpu.polarity).max()),
            relative_volume_max=float(abs(gv/cv-1).max()),
            relative_transport_max=float(np.linalg.norm(gd-cd)/max(np.linalg.norm(cd),1e-300)))
        for k, v in current.items(): errors[k] = max(errors[k], v)
        write(folder/'prefix-progress.json', dict(steps=_+1, errors=errors))
        if any(v > p['prefix_limits'][k] for k, v in errors.items()):
            raise FloatingPointError('Actual-start NumPy/GPU gate failed')
    write(folder/'prefix.json', dict(passed=True, steps=8, errors=errors, exact_restore=True))


def frozen(job, delta, times):
    initial = np.asarray(job['initial']); cell = job['cell_index']
    outputs = []
    for method in ['DOP853', 'Radau']:
        def fun(t, y):
            d = target_transport(delta, cell, scale_at(t, job['duration'], job['final_scale']))
            return rhs(d, 2., .02, .55)(t, y)
        sol = solve_ivp(fun, (0, DURATION), initial.ravel(), method=method, t_eval=times, rtol=1e-12, atol=1e-14)
        if not sol.success or not np.isfinite(sol.y).all() or np.any(sol.y <= 0):
            raise FloatingPointError('Frozen reference failed')
        outputs.append(sol.y.T.reshape(-1, 2, 16))
    error = float(abs(np.log(outputs[0]/outputs[1])).max())
    if error > 1e-5: raise FloatingPointError('Frozen solver disagreement')
    return outputs[0], error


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


def run(root):
    from .qualify_repeated_development import homologous_errors
    p = read(root/'protocol.json'); status = read(root/'status.json')
    assert status['state'] == 'prepared' and status['protocol_sha256'] == digest(root/'protocol.json')
    verify(p)
    if os.environ.get('CUDA_VISIBLE_DEVICES') != p['gpu_uuid']: raise ValueError('Wrong GPU')
    torch.set_num_threads(1)
    if digest(library().binary_path) != p['runtime_binary_sha256']: raise ValueError('CUDA binary drift')
    started = time.monotonic(); done = 0; pairs = []
    with (root/'run.lock').open('w') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        try:
            for i in range(0, len(p['jobs']), 2):
                batch = p['jobs'][i:i+2]
                for j in batch:
                    write(root/'status.json', dict(state='running', completed=done, total=len(p['jobs']), current=j['key'], seconds=time.monotonic()-started))
                    run_path(root, j, p); done += 1
                hs = [read(root/j['key']/'history.json') for j in batch]
                if len(hs[0]) != 41 or len(hs[1]) != 41 or any(abs(a['time']-b['time'])>1e-9 for a,b in zip(*hs)):
                    raise ValueError('Incomplete or misaligned observations')
                errors, missing = homologous_errors(*hs)
                failed = {k:v for k,v in errors.items() if v>p['homologous_limits'][k]}
                pair = dict(cases=[j['key'] for j in batch], errors=errors, missing=missing, failed=failed)
                pairs.append(pair); write(root/'pairs.json', pairs)
                if failed or missing: raise FloatingPointError('Timestep gate failed')
            verify(p)
            write(root/'status.json', dict(state='completed_pending_review', completed=done, seconds=time.monotonic()-started))
        except Exception as e:
            write(root/'status.json', dict(state='stopped', completed=done, error=repr(e), seconds=time.monotonic()-started))
            raise


if __name__ == '__main__':
    parser = argparse.ArgumentParser(); parser.add_argument('action', choices=['prepare', 'run'])
    parser.add_argument('--root', type=Path, default=ROOT); args = parser.parse_args()
    globals()[args.action](args.root)
