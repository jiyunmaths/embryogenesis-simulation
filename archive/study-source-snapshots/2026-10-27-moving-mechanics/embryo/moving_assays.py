"""Parameterized, explicitly gated mature contact-transport comparison.

Run `prepare` to freeze a protocol; `run` performs all actual-start CPU/GPU
prefixes before any long path. This runner does not change dashboard defaults.
"""
import argparse
from datetime import datetime, timezone
import fcntl
import json
import os
from pathlib import Path
import sys
import time

import numpy as np
import torch

from .contact_exchange_gpu import ContactTransportGpu, ContactTransportReference, adapter_provenance
from .development_gpu import DevelopmentGpu
from .optimized_mature_gpu import provenance, source_files
from .qualify_development_gpu import read, write, digest, pin, verify, reference, exact, row
from .qualify_repeated_development import homologous_errors, path_quality
from .fresh_zygote_mature_qualification import invariant
from .fresh_zygote_mature_clock_fix import elapsed_steps
from .network_assays import trajectory_outcomes, same_outcomes, spectrum
from .transport import conservative_transport


def now():
    return datetime.now(timezone.utc).isoformat()


def record(path, value):
    """Atomic compact status/history updates; never expose partial JSON."""
    path = Path(path)
    tmp = path.with_name('.' + path.name + '.tmp')
    write(tmp, value)
    tmp.replace(path)


def prepare(config_path):
    config_path = Path(config_path)
    c = read(config_path)
    root = Path(c['root'])
    if root.exists():
        raise FileExistsError(root)
    frozen_root = Path(c['frozen_root'])
    fa = read(c['frozen_assessment'])
    if not fa['accepted_frozen_contact_law_comparison']:
        raise ValueError('Accepted frozen comparison required')
    if digest(frozen_root/'protocol.json') != fa['protocol_sha256']:
        raise ValueError('Frozen protocol drift')
    if digest(c['frozen_review']) != fa['review_sha256']:
        raise ValueError('Frozen review drift')
    fp = read(frozen_root/'protocol.json')
    if c['reference_length'] != fp['reference_length']:
        raise ValueError('The original fixed calibration must be retained')
    ma = read(c['maintenance_assessment'])
    mr = ma['independent_review']
    if not ma['scoped_maintenance_timestep_accepted'] or digest(mr['path']) != mr['sha256']:
        raise ValueError('Accepted source review required')
    source = Path(c['source'])
    expected = read(mr['path'])['original_files_sha256'][str(source.absolute())]
    if digest(source) != expected:
        raise ValueError('Accepted developmental checkpoint drift')
    parent_path = source.parent.parent/'protocol.json'
    if digest(parent_path) != ma['protocol_sha256']:
        raise ValueError('Source protocol drift')
    parent = read(parent_path)
    with np.load(source, allow_pickle=False) as z:
        meta = json.loads(str(z['metadata']))
        ids = z['ids'].tolist()
        native = np.stack((z['activator'], z['inhibitor']))
    if meta['time'] != c['origin'] or meta['config']['seed'] != c['history']:
        raise ValueError('Source history/age mismatch')
    cfg = meta['config']
    if (len(ids) != 16 or meta['divisions'] or cfg['max_cells'] != 16 or
            cfg['fate_tension'] != 0. or cfg['fate_adhesion'] != 0. or
            cfg['polarity_tension'] != .35 or not cfg['feedback'] or
            (cfg['signal_beta'], cfg['signal_da'], cfg['signal_dh']) != (2., .02, .55)):
        raise ValueError('Expected the registered polarity-only mature source')
    inputs = [config_path, Path(c['design']), Path(c['frozen_assessment']), Path(c['frozen_review']),
              frozen_root/'protocol.json', Path(c['maintenance_assessment']), Path(mr['path']),
              parent_path, source]
    jobs = []
    for law in c['laws']:
        for start in c['starts']:
            match = [j for j in fp['jobs'] if j['history'] == c['history'] and
                     j['branch'] == c['branch'] and j['clock'] == 'fine' and
                     j['age'] == c['origin'] and j['law'] == law and j['start'] == start]
            if len(match) != 1:
                raise ValueError('Unique accepted frozen reference required')
            frozen = match[0]
            if ids != frozen['ids']:
                raise ValueError('Frozen/source cell correspondence changed')
            if start == 'inherited':
                np.testing.assert_array_equal(native, frozen['initial'])
            for level, dt in c['clocks'].items():
                for span in (c['origin'], c['duration'], c['sample_interval'], c['restart_elapsed']):
                    elapsed_steps(span, dt)
                jobs.append(dict(key=f"h{c['history']}_{law}_{start}_{level}", law=law,
                    start=start, level=level, dt=dt, initial=frozen['initial'],
                    initial_delta=frozen['delta'], frozen_key=frozen['key']))
    if len(jobs) != 8 or len(c['clocks']) != 2:
        raise ValueError('The bounded comparison requires four paired conditions')
    # Imported Python dependencies and actual kernel sources, not the old output tree.
    numerical = {Path(m.__file__).resolve() for name, m in sys.modules.items()
                 if name.startswith('embryo.') and getattr(m, '__file__', '').endswith('.py')}
    numerical.update(p.resolve() for p in source_files())
    numerical.update(Path('embryo', n).resolve() for n in
                     ('gpu_development_kernels.cu', 'native_mechanics.cpp', 'fast_mechanics.c'))
    numerical.update([Path(__file__).resolve(), Path('tests/test_moving_assays.py').resolve()])
    p = dict(config=c, jobs=jobs, created_utc=now(), source=str(source.resolve()),
        source_checkpoint_sha256=expected, source_config=cfg,
        physical_limits=parent['physical_limits'], prefix_limits=parent['prefix_limits'],
        homologous_limits=parent['homologous_limits'], backend_provenance=provenance(),
        adapter_provenance=adapter_provenance(), source_sha256=pin(numerical), input_sha256=pin(inputs),
        independent_histories=1, new_histories=0, scientific_acceptance=False)
    root.mkdir(parents=True)
    record(root/'protocol.json', p)
    record(root/'status.json', dict(state='prepared', protocol_sha256=digest(root/'protocol.json'),
                                  qualification_complete=0, paths_complete=0, updated_utc=now()))
    return root


def start(job, p):
    c = p['config']
    if digest(p['source']) != p['source_checkpoint_sha256']:
        raise ValueError('Source checkpoint changed')
    sim = ContactTransportGpu.from_development(p['source'],
        dict(law=job['law'], reference_length=c['reference_length']))
    sim.config.dt = job['dt']
    sim.step_number = elapsed_steps(c['origin'], job['dt'])
    sim.host.step_number = sim.step_number
    sim.config.steps = sim.step_number + elapsed_steps(c['duration'], job['dt'])
    sim.config.save_every = elapsed_steps(c['sample_interval'], job['dt'])
    sim.config.validate()
    u = torch.tensor(job['initial'], dtype=torch.float64, device=sim.device)
    if job['start'] == 'inherited':
        if not torch.equal(u, torch.stack((sim.activator, sim.inhibitor))):
            raise ValueError('Inherited chemistry changed')
    elif job['start'] == 'uniform_probe':
        sim.activator, sim.inhibitor = u[0].clone(), u[1].clone()
        sim.chemical_correction.zero_()  # intentional chemistry reset only
    else:
        raise ValueError('Unknown initial preparation')
    # Actual GPU geometry must reproduce the previously accepted frozen graph.
    delta = sim.matrices()[1].cpu().numpy()
    expected = np.asarray(job['initial_delta'])
    error = float(np.linalg.norm(delta-expected)/np.linalg.norm(expected))
    if error > 1e-10:
        raise ValueError('Initial operator differs from accepted frozen reference')
    return sim


def compare_prefix(sim, cpu):
    gp = sim.phi.cpu().numpy(); gc = sim.phase_carry.cpu().numpy()
    gu = torch.stack((sim.activator, sim.inhibitor)).cpu().numpy()
    cu = np.stack((cpu.activator, cpu.inhibitor))
    gv = sim.geometry[:, 0].cpu().numpy(); cv = cpu.volumes()
    gd = sim.matrices()[1].cpu().numpy(); cd = cpu.signaling_graph(cpu.contacts()[0]).delta
    return dict(phase_abs_max=float(abs(gp-cpu.phi).max()),
        effective_phase_abs_max=float(abs(gp.astype(float)+gc-cpu.phi.astype(float)-cpu.phase_carry).max()),
        chemical_log_max=float(abs(np.log(gu/cu)).max()),
        polarity_abs_max=float(abs(sim.polarity.cpu().numpy()-cpu.polarity).max()),
        relative_volume_max=float(abs(gv/cv-1).max()),
        relative_transport_max=float(np.linalg.norm(gd-cd)/max(np.linalg.norm(cd), 1e-300)))


def qualify(root, job, p):
    folder = root/job['key']; folder.mkdir()
    began = time.monotonic(); sim = start(job, p)
    sim.checkpoint(folder/'prepared.npz')
    cpu = reference(folder/'prepared.npz'); cpu.__class__ = ContactTransportReference
    cpu.transport_spec = dict(sim.transport_spec)
    clone = ContactTransportGpu.restore(folder/'prepared.npz'); exact(sim, clone)
    errors = dict.fromkeys(p['prefix_limits'], 0.)
    for k in range(p['config']['prefix_steps'] + 1):
        if k:
            sim.step(); cpu.step(); clone.step(); exact(sim, clone)
        # Both constructors must leave the independent polarity graph untouched.
        baseline = DevelopmentGpu.matrices(sim)
        candidate = sim.matrices()
        if not torch.equal(baseline[2], candidate[2]):
            raise ValueError('Transport changed the polarity alignment graph')
        if not torch.equal(baseline[3] > 0, candidate[3] > 0):
            raise ValueError('Transport changed the retained contact mask')
        current = compare_prefix(sim, cpu)
        for name, value in current.items():
            errors[name] = max(errors[name], value)
        record(folder/'prefix-progress.json', dict(steps=k, errors=errors, seconds=time.monotonic()-began))
        if any(value > p['prefix_limits'][name] for name, value in errors.items()):
            raise FloatingPointError('Actual-start CPU/GPU prefix failed')
    report = dict(passed=True, job=job['key'], errors=errors, exact_restart_steps=p['config']['prefix_steps'],
        polarity_graph_unchanged=True, contact_mask_unchanged=True, seconds=time.monotonic()-began,
        prepared_sha256=digest(folder/'prepared.npz'), protocol_sha256=digest(root/'protocol.json'))
    record(folder/'prefix.json', report)
    del sim, clone, cpu
    torch.cuda.empty_cache()
    return report


def observation(sim, elapsed, p):
    h = row(sim, True)
    h.update(elapsed=elapsed, parents=sim.host.parents.tolist())
    v = np.array(h['volumes']); delta = np.array(h['delta'])
    g = v[:, None]*delta; np.fill_diagonal(g, 0.)
    tr = conservative_transport(g, v)
    h['uniform_spectrum'] = spectrum(tr, dict(beta=2., da=.02, db=.55))
    h['conductance_sum'] = float(g.sum()/2)
    residual = max(float(abs(v@delta).max()), float(abs(delta.sum(1)).max()))
    if residual > 1e-10 or np.linalg.norm(tr.delta.toarray()-delta) > 1e-10:
        raise FloatingPointError('Transport conservation failed')
    h['transport_conservation_residual'] = residual
    if h['boundary_occupancy'] >= p['physical_limits']['boundary_max']:
        raise FloatingPointError('Boundary clearance failed')
    if any(x != 1 for x in h['nondividing_components']) or h['dividing_ids']:
        raise FloatingPointError('Cell integrity or mature restriction failed')
    return h


def run_path(root, job, p):
    folder = root/job['key']; c = p['config']
    prefix = read(folder/'prefix.json')
    if not prefix['passed'] or digest(folder/'prepared.npz') != prefix['prepared_sha256']:
        raise ValueError('Prepared qualification state changed')
    if (folder/'history.json').exists() or (folder/'failure.json').exists():
        raise FileExistsError('A path already started; retain it and review before resuming')
    sim = ContactTransportGpu.restore(folder/'prepared.npz')
    initial = invariant(sim); first_step = sim.step_number
    history = []; began = time.monotonic(); clone = None; restart_passed = False
    n = elapsed_steps(c['duration'], job['dt'])
    every = elapsed_steps(c['sample_interval'], job['dt'])
    maxima = dict(max_volume_error=0., min_radius=1e100, max_clipping=0., dilution_amount_error=0.)
    try:
        for k in range(n+1):
            if sim.step_number != first_step+k or sim.time != (first_step+k)*job['dt']:
                raise ValueError('Physical clock drift')
            audit = sim.audit()
            for name, value in audit.items():
                maxima[name] = min(maxima[name], value) if name == 'min_radius' else max(maxima[name], value)
            if not path_quality(audit, p['physical_limits']):
                raise FloatingPointError('Physical quality gate failed')
            if k % every == 0:
                if invariant(sim) != initial:
                    raise ValueError('Lineage or random state changed')
                history.append(observation(sim, k*job['dt'], p))
                record(folder/'history.json', history)
                record(folder/'progress.json', dict(elapsed=k*job['dt'], horizon=c['duration'],
                    seconds=time.monotonic()-began, updated_utc=now(), audit=maxima))
            if k == elapsed_steps(c['restart_elapsed'], job['dt']):
                sim.checkpoint(folder/'restart.npz')
                clone = ContactTransportGpu.restore(folder/'restart.npz'); exact(sim, clone)
                remaining = c['prefix_steps']
            if k == n:
                break
            sim.step()
            if clone is not None:
                clone.step(); exact(sim, clone); remaining -= 1
                if clone.transport_spec != sim.transport_spec:
                    raise ValueError('Transport restart drift')
                if not remaining:
                    del clone; clone = None; restart_passed = True
        if not restart_passed:
            raise ValueError('Midrun restart not checked')
        sim.checkpoint(folder/'final.npz')
        states = np.array([h['chemistry'] for h in history]).reshape(len(history), -1)
        times = np.array([h['elapsed'] for h in history])
        outcomes = trajectory_outcomes(times, states, c)
        report = dict(passed=True, job=job, protocol_sha256=digest(root/'protocol.json'),
            seconds=time.monotonic()-began, final_time=sim.time, audit=maxima,
            exact_midrun_restart_steps=c['prefix_steps'], outcomes=outcomes,
            evidence_sha256=pin(folder/name for name in ('prepared.npz','prefix.json','history.json','restart.npz','final.npz')))
        record(folder/'result.json', report)
        return report
    except BaseException as error:
        failure = dict(error=repr(error), seconds=time.monotonic()-began, physical_time=sim.time)
        try:
            sim.checkpoint(folder/'failure.npz')
        except Exception as save_error:
            failure['checkpoint_error'] = repr(save_error)
        record(folder/'failure.json', failure)
        raise
    finally:
        del sim, clone
        torch.cuda.empty_cache()


def check_pair(root, jobs, p):
    folders = [root/j['key'] for j in jobs]
    a, b = [read(f/'history.json') for f in folders]
    c = p['config']
    expected = np.arange(round(c['duration']/c['sample_interval'])+1)*c['sample_interval']
    for h in (a, b):
        if len(h) != len(expected):
            raise ValueError('Incomplete trajectory')
        np.testing.assert_allclose([r['elapsed'] for r in h], expected, atol=1e-10, rtol=0)
        np.testing.assert_allclose([r['time'] for r in h], expected+c['origin'], atol=1e-10, rtol=0)
    errors, unmatched = homologous_errors(a, b)
    with np.load(folders[0]/'final.npz') as x, np.load(folders[1]/'final.npz') as y:
        phase_error = float(abs(x['phi']-y['phi']).max())
        effective_error = float(abs(x['phi'].astype(float)+x['phase_carry']-
                                   y['phi'].astype(float)-y['phase_carry']).max())
    reports = [read(f/'result.json') for f in folders]
    outcomes_match = same_outcomes(*[r['outcomes'] for r in reports], c['onset_time_limit'])
    passed = (all(v <= p['homologous_limits'][k] for k, v in errors.items()) and outcomes_match
              and max(phase_error, effective_error) <= c['final_phase_limit'])
    result = dict(jobs=[j['key'] for j in jobs], errors=errors, unmatched=unmatched,
        phase_error=phase_error, effective_phase_error=effective_error,
        outcomes_match=outcomes_match, passed=bool(passed))
    record(root/(jobs[0]['law']+'_'+jobs[0]['start']+'-pair.json'), result)
    if not passed:
        raise FloatingPointError('Matched timestep pair failed; no automatic tolerance changes')
    return result


def run(root):
    root = Path(root); p = read(root/'protocol.json'); c = p['config']
    status = read(root/'status.json')
    if status['state'] != 'prepared' or status['protocol_sha256'] != digest(root/'protocol.json'):
        raise ValueError('A fresh registered protocol is required')
    if os.environ.get('CUDA_VISIBLE_DEVICES') != c['gpu_uuid']:
        raise ValueError('Wrong GPU selection')
    verify(p)
    torch.set_num_threads(1); torch.backends.cuda.matmul.allow_tf32 = False
    if provenance() != p['backend_provenance'] or adapter_provenance() != p['adapter_provenance']:
        raise ValueError('Backend drift')
    started = time.monotonic(); prefixes = []; reports = []; pairs = []
    with (root/'run.lock').open('w') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        try:
            for job in p['jobs']:
                record(root/'status.json', dict(state='qualifying', job=job['key'],
                    qualification_complete=len(prefixes), paths_complete=0, updated_utc=now()))
                prefixes.append(qualify(root, job, p))
            record(root/'qualification.json', dict(passed=True, prefixes=prefixes,
                protocol_sha256=digest(root/'protocol.json'), seconds=time.monotonic()-started,
                scope='Eight actual-start CPU/GPU prefixes and restart checks; full-horizon validation pending'))
            for i in range(0, len(p['jobs']), 2):
                for job in p['jobs'][i:i+2]:
                    record(root/'status.json', dict(state='running', job=job['key'],
                        qualification_complete=len(prefixes), paths_complete=len(reports),
                        total_paths=len(p['jobs']), updated_utc=now()))
                    reports.append(run_path(root, job, p))
                pairs.append(check_pair(root, p['jobs'][i:i+2], p))
            record(root/'summary.json', dict(passed=True, independent_review_pending=True,
                protocol_sha256=digest(root/'protocol.json'), paths=reports, timestep_pairs=pairs,
                independent_histories=1, new_histories=0, seconds=time.monotonic()-started))
            record(root/'status.json', dict(state='completed_pending_review', paths_complete=len(reports),
                qualification_complete=len(prefixes), updated_utc=now(), seconds=time.monotonic()-started))
        except BaseException as error:
            record(root/'status.json', dict(state='failed', error=repr(error),
                qualification_complete=len(prefixes), paths_complete=len(reports),
                updated_utc=now(), seconds=time.monotonic()-started))
            raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['prepare', 'run'])
    parser.add_argument('--config', type=Path, default=Path('docs/moving_contact_law_config.json'))
    parser.add_argument('--root', type=Path)
    args = parser.parse_args()
    if args.action == 'prepare':
        print(prepare(args.config))
    else:
        run(args.root or Path(read(args.config)['root']))


if __name__ == '__main__':
    main()
