"""Parameterized mature mechanics interventions with staged numerical gates."""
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
from scipy.sparse.csgraph import connected_components

from .mature_mechanics_gpu import MatureMechanicsGpu, provenance
from .development_gpu import DevelopmentGpu
from .optimized_mature_gpu import source_files
from .qualify_development_gpu import read, digest, pin, verify, reference, exact, row
from .qualify_repeated_development import homologous_errors, path_quality
from .fresh_zygote_mature_qualification import invariant
from .fresh_zygote_mature_clock_fix import elapsed_steps
from .moving_assays import record, compare_prefix
from .shape import axial_angle
from .mechanics_screen import moran


def now():
    return datetime.now(timezone.utc).isoformat()


def configure(sim, job, config):
    """Only clock/output settings and declared material coefficients change."""
    c = sim.config
    c.dt = job['dt']
    c.fate_tension, c.fate_adhesion, c.polarity_tension = job['contrasts']
    c.feedback = any(job['contrasts'])
    c.steps = elapsed_steps(config['origin']+config['duration'], c.dt)
    c.save_every = elapsed_steps(config['interval'], c.dt)
    c.validate()
    sim.step_number = elapsed_steps(sim.time, c.dt)
    host = getattr(sim, 'host', sim)
    host.step_number = sim.step_number
    host.attribute_mode = 'direct' if c.feedback else 'no_feedback'
    return sim


def start(job, config, original=False):
    cls = DevelopmentGpu if original else MatureMechanicsGpu
    loader = cls.restore if original else cls.from_development
    return configure(loader(job['source']), job, config)


def spatial_metrics(g, centers, scores):
    z = np.asarray(scores)-np.mean(scores)
    if z@z < 1e-24:
        return dict(moran=None, topology_moran=None, position_moment=None)
    support = (g > 0).astype(float)
    return dict(moran=float(moran(g, z)), topology_moran=float(moran(support, z)),
                position_moment=float(np.linalg.norm(z@centers)/np.sqrt(len(z)*(z@z))))


def stable_contact_changes(history, window, interval):
    """Edges newly present/absent for a whole window, relative to initial graph.

    Counts individual durable changes; does not assert paired T1 transitions.
    """
    first = np.asarray(history[0]['support'], bool)
    n = elapsed_steps(window, interval)+1
    gains = set()
    losses = set()
    for end in range(n, len(history)+1):
        block = np.array([h['support'] for h in history[end-n:end]], bool)
        gained = np.triu(block.all(0) & ~first, 1)
        lost = np.triu(~block.any(0) & first, 1)
        gains.update(tuple(map(int, edge)) for edge in np.argwhere(gained))
        losses.update(tuple(map(int, edge)) for edge in np.argwhere(lost))
    return dict(gained_edges=sorted(gains), lost_edges=sorted(losses),
                gain_count=len(gains), loss_count=len(losses))


def observation(sim, job, p):
    h = row(sim, True)
    h.update(elapsed=sim.time-p['config']['origin'], parents=sim.host.parents.tolist())
    sums = sim.union_partial.sum(dim=1).cpu().numpy()
    center = sums[1:4]/sums[0]
    cov = np.array([[sums[4], sums[7], sums[8]], [sums[7], sums[5], sums[9]],
                    [sums[8], sums[9], sums[6]]])/sums[0]-np.outer(center, center)
    values, vectors = np.linalg.eigh(cov)
    gap = float((values[-1]-values[-2])/values[-1])
    h.update(shape_covariance=cov.tolist(), eigenvalues=values.tolist(), long_axis_gap=gap,
             principal_axis=vectors[:, -1].tolist() if gap >= p['config']['axis_gap'] else None)
    w, _, _, g = sim.matrices()
    w, g = w.cpu().numpy(), g.cpu().numpy()
    delta, v = np.array(h['delta']), np.array(h['volumes'])
    residual = max(float(abs(v@delta).max()), float(abs(delta.sum(1)).max()))
    if residual > 1e-10 or not np.allclose(g, g.T, rtol=0, atol=1e-12):
        raise FloatingPointError('Transport conservation failed')
    h.update(raw_contacts=w.tolist(), support=(g > 0).tolist(), conductance_sum=float(g.sum()/2),
             conservation_residual=residual)
    centers = np.array(h['centers'])
    h['retained_scores'] = spatial_metrics(g, centers, np.array(job['scores']))
    h['current_scores'] = spatial_metrics(g, centers, np.log(h['chemistry'][0]))
    h['cutoff_topology'] = {}
    for cutoff in p['config']['diagnostic_cutoffs']:
        graph = ((w >= cutoff*w.max()) & (w > 0)).astype(float)
        h['cutoff_topology'][str(cutoff)] = dict(
            support=graph.astype(bool).tolist(),
            retained_moran=float(moran(graph, np.array(job['scores']))))
    if h['boundary_occupancy'] >= p['physical_limits']['boundary_max']:
        raise FloatingPointError('Boundary clearance failed')
    if any(x != 1 for x in h['nondividing_components']) or h['dividing_ids']:
        raise FloatingPointError('Cell integrity failed')
    if connected_components(g > 0, directed=False, return_labels=False) != 1:
        raise FloatingPointError('Contact network disconnected')
    if np.max(np.linalg.norm(h['polarity'], axis=1)) > 1+1e-12:
        raise FloatingPointError('Polarity bound failed')
    return h


def prepare(config_path):
    c = read(config_path)
    root = Path(c['root'])
    if root.exists():
        raise FileExistsError(root)
    screen = read(c['screen_assessment'])
    if not screen['local_screen_accepted']:
        raise ValueError('Accepted local mechanics screen required')
    sc = read(c['screen_config'])
    parent = read(c['maintenance_protocol'])
    inputs = [Path(config_path), Path(c['design']), Path(c['screen_assessment']),
              Path(c['screen_config']), Path(c['maintenance_protocol'])]
    jobs = []
    for history in c['histories']:
        source = next(s for s in sc['sources'] if s['history'] == history and s['clock'] == 'fine')
        path = Path(source['path'])
        if digest(path) != source['sha256']:
            raise ValueError('Accepted source hash mismatch')
        with np.load(path, allow_pickle=False) as z:
            meta = json.loads(str(z['metadata']))
            if meta['time'] != c['origin'] or meta['config']['feedback'] or meta['divisions']:
                raise ValueError('Expected mature feedback-off source')
            scores = np.log(z['activator']).tolist()
        inputs.append(path)
        for branch, contrasts in c['branches'].items():
            for level, dt in c['clocks'].items():
                for t in (c['origin'], c['duration'], c['short_duration'], c['interval']):
                    elapsed_steps(t, dt)
                jobs.append(dict(key=f'h{history}_{branch}_{level}', history=history, branch=branch,
                    level=level, dt=dt, contrasts=contrasts, source=str(path), source_sha256=source['sha256'], scores=scores))
    if len(jobs) != 24 or len(c['clocks']) != 2:
        raise ValueError('Expected three histories, four controls, two clocks')
    files = {Path(m.__file__).resolve() for name, m in sys.modules.items()
             if name.startswith('embryo.') and getattr(m, '__file__', '').endswith('.py')}
    files.update(p.resolve() for p in source_files())
    files.update(Path('embryo', n).resolve() for n in ('native_mechanics.cpp', 'fast_mechanics.c', 'gpu_development_kernels.cu'))
    files.update([Path(__file__).resolve(), Path('tests/test_mechanics_assays.py').resolve()])
    p = dict(config=c, jobs=jobs, created_utc=now(), physical_limits=parent['physical_limits'],
        prefix_limits=parent['prefix_limits'], homologous_limits=parent['homologous_limits'],
        backend_provenance=provenance(), input_sha256=pin(inputs), source_sha256=pin(files),
        independent_histories=3, new_histories=0)
    root.mkdir(parents=True)
    record(root/'protocol.json', p)
    record(root/'status.json', dict(state='prepared', protocol_sha256=digest(root/'protocol.json')))
    return root


def qualify(root, job, p):
    folder = root/job['key']
    folder.mkdir()
    began = time.monotonic()
    sim = start(job, p['config'])
    original = start(job, p['config'], original=True)
    cpu = configure(reference(job['source']), job, p['config'])
    initial = invariant(sim)
    # Restore/retime/switch material parameters without changing state arrays.
    for name in ('phi', 'activator', 'inhibitor', 'polarity', 'target', 'phase_carry', 'chemical_correction'):
        np.testing.assert_array_equal(getattr(sim, name).cpu().numpy(), getattr(cpu, name))
    errors = dict.fromkeys(p['prefix_limits'], 0.)
    baseline_errors = dict(phase=0., effective_phase=0., chemical_log=0., polarity=0.)
    for k in range(p['config']['prefix_steps']+1):
        if k:
            sim.step(); original.step(); cpu.step()
        for key, value in compare_prefix(sim, cpu).items():
            errors[key] = max(errors[key], value)
        log_ratio = torch.log(torch.stack((sim.activator, sim.inhibitor))/
                              torch.stack((original.activator, original.inhibitor)))
        current = dict(phase=float((sim.phi-original.phi).abs().max()),
            effective_phase=float((sim.phi.double()+sim.phase_carry-original.phi.double()-original.phase_carry).abs().max()),
            chemical_log=float(log_ratio.abs().max()),
            polarity=float((sim.polarity-original.polarity).abs().max()))
        for key, value in current.items():
            baseline_errors[key] = max(baseline_errors[key], value)
        if any(v > p['prefix_limits'][k] for k, v in errors.items()) or max(baseline_errors.values()) > 1e-5:
            raise FloatingPointError('Actual-start CPU/original-GPU prefix failed')
        sim.audit(); original.audit()
        if invariant(sim) != initial:
            raise ValueError('Unexpected mature lineage/RNG change')
    report = dict(passed=True, cpu_errors=errors, original_gpu_errors=baseline_errors,
        steps=p['config']['prefix_steps'], source_sha256=job['source_sha256'],
        preparation=dict(contrasts=job['contrasts'], dt=job['dt'], chemistry_reset=False, arrays_preserved=True),
        seconds=time.monotonic()-began)
    record(folder/'prefix.json', report)
    del sim, original, cpu
    torch.cuda.empty_cache()
    return report


def run_segment(root, job, p, end):
    folder = root/job['key']
    c = p['config']
    first = end == c['short_duration']
    if not read(folder/'prefix.json')['passed']:
        raise ValueError('Prefix qualification missing')
    history = [] if first else read(folder/'history.json')
    sim = start(job, c) if first else MatureMechanicsGpu.restore(folder/'short.npz')
    origin_step = elapsed_steps(c['origin'], job['dt'])
    if sim.step_number != origin_step+(0 if first else elapsed_steps(c['short_duration'], job['dt'])):
        raise ValueError('Segment starts at the wrong clock')
    initial = invariant(sim)
    initial_target = sim.target.clone()
    began = time.monotonic()
    # Include every audit key from the outset (projection is zero in mature cells).
    maxima = dict(sim.audit()) if first else read(folder/'short-result.json')['audit']
    if end < sim.time-c['origin']:
        raise ValueError('Cannot run backwards')
    end_step = origin_step+elapsed_steps(end, job['dt'])
    checkpoint = folder/('short.npz' if first else 'final.npz')
    result_path = folder/('short-result.json' if first else 'result.json')
    if result_path.exists() or checkpoint.exists():
        raise FileExistsError('Never overwrite a recorded segment')
    try:
        while True:
            audit = sim.audit()
            for key, value in audit.items():
                maxima[key] = min(maxima[key], value) if key == 'min_radius' else max(maxima[key], value)
            if not path_quality(audit, p['physical_limits']):
                raise FloatingPointError('Physical quality gate failed')
            if sim.step_number % cstep(c['interval'], job['dt']) == 0:
                if invariant(sim) != initial or not torch.equal(sim.target, initial_target):
                    raise ValueError('Mature lineage, target or random states changed')
                if not history or sim.time > history[-1]['time']+1e-10:
                    history.append(observation(sim, job, p))
                    record(folder/'history.json', history)
                record(folder/'progress.json', dict(elapsed=sim.time-c['origin'], segment_end=end,
                    horizon=c['duration'], seconds=time.monotonic()-began, updated_utc=now(), audit=maxima))
            if sim.step_number == end_step:
                break
            if sim.step_number > end_step or sim.time != sim.step_number*job['dt']:
                raise ValueError('Physical clock drift')
            sim.step()
        sim.checkpoint(checkpoint)
        # A replay probe beyond the saved endpoint never advances the scientific path.
        clone = MatureMechanicsGpu.restore(checkpoint)
        exact(sim, clone)
        for _ in range(c['prefix_steps']):
            sim.step(); clone.step(); exact(sim, clone)
            sim.audit(); clone.audit()
        report = dict(passed=True, job=job['key'], elapsed=end, audit=maxima,
            exact_restart_steps=c['prefix_steps'], seconds=time.monotonic()-began,
            checkpoint_sha256=digest(checkpoint), history_sha256=digest(folder/'history.json'),
            contact_changes=stable_contact_changes(history, c['contact_window'], c['interval']))
        record(result_path, report)
        return report
    except BaseException as error:
        failure = dict(error=repr(error), physical_time=sim.time, stage_end=end)
        try:
            sim.checkpoint(folder/'failure.npz')
        except Exception as save_error:
            failure['save_error'] = repr(save_error)
        record(folder/'failure.json', failure)
        raise
    finally:
        del sim
        if 'clone' in locals():
            del clone
        torch.cuda.empty_cache()


def cstep(value, dt):
    return elapsed_steps(value, dt)


def metric_pair(a, b):
    """Extra morphology/organization checks, beyond chemical state agreement."""
    out = dict(moran_max=0., position_moment_max=0., axis_relative_max=0., axis_angle_max=0.,
               support_mismatch_samples=0, axis_availability_mismatches=0)
    for x, y in zip(a, b):
        out['axis_relative_max'] = max(out['axis_relative_max'], abs(x['axis_ratio']/y['axis_ratio']-1))
        out['support_mismatch_samples'] += not np.array_equal(x['support'], y['support'])
        ax, ay = x['principal_axis'], y['principal_axis']
        out['axis_availability_mismatches'] += (ax is None) != (ay is None)
        if ax is not None and ay is not None:
            out['axis_angle_max'] = max(out['axis_angle_max'], axial_angle(ax, ay))
        for kind in ('retained_scores', 'current_scores'):
            for key, limit_key in [('moran', 'moran_max'), ('position_moment', 'position_moment_max')]:
                v, w = x[kind][key], y[kind][key]
                if (v is None) != (w is None):
                    raise ValueError('Unequal availability of chemical organization metric')
                if v is not None:
                    out[limit_key] = max(out[limit_key], abs(v-w))
    return {k: int(v) if isinstance(v, (int, np.integer)) else float(v) for k, v in out.items()}


def check_pair(root, jobs, p, end):
    folders = [root/j['key'] for j in jobs]
    histories = [read(f/'history.json') for f in folders]
    expected = np.arange(round(end/p['config']['interval'])+1)*p['config']['interval']
    for h in histories:
        if len(h) != len(expected):
            raise ValueError('Incomplete observation window')
        np.testing.assert_allclose([r['elapsed'] for r in h], expected, rtol=0, atol=1e-10)
    errors, unmatched = homologous_errors(*histories)
    metrics = metric_pair(*histories)
    name = 'short.npz' if end == p['config']['short_duration'] else 'final.npz'
    with np.load(folders[0]/name) as a, np.load(folders[1]/name) as b:
        phase = float(abs(a['phi'].astype(float)+a['phase_carry']-b['phi'].astype(float)-b['phase_carry']).max())
    passed = (all(v <= p['homologous_limits'][k] for k, v in errors.items())
              and all(v <= p['config']['metric_limits'][k] for k, v in metrics.items())
              and phase <= p['config']['phase_limit'])
    result = dict(passed=bool(passed), jobs=[j['key'] for j in jobs], elapsed=end,
                  errors=errors, organization_errors=metrics, effective_phase_error=phase, unmatched=unmatched)
    record(root/f"h{jobs[0]['history']}_{jobs[0]['branch']}-e{end:g}-pair.json", result)
    if not passed:
        raise FloatingPointError('Full-window timestep gate failed; no automatic tolerance change')
    return result


def science_summary(root, p):
    """Declared finite-window organization screens; final review still required."""
    c = p['config']
    rows = []
    fine = list(c['clocks'])[-1]
    for job in p['jobs']:
        if job['level'] != fine:
            continue
        history = read(root/job['key']/'history.json')
        control = read(root/f"h{job['history']}_passive_{fine}"/'history.json')
        pairs = [(x, y) for x, y in zip(history, control) if x['elapsed'] >= c['duration']-c['late_window']-1e-10]
        late = [x for x, _ in pairs]
        metrics = [x['retained_scores']['moran'] for x in late]
        changes = stable_contact_changes(history, c['contact_window'], c['interval'])
        shape_excess = min(x['axis_ratio']-y['axis_ratio'] for x, y in pairs)
        all_axes = all(x['principal_axis'] is not None for x in late)
        rotation = max(axial_angle(late[0]['principal_axis'], x['principal_axis']) for x in late) if all_axes else None
        ratios = np.array([x['axis_ratio'] for x in late])
        g = np.array(late[-1]['delta'])*np.array(late[-1]['volumes'])[:, None]
        np.fill_diagonal(g, 0)
        rng = np.random.default_rng(c['permutation_seed']+job['history'])
        scores = np.array(job['scores'])
        null = moran(g, np.array([rng.permutation(scores) for _ in range(c['permutations'])]))
        upper_p = float((1+np.count_nonzero(null >= metrics[-1]))/(1+len(null)))
        cutoffs_positive = all(x['cutoff_topology'][str(cut)]['retained_moran'] > 0
                               for x in late for cut in c['diagnostic_cutoffs'])
        clustering_excess = min(x['retained_scores']['moran']-y['retained_scores']['moran'] for x, y in pairs)
        sorting = (min(metrics) > 0 and clustering_excess >= .1 and cutoffs_positive
                   and upper_p <= .05 and changes['gain_count'] > 0 and changes['loss_count'] > 0)
        shape = (all_axes and rotation <= 15 and ratios.min() >= 1.2 and
                 np.ptp(ratios)/ratios.mean() <= .05 and shape_excess >= .05)
        rows.append(dict(history=job['history'], branch=job['branch'], late_window=[c['duration']-c['late_window'], c['duration']],
            final_retained_moran=metrics[-1], final_current_moran=late[-1]['current_scores']['moran'],
            minimum_late_retained_moran=min(metrics), minimum_clustering_excess=clustering_excess,
            final_permutation_upper_p=upper_p, contact_changes=changes,
            minimum_axis_excess=shape_excess, late_rotation_degrees=rotation,
            sorting_screen=bool(sorting), shape_screen=bool(shape)))
    return rows


def run(root):
    root = Path(root)
    p = read(root/'protocol.json'); c = p['config']
    if read(root/'status.json')['state'] != 'prepared':
        raise ValueError('Fresh registered run required; inspect failures before relaunch')
    if os.environ.get('CUDA_VISIBLE_DEVICES') != c['gpu_uuid']:
        raise ValueError('Wrong GPU')
    verify(p)
    if provenance() != p['backend_provenance']:
        raise ValueError('Backend changed')
    torch.set_num_threads(1)
    began = time.monotonic(); prefixes = []; results = []; pairs = []
    with (root/'run.lock').open('w') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        try:
            for job in p['jobs']:
                record(root/'status.json', dict(state='qualifying', job=job['key'],
                    prefixes_complete=len(prefixes), total_paths=len(p['jobs']), updated_utc=now()))
                print('Prefix', job['key'], flush=True)
                prefixes.append(qualify(root, job, p))
            record(root/'prefixes.json', dict(passed=True, results=prefixes))
            for end in (c['short_duration'], c['duration']):
                stage_results = []; stage_pairs = []
                for i in range(0, len(p['jobs']), 2):
                    for job in p['jobs'][i:i+2]:
                        record(root/'status.json', dict(state='short_screen' if end == c['short_duration'] else 'moving_test',
                            job=job['key'], stage_end=end, stage_paths_complete=len(stage_results),
                            stage_pairs_complete=len(stage_pairs), total_paths=len(p['jobs']),
                            prefixes_complete=len(prefixes), updated_utc=now(), seconds=time.monotonic()-began))
                        print('Run', end, job['key'], flush=True)
                        stage_results.append(run_segment(root, job, p, end))
                    stage_pairs.append(check_pair(root, p['jobs'][i:i+2], p, end))
                results.extend(stage_results); pairs.extend(stage_pairs)
                record(root/f'stage-e{end:g}.json', dict(passed=True, paths=stage_results, pairs=stage_pairs))
            summary = dict(passed=True, independent_review_pending=True, independent_histories=3,
                new_histories=0, prefixes=prefixes, paths=results, pairs=pairs,
                science=science_summary(root, p), seconds=time.monotonic()-began)
            record(root/'summary.json', summary)
            record(root/'status.json', dict(state='completed_pending_review', paths_complete=len(p['jobs']),
                updated_utc=now(), seconds=time.monotonic()-began))
        except BaseException as error:
            record(root/'status.json', dict(state='failed', error=repr(error),
                prefixes_complete=len(prefixes), segment_paths_complete=len(results),
                updated_utc=now(), seconds=time.monotonic()-began))
            raise


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['prepare', 'run'])
    parser.add_argument('--config', type=Path, default=Path('docs/moving_mechanics_config.json'))
    parser.add_argument('--root', type=Path)
    args = parser.parse_args()
    if args.action == 'prepare':
        print(prepare(args.config))
    else:
        run(args.root or read(args.config)['root'])
