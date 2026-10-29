"""One-generation inheritance assay, with staged gates and explicit controls."""
import argparse
from datetime import datetime, timezone
import fcntl
import gc
import json
import os
from pathlib import Path
import sys
import time
import traceback

import numpy as np
from scipy.integrate import solve_ivp
import torch

from .inheritance_gpu import InheritanceGpu, BACKEND, provenance
from .development_gpu import DevelopmentGpu
from .development_reference import ReferenceDevelopment
from .qualify_development_gpu import read, digest, pin, verify, reference, row, exact
from .moving_assays import record, compare_prefix
from .fresh_zygote_mature_clock_fix import elapsed_steps
from .optimized_mature_gpu import source_files


def now():
    return datetime.now(timezone.utc).isoformat()


class OriginalPilotGpu(DevelopmentGpu):
    """Original numerical kernels with the identical one-generation schedule."""
    numerical_backend = BACKEND

    def _complete_division(self, *args, **kwargs):
        super()._complete_division(*args, **kwargs)
        self.host.due[-2:] = np.inf


class OriginalPilotCpu(ReferenceDevelopment):
    def _complete(self, *args, **kwargs):
        super()._complete(*args, **kwargs)
        self.due[-2:] = np.inf


def configure(sim, job, c):
    host = getattr(sim, 'host', sim)
    sim.config.dt = job['dt']
    sim.config.max_cells = 16 if job['noise'] is None else 32
    sim.config.signal_partition_noise = 0. if job['noise'] is None else job['noise']
    sim.step_number = elapsed_steps(sim.time, job['dt'])
    host.step_number = sim.step_number
    sim.config.steps = elapsed_steps(c['origin']+c['duration'], job['dt'])
    sim.config.save_every = elapsed_steps(c['interval'], job['dt'])
    host.due[:] = np.inf
    if job['noise'] is not None:
        order = np.argsort(sim.ids)
        host.due[order] = c['origin']+c['first_division']+c['division_spacing']*np.arange(16)
    sim.config.validate()
    return sim


def start(job, p):
    sim = InheritanceGpu.from_development(p['source'])
    configure(sim, job, p['config'])
    sim.pilot = dict(job=job, source_mothers=p['mother_ids'], origin=p['config']['origin'],
                     generation=1, original_event_count=p['source_event_count'])
    return sim


def prepare(config_path):
    c = read(config_path)
    root = Path(c['root'])
    if root.exists():
        raise FileExistsError('Use a fresh pilot folder; existing evidence is retained')
    catalog = read(c['source_catalog'])
    source = next(s for s in catalog['sources'] if s['history'] == c['history'] and s['clock'] == 'fine')
    if digest(source['path']) != source['sha256']:
        raise ValueError('Accepted source hash mismatch')
    with np.load(source['path'], allow_pickle=False) as z:
        meta = json.loads(str(z['metadata']))
        mothers = z['ids'].tolist()
        values = np.stack((z['activator'], z['inhibitor']))
        events = json.loads(str(z['event_audits']))
    if (len(mothers) != 16 or meta['time'] != c['origin'] or meta['divisions']
            or meta['config']['feedback'] or meta['config']['seed'] != c['history']):
        raise ValueError('Expected accepted mature feedback-off history')
    cfg = meta['config']
    if (cfg['signal_beta'], cfg['signal_da'], cfg['signal_dh'], cfg['signal_transport']) != (2., .02, .55, 'conservative'):
        raise ValueError('Frozen control requires the registered original kinetics and transport')
    if set(c['conditions']) != {'no_division', 'zero_noise', 'standard_noise'} or len(c['clocks']) != 2:
        raise ValueError('The registered pilot has three conditions and two clocks')
    parent = read(c['maintenance_protocol'])
    jobs = []
    for condition, noise in c['conditions'].items():
        for level, dt in c['clocks'].items():
            for t in (c['origin'], c['duration'], c['cleavage_deadline'], c['interval'],
                      c['active_probe'], c['first_division'], c['division_spacing'], c['checkpoint_interval']):
                elapsed_steps(t, dt)
            jobs.append(dict(key=f'h{c["history"]}_{condition}_{level}', condition=condition,
                             noise=noise, level=level, dt=dt))
    numerical = {Path(m.__file__).resolve() for name, m in sys.modules.items()
                 if name.startswith('embryo.') and getattr(m, '__file__', '').endswith('.py')}
    numerical.update(p.resolve() for p in source_files())
    numerical.update(Path('embryo', n).resolve() for n in
                     ('gpu_development_kernels.cu', 'native_mechanics.cpp', 'fast_mechanics.c'))
    numerical.add(Path('tests/test_inheritance_assays.py').resolve())
    inputs = [config_path, c['design'], c['source_catalog'], c['maintenance_protocol'], source['path']]
    p = dict(config=c, jobs=jobs, created_utc=now(), source=source['path'],
             source_checkpoint_sha256=source['sha256'], mother_ids=mothers,
             source_chemistry=values.tolist(), source_event_count=len(events),
             physical_limits=parent['physical_limits'], prefix_limits=parent['prefix_limits'],
             pair_limits=dict(chemical_log_max=.01, polarity_abs_max=.01, relative_volume_max=.005,
                              relative_transport_max=.01, whole_amount_relative_max=.005,
                              ancestor_chemical_log_max=.01, unmatched_observations_max=16,
                              cell_count_difference_max=1, event_time_max=.05, effective_phase_max=.02),
             source_sha256=pin(numerical), input_sha256=pin(inputs), backend_provenance=provenance(),
             independent_histories=1, new_histories=0, scientific_acceptance=False)
    root.mkdir(parents=True)
    record(root/'protocol.json', p)
    record(root/'status.json', dict(state='prepared', updated_utc=now(), paths_complete=0))
    return root


def ancestry(ids, parents, mothers, events):
    """Canonical labels survive differences in event ordering/assigned IDs."""
    original = set(mothers)
    child = {int(cell): (int(e['parent']), side) for e in events
             if e['parent'] in original for side, cell in enumerate(e['children'])}
    labels = []
    for cell, parent in zip(ids, parents):
        if cell in original:
            labels.append((int(cell), -1))
        elif cell in child and child[cell][0] == parent:
            labels.append(child[cell])
        else:
            raise ValueError('Unrecognized or extra generation in ancestry')
    if len(set(labels)) != len(labels):
        raise ValueError('Duplicate ancestry labels')
    return labels


def observe(sim, p):
    h = row(sim, True)
    h['elapsed'] = sim.time-p['config']['origin']
    h['parents'] = sim.host.parents.tolist()
    h['ancestry'] = ancestry(h['ids'], h['parents'], p['mother_ids'], sim.event_audits)
    if h['boundary_occupancy'] >= p['physical_limits']['boundary_max']:
        raise FloatingPointError('Boundary clearance failed')
    if any(x != 1 for x in h['nondividing_components']):
        raise FloatingPointError('Disconnected nondividing cell')
    v, d = np.asarray(h['volumes']), np.asarray(h['delta'])
    mass = v[:, None]*d
    residual = max(abs(v@d).max(), abs(d.sum(1)).max(), abs(mass-mass.T).max())
    h['transport_conservation_residual'] = float(residual)
    if residual > 1e-10:
        raise FloatingPointError('Transport conservation failed')
    return h


def event_check(event, p):
    limits = p['physical_limits']
    for name, limit in [('amount_relative_jump', 'event_amount_jump_max'),
                        ('target_relative_jump', 'event_target_jump_max'),
                        ('volume_relative_jump', 'event_volume_jump_max'),
                        ('effective_occupancy_absolute_jump', 'event_occupancy_jump_max')]:
        if event[name] > limits[limit]:
            raise FloatingPointError('Abscission quality failed: '+name)
    if event['daughter_components'] != [1, 1] or event['parent'] not in p['mother_ids']:
        raise FloatingPointError('Invalid daughter connectivity or generation')


def probe(checkpoint, folder, tag, p, cpu_check=True):
    """Off-trajectory actual-state checks. Production reloads the saved start."""
    began = time.monotonic()
    sim = InheritanceGpu.restore(checkpoint)
    original = OriginalPilotGpu.restore(checkpoint)
    cpu = reference(checkpoint) if cpu_check else None
    if cpu is not None:
        cpu.__class__ = OriginalPilotCpu
    errors = dict.fromkeys(p['prefix_limits'], 0.)
    original_errors = dict.fromkeys(p['prefix_limits'], 0.)
    for k in range(p['config']['prefix_steps']+1):
        if k:
            sim.step(); original.step()
            if cpu is not None:
                cpu.step()
        if not np.array_equal(sim.ids, original.ids):
            raise FloatingPointError('Backend prefix crossed unmatched cleavage')
        # The existing comparison accepts a CPU-like object; avoid another
        # full GPU-to-host host clone for each spatial buffer.
        gu = torch.stack((sim.activator, sim.inhibitor))
        ou = torch.stack((original.activator, original.inhibitor))
        d, od = sim.matrices()[1], original.matrices()[1]
        current = dict(phase_abs_max=float((sim.phi-original.phi).abs().max()),
            effective_phase_abs_max=float((sim.phi.double()+sim.phase_carry-original.phi.double()-original.phase_carry).abs().max()),
            chemical_log_max=float(torch.log(gu/ou).abs().max()),
            polarity_abs_max=float((sim.polarity-original.polarity).abs().max()),
            relative_volume_max=float((sim.geometry[:, 0]/original.geometry[:, 0]-1).abs().max()),
            relative_transport_max=float(torch.linalg.norm(d-od)/torch.linalg.norm(od)))
        for key, value in current.items():
            original_errors[key] = max(original_errors[key], value)
        if cpu is not None:
            for key, value in compare_prefix(sim, cpu).items():
                errors[key] = max(errors[key], value)
        if any(max(errors[k], original_errors[k]) > limit for k, limit in p['prefix_limits'].items()):
            raise FloatingPointError('CPU/original-GPU actual-state prefix failed')
    del sim, original, cpu
    gc.collect(); torch.cuda.empty_cache()
    sim = InheritanceGpu.restore(checkpoint)
    clone = InheritanceGpu.restore(checkpoint)
    exact(sim, clone)
    for _ in range(p['config']['prefix_steps']):
        sim.step(); clone.step(); exact(sim, clone)
    result = dict(passed=True, cpu_checked=cpu_check, cpu_errors=errors,
                  original_gpu_errors=original_errors, exact_restart_steps=p['config']['prefix_steps'],
                  seconds=time.monotonic()-began, checkpoint_sha256=digest(checkpoint))
    record(folder/(tag+'-probe.json'), result)
    del sim, clone
    gc.collect(); torch.cuda.empty_cache()
    return result


def run_segment(root, job, p, end):
    folder = root/job['key']; folder.mkdir(exist_ok=True)
    c = p['config']; short = end == c['cleavage_deadline']
    path = folder/('short-result.json' if short else 'result.json')
    if path.exists():
        raise FileExistsError('Completed segment cannot be silently rerun')
    if short:
        sim = start(job, p)
        history = []
        maxima = dict(max_volume_error=0., min_radius=1e100, max_clipping=0., dilution_amount_error=0.)
        if job['condition'] == 'zero_noise':
            cp = folder/'initial.npz'; sim.checkpoint(cp)
            del sim; gc.collect(); torch.cuda.empty_cache()
            probe(cp, folder, 'initial', p)
            sim = InheritanceGpu.restore(cp)
    else:
        previous = read(folder/'short-result.json')
        if not previous['passed'] or digest(folder/'split.npz') != previous['checkpoint_sha256']:
            raise ValueError('Short segment not accepted or changed')
        sim = InheritanceGpu.restore(folder/'split.npz')
        history = read(folder/'history.json')
        maxima = previous['quality']
    seen = len(sim.event_audits)
    base_step = elapsed_steps(c['origin'], job['dt'])
    end_step = base_step+elapsed_steps(end, job['dt'])
    every = elapsed_steps(c['interval'], job['dt'])
    checkpoint_every = elapsed_steps(c['checkpoint_interval'], job['dt'])
    began = time.monotonic(); first_step = sim.step_number
    last_status = 0.
    initial_target = float(sim.target.sum())
    try:
        while True:
            elapsed_step = sim.step_number-base_step
            quality = sim.audit()
            if quality['dilution_amount_error'] > p['physical_limits']['dilution_amount_error_max']:
                raise FloatingPointError('Dilution conservation failed')
            for key in maxima:
                maxima[key] = min(maxima[key], quality[key]) if key == 'min_radius' else max(maxima[key], quality[key])
            if abs(float(sim.target.sum())/initial_target-1) > 2e-14:
                raise FloatingPointError('Target amount changed')
            for event in sim.event_audits[seen:]:
                event_check(event, p)
            seen = len(sim.event_audits)
            if elapsed_step % every == 0 and (not history or sim.time > history[-1]['time']+1e-9):
                history.append(observe(sim, p))
                record(folder/'history.json', history)
                record(folder/'events.json', sim.event_audits[p['source_event_count']:])
            seconds = time.monotonic()-began
            if seconds-last_status >= 30 or sim.step_number == end_step:
                report = dict(state='running', job=job['key'], stage_end=end,
                              elapsed=sim.time-c['origin'], cells=len(sim.ids),
                              active_divisions=len(sim.host.divisions), completed_divisions=len(sim.event_audits)-p['source_event_count'],
                              steps=sim.step_number-first_step, seconds=seconds, quality=maxima, updated_utc=now())
                record(folder/'progress.json', report); record(root/'status.json', report)
                last_status = seconds
            if sim.step_number == end_step:
                break
            if (short and job['condition'] == 'zero_noise'
                    and elapsed_step == elapsed_steps(c['active_probe'], job['dt'])):
                if not sim.host.divisions:
                    raise ValueError('Expected a live furrow for the registered probe')
                cp = folder/'active.npz'; sim.checkpoint(cp)
                del sim; gc.collect(); torch.cuda.empty_cache()
                probe(cp, folder, 'active', p)
                sim = InheritanceGpu.restore(cp)
            elif elapsed_step > 0 and elapsed_step % checkpoint_every == 0:
                sim.checkpoint(folder/'latest.npz')
                record(folder/'latest.json', dict(time=sim.time, observations=len(history), quality=maxima))
            sim.step()
        expected_count = 16 if job['noise'] is None else 32
        if len(sim.ids) != expected_count or sim.host.divisions:
            raise FloatingPointError('Cleavage deadline failed; do not force completion')
        if job['noise'] is not None and set(sim.host.parents) != set(p['mother_ids']):
            raise ValueError('Expected exactly one generation from every source mother')
        cp = folder/('split.npz' if short else 'final.npz')
        sim.checkpoint(cp)
        result = dict(passed=True, stage_end=end, cells=len(sim.ids), quality=maxima,
                      event_count=len(sim.event_audits)-p['source_event_count'],
                      seconds=time.monotonic()-began, checkpoint_sha256=digest(cp),
                      observations=len(history), protocol_sha256=digest(root/'protocol.json'))
        record(path, result)
        del sim; gc.collect(); torch.cuda.empty_cache()
        if short and job['condition'] == 'zero_noise':
            probe(cp, folder, 'postdivision', p)
        return result
    except BaseException:
        record(folder/'failure.json', dict(time=now(), stage_end=end, traceback=traceback.format_exc()))
        if 'sim' in locals():
            sim.checkpoint(folder/'failure.npz')
        raise


def ancestor_means(h, mothers):
    v = np.asarray(h['volumes']); u = np.asarray(h['chemistry'])
    family = np.array([x[0] for x in h['ancestry']])
    return np.stack([(u[:, family == m]@v[family == m])/v[family == m].sum() for m in mothers], axis=1)


def canonical(h):
    return sorted(range(len(h['ancestry'])), key=lambda i: tuple(h['ancestry'][i]))


def compare_histories(a, b, mothers):
    if len(a) != len(b):
        raise ValueError('Incomplete paired observation windows')
    names = ('chemical_log_max', 'polarity_abs_max', 'relative_volume_max', 'relative_transport_max',
             'whole_amount_relative_max', 'ancestor_chemical_log_max', 'cell_count_difference_max')
    errors = dict.fromkeys(names, 0.); unmatched = []
    for x, y in zip(a, b):
        if abs(x['time']-y['time']) > 1e-9:
            raise ValueError('Paired clocks differ')
        u, w = np.asarray(x['chemistry']), np.asarray(y['chemistry'])
        v, z = np.asarray(x['volumes']), np.asarray(y['volumes'])
        errors['whole_amount_relative_max'] = max(errors['whole_amount_relative_max'], float(abs((u@v)/(w@z)-1).max()))
        errors['ancestor_chemical_log_max'] = max(errors['ancestor_chemical_log_max'],
            float(abs(np.log(ancestor_means(x, mothers)/ancestor_means(y, mothers))).max()))
        errors['cell_count_difference_max'] = max(errors['cell_count_difference_max'], abs(len(v)-len(z)))
        ix, iy = canonical(x), canonical(y)
        if [tuple(x['ancestry'][i]) for i in ix] != [tuple(y['ancestry'][i]) for i in iy]:
            unmatched.append(x['time']); continue
        d = np.asarray(x['delta'])[np.ix_(ix, ix)]; e = np.asarray(y['delta'])[np.ix_(iy, iy)]
        current = dict(chemical_log_max=float(abs(np.log(u[:, ix]/w[:, iy])).max()),
                       polarity_abs_max=float(abs(np.asarray(x['polarity'])[ix]-np.asarray(y['polarity'])[iy]).max()),
                       relative_volume_max=float(abs(v[ix]/z[iy]-1).max()),
                       relative_transport_max=float(np.linalg.norm(d-e)/max(np.linalg.norm(e), 1e-300)))
        for key, value in current.items():
            errors[key] = max(errors[key], value)
    errors['unmatched_observations_max'] = len(unmatched)
    return errors, unmatched


def role_scores(history, cutoff):
    late = [h for h in history if h['elapsed'] >= cutoff-1e-9]
    labels = [tuple(x) for x in late[0]['ancestry']]
    if any([tuple(x) for x in h['ancestry']] != labels for h in late):
        raise ValueError('Late lineage correspondence changed')
    raw = np.array([np.log(h['chemistry'][0]) for h in late])
    scores = raw-raw.mean(axis=1, keepdims=True)
    return scores.mean(axis=0), scores, labels


def roles(scores, deadband):
    return np.where(scores > deadband, 1, np.where(scores < -deadband, -1, 0))


def inheritance_metrics(history, events, p):
    c = p['config']; mothers = p['mother_ids']
    source = np.log(np.asarray(p['source_chemistry'])[0]); source -= source.mean()
    score, series, labels = role_scores(history, c['duration']-c['late_window'])
    family = np.array([mothers.index(m) for m, side in labels])
    report = dict(ancestry=labels, source_scores=source.tolist(), late_scores=score.tolist(),
                  late_score_range=np.ptp(series, axis=0).tolist(),
                  late_log_contrast_mean=float(np.mean(np.std(series, axis=1))), deadbands={})
    prebirth = {}
    for e in events:
        values = np.log(np.asarray(e['chemistry_before'])[0]); values -= values.mean()
        prebirth[e['parent']] = float(values[e['ids_before'].index(e['parent'])])
    for deadband in c['deadbands']:
        initial, final = roles(source, deadband), roles(score, deadband)
        valid = initial[family] != 0
        retained = valid & (final == initial[family])
        group = {str(int(m)): dict(retained=int(retained[family == i].sum()),
                                  descendants=int((family == i).sum()),
                                  unresolved=int((final[family == i] == 0).sum())) for i, m in enumerate(mothers)}
        by_class = [float(np.mean(retained[initial[family] == sign]))
                    for sign in (-1, 1) if np.any(initial[family] == sign)]
        rng = np.random.default_rng(c['permutation_seed'])
        null = []
        for _ in range(c['permutations']):
            permuted = initial[rng.permutation(len(mothers))][family]
            null.append(np.mean((permuted != 0)&(final == permuted)))
        null = np.asarray(null)
        value = dict(source_resolved_descendants=int(valid.sum()), unresolved_descendants=int((final == 0).sum()),
                     retention_fraction=float(retained.mean()), balanced_retention=float(np.mean(by_class)),
                     source_roles=initial.tolist(), late_roles=final.tolist(), families=group,
                     ancestry_null_mean=float(null.mean()),
                     ancestry_permutation_upper_tail=float((1+(null >= retained.mean()).sum())/(1+len(null))))
        if prebirth:
            birth = roles(np.array([prebirth[m] for m, side in labels]), deadband)
            value['predivision_mother_retention_fraction'] = float(np.mean((birth != 0) & (final == birth)))
        report['deadbands'][str(deadband)] = value
    if len(labels) == 32:
        h = history[-1]; v = np.asarray(h['volumes']); d = np.asarray(h['delta'])
        strength = v*(-np.diag(d))
        features = np.column_stack((np.log(v), np.log(np.maximum(strength, 1e-300))))
        features = (features-features.mean(0))/np.maximum(features.std(0), 1e-12)
        distances = ((features[:, None]-features[None, :])**2).sum(2)
        distances[family[:, None] == family[None, :]] = np.inf
        match = distances.argmin(1)
        sibling = np.array([np.flatnonzero((family == m)&(np.arange(len(family)) != i))[0] for i, m in enumerate(family)])
        report.update(matched_unrelated_indices=match.tolist(),
                      sibling_mean_squared_score_difference=float(np.mean((score-score[sibling])**2)),
                      matched_unrelated_mean_squared_score_difference=float(np.mean((score-score[match])**2)))
    return report


def pair_gate(root, condition, p, end):
    jobs = [j for j in p['jobs'] if j['condition'] == condition]
    histories = [read(root/j['key']/'history.json') for j in jobs]
    errors, unmatched = compare_histories(*histories, p['mother_ids'])
    events = [read(root/j['key']/'events.json') for j in jobs]
    ea, eb = ({e['parent']: e for e in ev} for ev in events)
    if set(ea) != set(eb):
        raise ValueError('Paired divisions differ')
    errors['event_time_max'] = max((abs(ea[m]['time']-eb[m]['time']) for m in ea), default=0.)
    filename = 'split.npz' if end == p['config']['cleavage_deadline'] else 'final.npz'
    with np.load(root/jobs[0]['key']/filename, allow_pickle=False) as a, np.load(root/jobs[1]['key']/filename, allow_pickle=False) as b:
        ma, mb = json.loads(str(a['metadata'])), json.loads(str(b['metadata']))
        for m in ea:
            if np.linalg.norm(np.asarray(ma['lineage'][m]['division_axis'])-mb['lineage'][m]['division_axis']) > .01:
                raise FloatingPointError('Paired cleavage axes differ')
        ia, ib = canonical(histories[0][-1]), canonical(histories[1][-1])
        # Stream cells to avoid several additional whole-stack float64 arrays.
        ap, ac, bp, bc = a['phi'], a['phase_carry'], b['phi'], b['phase_carry']
        errors['effective_phase_max'] = max(float(abs(ap[i].astype(float)+ac[i]-
                                                     bp[j].astype(float)-bc[j]).max())
                                             for i, j in zip(ia, ib))
    passed = all(errors[k] <= limit for k, limit in p['pair_limits'].items())
    if end == p['config']['duration']:
        scores = [role_scores(h, end-p['config']['late_window']) for h in histories]
        for deadband in p['config']['deadbands']:
            a = {tuple(label): int(role) for label, role in zip(scores[0][2], roles(scores[0][0], deadband))}
            b = {tuple(label): int(role) for label, role in zip(scores[1][2], roles(scores[1][0], deadband))}
            passed &= a == b
    result = dict(passed=bool(passed), errors=errors, unmatched_times=unmatched, condition=condition, end=end)
    record(root/f'pair-{condition}-{end:g}.json', result)
    if not passed:
        raise FloatingPointError('Inheritance timestep gate failed: '+condition)
    return result


def frozen_control(history, p):
    c = p['config']; start = next(h for h in history if abs(h['elapsed']-c['cleavage_deadline']) < 1e-9)
    initial = np.asarray(start['chemistry']); n = initial.shape[1]
    delta = np.asarray(start['delta']); times = np.arange(round((c['duration']-c['cleavage_deadline'])/c['interval'])+1)*c['interval']
    def rhs(t, state):
        y = np.exp(state.reshape(2, n)); a, b = y
        rate = np.array([a*a/b-a, 2*(a*a-b)])+np.array([.02, .55])[:, None]*(y@delta.T)
        return (rate/y).ravel()
    solutions = [solve_ivp(rhs, (0, times[-1]), np.log(initial).ravel(), method=method,
                           t_eval=times, rtol=1e-9, atol=1e-11) for method in ('DOP853', 'Radau')]
    if not all(s.success and s.y.shape == (2*n, len(times)) and np.isfinite(s.y).all() for s in solutions):
        raise FloatingPointError('Frozen control integration failed')
    error = float(abs(solutions[0].y-solutions[1].y).max())
    if error > 1e-5:
        raise FloatingPointError('Frozen solver disagreement')
    result = []
    for k, t in enumerate(times):
        h = dict(start, elapsed=float(c['cleavage_deadline']+t), time=float(c['origin']+c['cleavage_deadline']+t))
        h['chemistry'] = np.exp(solutions[0].y[:, k]).reshape(2, n).tolist()
        result.append(h)
    return result, dict(solver_log_error=error, methods=['DOP853', 'Radau'])


def assess(root, p):
    reports = {}
    for job in p['jobs']:
        folder = root/job['key']; history = read(folder/'history.json'); events = read(folder/'events.json')
        result = inheritance_metrics(history, events, p)
        if job['noise'] is not None:
            frozen, check = frozen_control(history, p)
            record(folder/'frozen-history.json', frozen)
            result['frozen_context'] = dict(check=check, metrics=inheritance_metrics(frozen, events, p))
        record(folder/'science.json', result); reports[job['key']] = result
    summary = dict(numerical_gates_passed=True, scientific_acceptance=False,
                   independent_histories=1, new_histories=0, automatic_assessment=reports,
                   scope='One existing history; chemical-state inheritance only; saved-evidence review required',
                   completed_utc=now(), protocol_sha256=digest(root/'protocol.json'))
    record(root/'summary.json', summary)
    return summary


def run(root):
    root = Path(root); p = read(root/'protocol.json')
    lock = (root/'coordinator.lock').open('a')
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    verify(p)
    if provenance() != p['backend_provenance']:
        raise ValueError('Backend changed since registration')
    if os.environ.get('CUDA_VISIBLE_DEVICES') != p['config']['gpu_uuid']:
        raise ValueError('Select the registered GPU UUID explicitly')
    if read(root/'status.json')['state'] != 'prepared':
        raise ValueError('Existing run requires an explicit recovery plan')
    torch.set_num_threads(1)
    record(root/'coordinator.json', dict(pid=os.getpid(), started_utc=now(), argv=sys.argv))
    try:
        # Qualify the new generation first, then matched noise and no-division controls.
        order = ['zero_noise', 'standard_noise', 'no_division']
        for condition in order:
            for job in [j for j in p['jobs'] if j['condition'] == condition]:
                run_segment(root, job, p, p['config']['cleavage_deadline'])
            pair_gate(root, condition, p, p['config']['cleavage_deadline'])
        verify(p)
        for condition in order:
            for job in [j for j in p['jobs'] if j['condition'] == condition]:
                run_segment(root, job, p, p['config']['duration'])
            pair_gate(root, condition, p, p['config']['duration'])
        verify(p)
        # At feedback off, noise must not alter mechanics. Match by ancestry.
        for level in p['config']['clocks']:
            selected = [next(j for j in p['jobs'] if j['condition'] == condition and j['level'] == level)
                        for condition in ('zero_noise', 'standard_noise')]
            a, b = [read(root/j['key']/'history.json') for j in selected]
            for x, y in zip(a, b):
                if x['ancestry'] != y['ancestry'] or not np.array_equal(x['volumes'], y['volumes']) or not np.array_equal(x['delta'], y['delta']):
                    raise FloatingPointError('Partition noise unexpectedly changed passive geometry')
        assess(root, p)
        record(root/'status.json', dict(state='complete_pending_review', paths_complete=len(p['jobs']), updated_utc=now()))
    except BaseException:
        record(root/'failure.json', dict(time=now(), traceback=traceback.format_exc()))
        record(root/'status.json', dict(state='failed', updated_utc=now(), failure=str(root/'failure.json')))
        raise


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('action', choices=['prepare', 'run'])
    parser.add_argument('path')
    args = parser.parse_args()
    if args.action == 'prepare':
        print(prepare(args.path))
    else:
        run(args.path)


if __name__ == '__main__':
    main()
