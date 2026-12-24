"""Fixed-midpoint, live-reference ligand windows; deterministic response probes."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from multiprocessing import get_context
from pathlib import Path
import shutil
import time

import numpy as np

from benchmarks.stage_response.noise_enclosure_numerics import REPO, bridge, sha, skip_normals, write_json
from benchmarks.stage_response.noise_host_input_cross import new_reference, reference_host
from embryo.noise_formation import activity_bands, bounds, cell_terms


def make_initial(cfg, parent):
    result = {k: parent[k].copy() for k in ('ref_x', 'ref_F', 'ref_alive', 'ref_left', 'ref_right', 'sites', 'ids')}
    host = reference_host(result['ref_x'], result['sites'], vector=True)
    if not np.array_equal(host[0], host[1]):
        raise ValueError('Reference host starts differ')
    result['probe_x'] = np.repeat(host[:1], len(cfg['schedules']), axis=0)
    return result


def signal_indices(step, switch_step):
    return np.array([0, 1, 0 if step < switch_step else 1, 1 if step < switch_step else 0])


class WindowProbe:
    def __init__(self, cfg, initial, factor):
        self.cfg = cfg
        self.dt = cfg['fine_step'] / factor
        self.switch_step = round((cfg['switch_time'] - cfg['insertion_time']) / self.dt)
        self.x = initial['probe_x'].copy()
        self.steps = 0
        self.all_finite = True
        self.max_prefix = 0.
        self.hits = np.zeros(self.x.shape, np.int64)
        self.correction = np.zeros_like(self.x)
        self.maximum_correction = np.zeros_like(self.x)
        self.samples = {round((t-cfg['insertion_time'])/self.dt): i
                        for i, t in enumerate(np.arange(cfg['insertion_time']+1, cfg['duration']+.5))}
        self.marks = {round((t-cfg['insertion_time'])/self.dt): i for i, t in enumerate(cfg['readout_times'])}
        self.window = round(cfg['readout_window']/self.dt)
        self.acc = np.zeros(self.x.shape[:-1]+(2,))
        self.out = dict(times=np.arange(cfg['insertion_time']+1, cfg['duration']+.5),
                        initial_state=self.x.copy(), state=np.empty((len(self.samples),)+self.x.shape),
                        input=np.empty((len(self.samples),)+self.x.shape[:-1]),
                        last_reference_input=np.empty((len(self.samples), 2)+self.x.shape[1:-1]),
                        last_step_input=np.empty((len(self.samples),)+self.x.shape[:-1]),
                        window_GN=np.empty((len(self.marks),)+self.acc.shape))

    def step(self, reference_signal):
        S = reference_signal[signal_indices(self.steps, self.switch_step)]
        if self.steps == self.switch_step:
            self.out['switch_state'] = self.x.copy()
            self.out['switch_input_before'] = reference_signal[signal_indices(self.steps-1, self.switch_step)].copy()
            self.out['switch_input_after'] = S.copy()
        p = self.cfg['parameters']
        G, N, R, E = (self.x[..., k] for k in range(4))
        pg, dg, pn, dn, pr, dr, de = cell_terms(p, G, N, R, E, S)
        new = np.empty_like(self.x)
        for k, (prod, loss) in enumerate(((pg, dg), (pn, dn), (pr, dr))):
            new[..., k] = self.x[..., k] + (prod-loss)*self.dt
        new[..., 3] = E+de*self.dt
        before = new.copy()
        np.maximum(new, 0., out=new)
        np.minimum(new[..., 3], 1., out=new[..., 3])
        self.hits += (before < 0) | ((np.arange(4) == 3) & (before > 1))
        delta = np.abs(new-before)
        self.correction += delta
        np.maximum(self.maximum_correction, delta, out=self.maximum_correction)
        self.x = new
        self.steps += 1
        self.all_finite &= bool(np.isfinite(new).all())
        if self.steps <= self.switch_step:
            self.max_prefix = max(self.max_prefix, float(np.abs(new[2]-new[0]).max()), float(np.abs(new[3]-new[1]).max()))
        mark = next((m for m in self.marks if m >= self.steps), None)
        if mark is not None and mark-self.steps < self.window:
            self.acc += new[..., :2]
        if self.steps in self.marks:
            self.out['window_GN'][self.marks[self.steps]] = self.acc/self.window
            self.acc.fill(0.)
        if self.steps in self.samples:
            i = self.samples[self.steps]
            self.out['state'][i] = new
            self.out['last_step_input'][i] = S
            self.out['last_reference_input'][i] = reference_signal

    def observe(self, reference_signal):
        if self.steps in self.samples:
            self.out['input'][self.samples[self.steps]] = reference_signal[signal_indices(self.steps, self.switch_step)]

    def finish(self):
        return dict(self.out, boundary_hits=self.hits, boundary_correction=self.correction,
                    maximum_boundary_correction=self.maximum_correction, steps=np.array(self.steps),
                    dt=np.array(self.dt), all_finite=np.array(self.all_finite), max_prefix=np.array(self.max_prefix))


def worker(cfg, root, name):
    root = Path(root)
    initial = dict(np.load(root/'initial.npz'))
    factor = cfg['variants'][name]['factor']
    ref = new_reference(cfg, initial, factor)
    probe = WindowProbe(cfg, initial, factor)
    host_rng = np.random.Generator(np.random.PCG64(cfg['seed']))
    added_rng = np.random.Generator(np.random.PCG64(cfg['added_seed']))
    bridges = np.random.Generator(np.random.PCG64(cfg['bridge_seed']))
    h = cfg['fine_step']
    started = time.perf_counter()
    write_json(root/(name+'-progress.json'), dict(phase='skipping_original_rng_prefix', complete=False))
    skip_normals(host_rng, round(cfg['insertion_time']/h), cfg['populations'], cfg['cells'])
    count = round((cfg['duration']-cfg['insertion_time'])/h)
    for k in range(1, count+1):
        xi = np.concatenate([host_rng.standard_normal((cfg['populations'], cfg['cells'], 3)),
                             added_rng.standard_normal((cfg['populations'], 2, 3))], 1)[initial['ids']]
        halves, quarters = bridge(xi, bridges.standard_normal((3, len(initial['ids']), cfg['cells']+2, 3)))
        for part in halves if factor == 2 else quarters:
            probe.step(reference_host(ref.F, initial['sites']))
            ref.step(part)
            probe.observe(reference_host(ref.F, initial['sites']))
        if k % round(5/h) == 0:
            write_json(root/(name+'-progress.json'), dict(phase='integrating', time=cfg['insertion_time']+k*h,
                       fraction=k/count, elapsed_seconds=time.perf_counter()-started, complete=False))
    np.savez_compressed(root/(name+'-reference.npz'), **ref.finish())
    np.savez_compressed(root/(name+'-probe.npz'), **probe.finish())
    write_json(root/(name+'-progress.json'), dict(phase='complete', complete=True, elapsed_seconds=time.perf_counter()-started))


def contrasts(cfg, loss):
    result = {}
    for bi, topology in enumerate(cfg['topologies']):
        for a, b in ((2, 1), (3, 1), (2, 0), (3, 0), (2, 3)):
            v = (loss[a, bi]-loss[b, bi]).astype(float)
            mean, se = float(v.mean()), float(v.std(ddof=1)/np.sqrt(len(v)))
            key = topology+'/'+cfg['schedules'][a]+'-minus-'+cfg['schedules'][b]
            result[key] = dict(mean=mean, standard_error=se, populations=len(v),
                               criterion_met=abs(mean) >= cfg['limits']['mechanism_fraction'] and
                               abs(mean) > cfg['limits']['mechanism_standard_errors']*se)
    return result


def metrics(cfg, probe):
    B = bounds(cfg['parameters'])
    codes = activity_bands(probe['window_GN'][..., 0], probe['window_GN'][..., 1], B)
    rows = []
    for li, omega in enumerate(cfg['omega_levels']):
        times = {}
        for ti, t in enumerate(cfg['readout_times']):
            c = codes[ti, :, li]
            loss = (c != 0).astype(int)
            times[str(t)] = dict(host_codes=c.tolist(), host_loss=loss.mean(-1).tolist(),
                                mean_GN=(probe['window_GN'][ti, :, li]/B).mean(-2).tolist(),
                                band_fractions=np.stack([(c == k).mean(-1) for k in range(4)], -1).tolist(),
                                contrasts=contrasts(cfg, loss))
        rows.append(dict(omega=omega, times=times))
    return rows


def summarize(cfg, initial, outputs, parents):
    checks = []
    def check(name, value, limit):
        checks.append(dict(name=name, value=float(value), limit=float(limit), passed=bool(value <= limit)))
    rows = {name: metrics(cfg, pair['probe']) for name, pair in outputs.items()}
    for name, pair in outputs.items():
        ref, probe = pair['reference'], pair['probe']
        invalid = not all(bool(z['all_finite']) and all(np.isfinite(v).all() for v in z.values()) for z in (ref, probe))
        invalid |= any((z['state'] < 0).any() or (z['state'][..., 3] > 1).any() for z in (ref, probe)) or bool((ref['ligand'] < 0).any())
        check(name+'/physical', invalid, 0)
        same = np.array_equal(probe['initial_state'], initial['probe_x']) and all(np.array_equal(ref[a], initial['ref_'+b])
                    for a, b in [('initial_state', 'x'), ('initial_ligand', 'F'), ('left', 'left'), ('right', 'right'), ('alive', 'alive')])
        check(name+'/same_start_map', not same, cfg['limits']['same_start'])
        check(name+'/prefix_sham', probe['max_prefix'], cfg['limits']['prefix_sham'])
        check(name+'/budget', ref['max_budget'], cfg['limits']['relative_ligand_budget'])
        check(name+'/transport', ref['max_transport'], cfg['limits']['transport_sum'])
        gap = max(float(np.abs(ref[k]-parents[name]['reference'][k]).max()) for k in ('state', 'ligand', 'window_GN'))
        check(name+'/reference_replay', gap, cfg['limits']['parent_replay'])
        gap = max(float(np.abs(probe[k][:, :2]-parents[name]['probe'][k][:, :, 1]).max()) for k in ('state', 'window_GN'))
        check(name+'/control_replay', gap, cfg['limits']['parent_replay'])
        mapping = 0.
        for i, t in enumerate(ref['times']):
            S = reference_host(ref['ligand'][i], initial['sites'])
            expected = S[signal_indices(round((t-cfg['insertion_time'])/float(probe['dt'])), round((cfg['switch_time']-cfg['insertion_time'])/float(probe['dt'])))]
            mapping = max(mapping, float(np.abs(probe['input'][i]-expected).max()))
        check(name+'/input_mapping', mapping, cfg['limits']['input_mapping'])
    f = g = 0.
    disagreements = 0
    details = []
    for a, b in zip(rows['h2'], rows['h4']):
        for t, x in a['times'].items():
            y = b['times'][t]
            for key in ('host_loss', 'band_fractions'):
                f = max(f, float(np.abs(np.array(x[key])-np.array(y[key])).max()))
            g = max(g, float(np.abs(np.array(x['mean_GN'])-np.array(y['mean_GN'])).max()))
            same = all(v['criterion_met'] == y['contrasts'][k]['criterion_met'] for k, v in x['contrasts'].items())
            disagreements += not same
            details.append(dict(omega=a['omega'], time=t, contrast_decisions_agree=same,
                                loss_status_disagreements=((np.array(x['host_codes']) == 0) != (np.array(y['host_codes']) == 0)).sum(-1).tolist()))
    check('timestep/fractions', f, cfg['limits']['fraction_difference'])
    check('timestep/mean_GN', g, cfg['limits']['mean_normalized_host_GN_difference'])
    check('timestep/contrast_decisions', disagreements, cfg['limits']['contrast_decision_disagreement'])
    return dict(version=cfg['version'], complete=True, numerical_pass=all(c['passed'] for c in checks),
                checks=checks, rows=rows, timestep=dict(fraction_difference=f, mean_GN_difference=g, details=details),
                population_ids=initial['ids'].tolist(), new_developmental_histories=0)


def validate(cfg):
    if cfg['schedules'] != ['full_noisy', 'noise_free', 'early_only', 'late_only']:
        raise ValueError('Unsupported schedule order')
    if cfg['host_noise'] != ['off']:
        raise ValueError('Window assay requires deterministic hosts')
    start, switch, end = (cfg[k] for k in ('insertion_time', 'switch_time', 'duration'))
    if not start < switch < end or switch-start != end-switch:
        raise ValueError('Require a fixed midpoint')
    for spec in cfg['variants'].values():
        dt = cfg['fine_step']/spec['factor']
        if spec['factor'] not in (2, 4) or not np.isclose((switch-start)/dt, round((switch-start)/dt), rtol=0, atol=1e-9):
            raise ValueError('Switch must align exactly with integration steps')


def run(protocol, root):
    cfg = json.loads(Path(protocol).read_text())
    validate(cfg)
    parent_root = Path(cfg['parent']['root'])
    for name, h in cfg['parent']['hashes'].items():
        if sha(parent_root/name) != h:
            raise ValueError('Changed parent '+name)
    parent = dict(np.load(parent_root/'initial.npz'))
    if len(parent['ids']) != cfg['subset_size']:
        raise ValueError('Wrong subset size')
    initial = make_initial(cfg, parent)
    root = Path(root)
    root.mkdir(parents=True, exist_ok=False)
    (root/'source').mkdir()
    shutil.copyfile(protocol, root/'registration.json')
    paths = [Path(__file__), Path(__file__).with_name('noise_input_window_audit.py'),
             Path(__file__).with_name('noise_input_window_execute.py'), Path(__file__).with_name('noise_host_input_cross.py'),
             Path(__file__).with_name('noise_enclosure_numerics.py')]
    paths += [REPO/'embryo'/f for f in ['noise_formation.py', 'noise_ring_enclosure.py', 'noise_ring_addition.py', 'noise_ring_removal.py', 'noise_removal.py']]
    hashes = {}
    for path in paths:
        shutil.copyfile(path, root/'source'/path.name)
        hashes[str(path.relative_to(REPO))] = sha(path)
    write_json(root/'sources.json', hashes)
    np.savez_compressed(root/'initial.npz', **initial)
    started = time.perf_counter()
    write_json(root/'progress.json', dict(phase='integrating', complete=False, workers=2, population_ids=initial['ids'].tolist()))
    with ProcessPoolExecutor(max_workers=2, mp_context=get_context('spawn')) as pool:
        jobs = [pool.submit(worker, cfg, str(root), name) for name in cfg['variants']]
        for job in jobs:
            job.result()
    outputs = {name: {kind: dict(np.load(root/(name+'-'+kind+'.npz'))) for kind in ('reference', 'probe')} for name in cfg['variants']}
    parents = {name: {kind: dict(np.load(parent_root/(name+'-'+kind+'.npz'))) for kind in ('reference', 'probe')} for name in cfg['variants']}
    result = summarize(cfg, initial, outputs, parents)
    result.update(elapsed_seconds=time.perf_counter()-started, protocol_sha256=sha(root/'registration.json'),
                  artifact_hashes={p.name: sha(p) for p in root.glob('*.npz')})
    write_json(root/'result.json', result)
    write_json(root/'progress.json', dict(phase='integration_complete_audit_pending', complete=False, elapsed_seconds=result['elapsed_seconds']))
    return result


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--protocol', default=str(REPO/'docs/noise_input_window_protocol.json'))
    p.add_argument('--output', required=True)
    args = p.parse_args()
    print(json.dumps(run(args.protocol, args.output)['numerical_pass']))
