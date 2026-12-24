"""Matched probe transplant with source replay or restored host secretion."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from multiprocessing import get_context
from pathlib import Path
import shutil
import time

import numpy as np

from benchmarks.stage_response.noise_enclosure_numerics import REPO, sha, write_json
from benchmarks.stage_response.noise_host_input_cross import reference_host
from embryo.noise_formation import activity_bands, bounds, cell_terms, ligand_production


def make_initial(cfg, parent, ref, probe):
    i = int(np.flatnonzero(ref['times'] == cfg['start_time'])[0])
    j = int(np.flatnonzero(probe['times'] == cfg['start_time'])[0])
    if not np.array_equal(probe['switch_state'], probe['state'][j]):
        raise ValueError('Parent switch continuity failed')
    result = {k: np.repeat(parent['ref_'+k][1:2], 3, axis=0) for k in ('alive', 'left', 'right')}
    result.update(x=np.repeat(ref['state'][i, 1:2], 3, axis=0),
                  F=np.repeat(ref['ligand'][i, 1:2], 3, axis=0),
                  sites=parent['sites'].copy(), ids=parent['ids'].copy())
    mask = np.zeros(result['F'].shape[1:], bool)
    for li in range(len(cfg['omega_levels'])):
        for q, h in enumerate(result['sites'][li, :, 0]):
            mask[li, :, q, h] = True
            result['x'][1:, li, :, q, h] = probe['state'][j, 2, li, :, q]
    result['host_mask'] = mask
    t = list(cfg['parent_readout_times']).index(cfg['start_time'])
    result['parent_window_GN'] = probe['window_GN'][t, 2].copy()
    return result


class FeedbackTissue:
    def __init__(self, cfg, initial, factor):
        self.cfg = cfg
        self.dt = cfg['fine_step']/factor
        self.x, self.F = initial['x'].copy(), initial['F'].copy()
        self.alive, self.left, self.right = (initial[k] for k in ('alive', 'left', 'right'))
        self.host_mask = initial['host_mask']
        self.reference = (self.F*self.alive).sum(-1)
        self.production = np.zeros(self.F.shape[:-1])
        self.loss = np.zeros_like(self.production)
        self.override = np.zeros_like(self.production)
        self.hits = np.zeros(self.x.shape, np.int64)
        self.correction = np.zeros_like(self.x)
        self.maximum_correction = np.zeros_like(self.x)
        self.steps = 0
        self.all_finite = True
        self.max_budget = self.max_transport = self.max_source_mapping = self.max_environment = 0.
        self.times = np.arange(cfg['start_time']+1, cfg['duration']+.5)
        self.samples = {round((t-cfg['start_time'])/self.dt): i for i, t in enumerate(self.times)}
        self.marks = {round((t-cfg['start_time'])/self.dt): i for i, t in enumerate(cfg['readout_times'])}
        self.window = round(cfg['readout_window']/self.dt)
        self.acc = np.zeros(self.x.shape[:-1]+(2,))
        self.out = dict(times=self.times, initial_state=self.x.copy(), initial_ligand=self.F.copy(),
                        alive=self.alive.copy(), left=self.left.copy(), right=self.right.copy(),
                        state=np.empty((len(self.times),)+self.x.shape),
                        ligand=np.empty((len(self.times),)+self.F.shape),
                        old_N=np.empty((len(self.times),)+self.F.shape),
                        old_F=np.empty((len(self.times),)+self.F.shape),
                        used_source=np.empty((len(self.times),)+self.F.shape),
                        production=np.empty((len(self.times),)+self.production.shape),
                        loss=np.empty((len(self.times),)+self.loss.shape),
                        override_amount=np.empty((len(self.times),)+self.override.shape),
                        window_GN=np.empty((len(self.marks),)+self.acc.shape))

    def step(self):
        p, l, dt = self.cfg['parameters'], self.cfg['ligand_parameters'], self.dt
        G, N, R, E = (self.x[..., k] for k in range(4))
        pg, dg, pn, dn, pr, dr, de = cell_terms(p, G, N, R, E, self.F)
        new = np.empty_like(self.x)
        for k, (prod, loss) in enumerate(((pg, dg), (pn, dn), (pr, dr))):
            new[..., k] = self.x[..., k]+(prod-loss)*dt
        new[..., 3] = E+de*dt
        raw = ligand_production(l, N)
        q = raw.copy()
        q[1] = np.where(self.host_mask, raw[0], raw[1])
        expected = raw.copy()
        expected[1] = np.where(self.host_mask, raw[0], raw[1])
        self.max_source_mapping = max(self.max_source_mapping, float(np.abs(q-expected).max()))
        exchange = self.cfg['edge_conductance']*(np.take_along_axis(self.F, self.left, -1)+np.take_along_axis(self.F, self.right, -1)-2*self.F)
        newF = self.F+(q-l['kdf']*self.F+exchange)*dt
        before = new.copy()
        np.maximum(new, 0., out=new)
        np.minimum(new[..., 3], 1., out=new[..., 3])
        self.hits += ((before < 0) | ((np.arange(4) == 3) & (before > 1))) & self.alive[..., None]
        delta = np.abs(new-before)*self.alive[..., None]
        self.correction += delta
        np.maximum(self.maximum_correction, delta, out=self.maximum_correction)
        self.production += (q*self.alive).sum(-1)*dt
        self.loss += (l['kdf']*self.F*self.alive).sum(-1)*dt
        self.override += ((q-raw)*self.alive).sum(-1)*dt
        residual = (newF*self.alive).sum(-1)-self.reference-self.production+self.loss
        scale = 1+self.reference+self.production+self.loss
        self.max_budget = max(self.max_budget, float((np.abs(residual)/scale).max()))
        self.max_transport = max(self.max_transport, float(np.abs((exchange*self.alive).sum(-1)).max()))
        self.max_environment = max(self.max_environment, float(np.abs(newF[1]-newF[0]).max()),
                                   float((np.abs(new[1]-new[0])*(~self.host_mask)[..., None]).max()))
        self.steps += 1
        self.all_finite &= bool(np.isfinite(new).all() and np.isfinite(newF).all())
        if self.steps in self.samples:
            i = self.samples[self.steps]
            self.out['state'][i], self.out['ligand'][i] = new, newF
            self.out['old_N'][i], self.out['old_F'][i], self.out['used_source'][i] = N, self.F, q
            self.out['production'][i], self.out['loss'][i], self.out['override_amount'][i] = self.production, self.loss, self.override
        self.x, self.F = new, newF
        mark = next((m for m in self.marks if m >= self.steps), None)
        if mark is not None and mark-self.steps < self.window:
            self.acc += new[..., :2]
        if self.steps in self.marks:
            self.out['window_GN'][self.marks[self.steps]] = self.acc/self.window
            self.acc.fill(0.)

    def finish(self):
        return dict(self.out, steps=np.array(self.steps), dt=np.array(self.dt), all_finite=np.array(self.all_finite),
                    reference_amount=self.reference, max_budget=np.array(self.max_budget), max_transport=np.array(self.max_transport),
                    max_source_mapping=np.array(self.max_source_mapping), max_environment=np.array(self.max_environment),
                    boundary_hits=self.hits, boundary_correction=self.correction, maximum_boundary_correction=self.maximum_correction)


def worker(cfg, root, name):
    root = Path(root)
    initial = dict(np.load(root/(name+'-initial.npz')))
    tissue = FeedbackTissue(cfg, initial, cfg['variants'][name]['factor'])
    count = round((cfg['duration']-cfg['start_time'])/tissue.dt)
    started = time.perf_counter()
    for k in range(1, count+1):
        tissue.step()
        if k % round(5/tissue.dt) == 0:
            write_json(root/(name+'-progress.json'), dict(phase='integrating', time=cfg['start_time']+k*tissue.dt,
                       fraction=k/count, complete=False, elapsed_seconds=time.perf_counter()-started))
    np.savez_compressed(root/(name+'.npz'), **tissue.finish())
    write_json(root/(name+'-progress.json'), dict(phase='complete', complete=True, elapsed_seconds=time.perf_counter()-started))


def contrast(cfg, values):
    d = (values[2]-values[1]).astype(float)
    mean, se = float(d.mean()), float(d.std(ddof=1)/np.sqrt(len(d)))
    return dict(mean=mean, standard_error=se, populations=len(d), criterion_met=abs(mean) >= cfg['limits']['mechanism_fraction'] and abs(mean) > cfg['limits']['mechanism_standard_errors']*se)


def metrics(cfg, initial, data):
    B = bounds(cfg['parameters'])
    host = reference_host(data['window_GN'].swapaxes(0, 1), initial['sites'], vector=True).swapaxes(0, 1)
    codes = activity_bands(host[..., 0], host[..., 1], B)
    initial_codes = activity_bands(initial['parent_window_GN'][..., 0], initial['parent_window_GN'][..., 1], B)
    eligible = initial_codes != 0
    rows = []
    for li, omega in enumerate(cfg['omega_levels']):
        times = {}
        for ti, t in enumerate(cfg['readout_times']):
            c = codes[ti, :, li]
            loss, gd = (c != 0).astype(int), (c == 1).astype(int)
            contrasts = {}
            retention = {}
            for bi, topology in enumerate(cfg['topologies']):
                contrasts[topology+'/G_dominant'] = contrast(cfg, gd[:, bi])
                contrasts[topology+'/outside_N'] = contrast(cfg, loss[:, bi])
                keep = eligible[li, bi]
                was_g = initial_codes[li, bi] == 1
                retention[topology] = dict(eligible=int(keep.sum()), band_counts=[np.bincount(c[b, bi, keep], minlength=4).tolist() for b in range(3)],
                                           G_eligible=int(was_g.sum()), G_start_band_counts=[np.bincount(c[b, bi, was_g], minlength=4).tolist() for b in range(3)])
            times[str(t)] = dict(host_codes=c.tolist(), host_loss=loss.mean(-1).tolist(), host_G=gd.mean(-1).tolist(),
                                mean_GN=(host[ti, :, li]/B).mean(-2).tolist(),
                                band_fractions=np.stack([(c == k).mean(-1) for k in range(4)], -1).tolist(),
                                contrasts=contrasts, parent_departure_subset=retention)
        rows.append(dict(omega=omega, times=times))
    return rows


def summarize(cfg, initials, outputs, parents):
    checks = []
    def check(name, value, limit):
        checks.append(dict(name=name, value=float(value), limit=float(limit), passed=bool(value <= limit)))
    rows = {name: metrics(cfg, initials[name], data) for name, data in outputs.items()}
    for name, data in outputs.items():
        initial, parent = initials[name], parents[name]
        invalid = not bool(data['all_finite']) or not all(np.isfinite(v).all() for v in data.values())
        invalid |= bool((data['state'] < 0).any() or (data['state'][..., 3] > 1).any() or (data['ligand'] < 0).any())
        check(name+'/physical', invalid, 0)
        same = all(np.array_equal(data[a], initial[b]) for a, b in [('initial_state', 'x'), ('initial_ligand', 'F'), ('left', 'left'), ('right', 'right'), ('alive', 'alive')])
        same &= all(np.array_equal(initial[k][1], initial[k][2]) for k in ('x', 'F', 'left', 'right', 'alive'))
        check(name+'/matched_start', not same, cfg['limits']['same_start'])
        for tag, key, limit in [('budget', 'max_budget', 'relative_ligand_budget'), ('transport', 'max_transport', 'transport_sum'),
                                ('source_mapping', 'max_source_mapping', 'source_mapping'), ('replay_environment', 'max_environment', 'replay_environment')]:
            check(name+'/'+tag, data[key], cfg['limits'][limit])
        sel = parent['reference']['times'] > cfg['start_time']
        gap = max(float(np.abs(data[k][:, 0]-parent['reference'][v][sel, 1]).max()) for k, v in [('state', 'state'), ('ligand', 'ligand')])
        check(name+'/native_replay', gap, cfg['limits']['parent_replay'])
        hh = reference_host(data['state'].swapaxes(0, 1), initial['sites'], vector=True).swapaxes(0, 1)
        gap = float(np.abs(hh[:, 1]-parent['probe']['state'][sel, 2]).max())
        for ti, t in enumerate(cfg['readout_times']):
            if t in cfg['parent_readout_times']:
                pi = cfg['parent_readout_times'].index(t)
                h = reference_host(data['window_GN'][ti], initial['sites'], vector=True)
                gap = max(gap, float(np.abs(h[1]-parent['probe']['window_GN'][pi, 2]).max()))
        check(name+'/source_replay_host', gap, cfg['limits']['parent_replay'])
    f = g = 0.
    decisions = 0
    details = []
    for a, b in zip(rows['h2'], rows['h4']):
        for t, x in a['times'].items():
            y = b['times'][t]
            for k in ('host_loss', 'host_G', 'band_fractions'):
                f = max(f, float(np.abs(np.array(x[k])-np.array(y[k])).max()))
            g = max(g, float(np.abs(np.array(x['mean_GN'])-np.array(y['mean_GN'])).max()))
            same = all(v['criterion_met'] == y['contrasts'][k]['criterion_met'] for k, v in x['contrasts'].items())
            decisions += not same
            details.append(dict(omega=a['omega'], time=t, contrast_decisions_agree=same,
                                individual_band_disagreements=(np.array(x['host_codes']) != np.array(y['host_codes'])).sum(-1).tolist()))
    check('timestep/fractions', f, cfg['limits']['fraction_difference'])
    check('timestep/mean_GN', g, cfg['limits']['mean_normalized_host_GN_difference'])
    check('timestep/contrast_decisions', decisions, cfg['limits']['contrast_decision_disagreement'])
    return dict(version=cfg['version'], complete=True, numerical_pass=all(c['passed'] for c in checks), checks=checks,
                rows=rows, timestep=dict(fraction_difference=f, mean_GN_difference=g, details=details),
                population_ids=initials['h2']['ids'].tolist(), new_developmental_histories=0)


def run(protocol, root):
    cfg = json.loads(Path(protocol).read_text())
    if cfg['branches'] != ['native_sham', 'source_replay', 'feedback_restored']:
        raise ValueError('Unsupported branch order')
    if not all(cfg['start_time'] < t <= cfg['duration'] for t in cfg['readout_times']):
        raise ValueError('Invalid readout clock')
    parent_root = Path(cfg['parent']['root'])
    for f, h in cfg['parent']['hashes'].items():
        if sha(parent_root/f) != h:
            raise ValueError('Changed parent '+f)
    if not json.loads((parent_root/'result.json').read_text())['numerical_pass']:
        raise ValueError('Unqualified parent')
    pcfg = json.loads((parent_root/'registration.json').read_text())
    if cfg['parent_readout_times'] != pcfg['readout_times'] or cfg['start_time'] != pcfg['switch_time']:
        raise ValueError('Parent clock mismatch')
    for k in ('parameters', 'ligand_parameters', 'fine_step', 'edge_conductance', 'omega_levels', 'topologies', 'variants'):
        if cfg[k] != pcfg[k]:
            raise ValueError('Changed inherited configuration '+k)
    parent = dict(np.load(parent_root/'initial.npz'))
    if len(parent['ids']) != cfg['subset_size']:
        raise ValueError('Wrong subset size')
    parents = {name: {kind: dict(np.load(parent_root/(name+'-'+kind+'.npz'))) for kind in ('reference', 'probe')} for name in cfg['variants']}
    initials = {name: make_initial(cfg, parent, pair['reference'], pair['probe']) for name, pair in parents.items()}
    root = Path(root)
    root.mkdir(parents=True, exist_ok=False)
    (root/'source').mkdir()
    shutil.copyfile(protocol, root/'registration.json')
    paths = [Path(__file__), Path(__file__).with_name('host_secretion_feedback_audit.py'), Path(__file__).with_name('host_secretion_feedback_execute.py'),
             Path(__file__).with_name('noise_host_input_cross.py'), Path(__file__).with_name('noise_enclosure_numerics.py')]
    paths += [REPO/'embryo'/f for f in ['noise_formation.py', 'noise_ring_enclosure.py', 'noise_ring_addition.py', 'noise_ring_removal.py', 'noise_removal.py']]
    hashes = {}
    for path in paths:
        shutil.copyfile(path, root/'source'/path.name)
        hashes[str(path.relative_to(REPO))] = sha(path)
    write_json(root/'sources.json', hashes)
    for name, initial in initials.items():
        np.savez_compressed(root/(name+'-initial.npz'), **initial)
    started = time.perf_counter()
    write_json(root/'progress.json', dict(phase='integrating', complete=False, workers=2))
    with ProcessPoolExecutor(max_workers=2, mp_context=get_context('spawn')) as pool:
        jobs = [pool.submit(worker, cfg, str(root), name) for name in cfg['variants']]
        for job in jobs:
            job.result()
    outputs = {name: dict(np.load(root/(name+'.npz'))) for name in cfg['variants']}
    result = summarize(cfg, initials, outputs, parents)
    result.update(elapsed_seconds=time.perf_counter()-started, protocol_sha256=sha(root/'registration.json'),
                  artifact_hashes={p.name: sha(p) for p in root.glob('*.npz')})
    write_json(root/'result.json', result)
    write_json(root/'progress.json', dict(phase='integration_complete_audit_pending', complete=False, elapsed_seconds=result['elapsed_seconds']))
    return result


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--protocol', default=str(REPO/'docs/host_secretion_feedback_protocol.json'))
    p.add_argument('--output', required=True)
    args = p.parse_args()
    print(json.dumps(run(args.protocol, args.output)['numerical_pass']))
