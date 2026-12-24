"""Bounded, common-start stochastic enclosure timestep/boundary check.

No formation reintegration or parameter search. Historical sources are unchanged.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import time

import numpy as np

from embryo.noise_formation import activity_bands, bounds, cell_terms, ligand_production
from embryo.noise_ring_enclosure import BRANCHES, placements, ring_with_insertions

REPO = Path(__file__).resolve().parents[2]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, value):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')
    tmp.replace(path)


def select_ids(sites, count):
    ids = np.flatnonzero((sites >= 0).all(-1).all(0))[:count]
    if len(ids) != count:
        raise ValueError('Insufficient jointly eligible preparations')
    return ids


def initial_state(cfg, parent, ids):
    n = cfg['cells']
    sites = parent['sites'][:, ids].copy()
    pre = parent['prep_state'][:, ids].copy()
    lig = parent['prep_ligand'][:, ids].copy()
    L, P = sites.shape[:2]
    x = np.empty((L, len(BRANCHES), P, n + 2, 4))
    F = np.empty(x.shape[:-1])
    x[..., :n, :] = pre[:, None]
    F[..., :n] = lig[:, None]
    x[..., n:, :] = pre[:, None, :, :2]
    F[..., n:] = lig[:, None, :, :2]
    alive = np.zeros(F.shape, dtype=bool)
    alive[..., :n] = True
    left = np.empty(F.shape, dtype=np.intp)
    right = np.empty_like(left)
    for li in range(L):
        for pi in range(P):
            s = dict(zip(('host', 'apart', 'coactive'), map(int, sites[li, pi])))
            for bi, name in enumerate(BRANCHES):
                after = placements(name, s, n)
                left[li, bi, pi], right[li, bi, pi] = ring_with_insertions(n, after)
                if after is not None:
                    donor = s['coactive'] if name.startswith('coactive') else s['host']
                    x[li, bi, pi, n:] = pre[li, pi, donor]
                    F[li, bi, pi, n:] = lig[li, pi, donor]
                    alive[li, bi, pi, n:] = True
    return dict(x=x, F=F, alive=alive, left=left, right=right, sites=sites,
                ids=ids.copy(), prep_state=pre, prep_ligand=lig)


def skip_normals(rng, steps, populations, cells):
    """Preserve the original stream without materializing its entire prefix."""
    for start in range(0, steps, 64):
        rng.standard_normal((min(64, steps - start), populations, cells, 3))


def bridge(base, eta):
    """Unit-variance normals for half/quarter steps on one Brownian path."""
    u = (base + eta[0]) / np.sqrt(2.)
    v = (base - eta[0]) / np.sqrt(2.)
    leaves = ((u + eta[1]) / np.sqrt(2.), (u - eta[1]) / np.sqrt(2.),
              (v + eta[2]) / np.sqrt(2.), (v - eta[2]) / np.sqrt(2.))
    return (u, v), leaves


class Evolution:
    def __init__(self, cfg, init, factor, boundary):
        self.cfg, self.factor, self.boundary = cfg, factor, boundary
        self.dt = cfg['fine_step'] / factor
        self.x, self.F = init['x'].copy(), init['F'].copy()
        self.alive, self.left, self.right = (init[k] for k in ('alive', 'left', 'right'))
        self.inv = (1. / np.array(cfg['omega_levels']))[:, None, None, None]
        shape = self.x.shape
        self.hits = np.zeros(shape, dtype=np.int64)
        self.correction = np.zeros(shape)
        self.max_correction = np.zeros(shape)
        self.production = np.zeros(shape[:-2])
        self.loss = np.zeros_like(self.production)
        self.reference = (self.F * self.alive).sum(-1)
        self.max_budget = self.max_transport = 0.
        self.min_ligand = float(self.F.min())
        self.all_finite = True
        self.steps = 0
        start, end = cfg['insertion_time'], cfg['duration']
        self.sample_steps = {round((t - start) / self.dt): i
                             for i, t in enumerate(np.arange(start + 1, end + .5))}
        self.marks = {round((t - start) / self.dt): i
                      for i, t in enumerate(cfg['readout_times'])}
        self.window_steps = round(cfg['readout_window'] / self.dt)
        self.acc = np.zeros(shape[:-1] + (2,))
        ns = len(self.sample_steps)
        self.out = dict(times=np.arange(start + 1, end + .5), initial_state=self.x.copy(),
                        initial_ligand=self.F.copy(), alive=self.alive.copy(),
                        left=self.left.copy(), right=self.right.copy(),
                        state=np.empty((ns,) + shape), ligand=np.empty((ns,) + shape[:-1]),
                        production=np.empty((ns,) + self.production.shape),
                        loss=np.empty((ns,) + self.production.shape),
                        window_GN=np.empty((len(self.marks),) + self.acc.shape))

    def step(self, xi):
        p, l, dt = self.cfg['parameters'], self.cfg['ligand_parameters'], self.dt
        x, F = self.x, self.F
        G, N, R, E = (x[..., k] for k in range(4))
        pG, dG, pN, dN, pR, dR, dE = cell_terms(p, G, N, R, E, F)
        new = np.empty_like(x)
        for k, (prod, loss) in enumerate(((pG, dG), (pN, dN), (pR, dR))):
            new[..., k] = x[..., k] + (prod - loss)*dt + np.sqrt((prod + loss)*self.inv*dt)*xi[..., k]
        new[..., 3] = E + dE*dt
        q = ligand_production(l, N)
        exchange = self.cfg['edge_conductance'] * (
            np.take_along_axis(F, self.left, -1) + np.take_along_axis(F, self.right, -1) - 2*F)
        newF = F + (q - l['kdf']*F + exchange)*dt
        before = new.copy()
        if self.boundary == 'reflect':
            new[..., :3] = np.abs(new[..., :3])
        elif self.boundary != 'clip':
            raise ValueError(self.boundary)
        np.maximum(new, 0., out=new)
        np.minimum(new[..., 3], 1., out=new[..., 3])
        delta = new - before
        self.hits += ((before < 0) | ((np.arange(4) == 3) & (before > 1))) & self.alive[..., None]
        self.correction += np.abs(delta) * self.alive[..., None]
        np.maximum(self.max_correction, np.abs(delta)*self.alive[..., None], out=self.max_correction)
        self.production += (q*self.alive).sum(-1)*dt
        self.loss += (l['kdf']*F*self.alive).sum(-1)*dt
        residual = (newF*self.alive).sum(-1) - self.reference - self.production + self.loss
        scale = 1 + self.reference + self.production + self.loss
        self.max_budget = max(self.max_budget, float(np.max(np.abs(residual)/scale)))
        self.max_transport = max(self.max_transport, float(np.abs((exchange*self.alive).sum(-1)).max()))
        self.min_ligand = min(self.min_ligand, float(newF.min()))
        self.all_finite &= bool(np.isfinite(new).all() and np.isfinite(newF).all())
        self.x, self.F = new, newF
        self.steps += 1
        mark = next((m for m in self.marks if m >= self.steps), None)
        if mark is not None and mark - self.steps < self.window_steps:
            self.acc += new[..., :2]
        if self.steps in self.marks:
            self.out['window_GN'][self.marks[self.steps]] = self.acc / self.window_steps
            self.acc.fill(0.)
        if self.steps in self.sample_steps:
            i = self.sample_steps[self.steps]
            self.out['state'][i], self.out['ligand'][i] = new, newF
            self.out['production'][i], self.out['loss'][i] = self.production, self.loss

    def finish(self):
        return dict(self.out, boundary_hits=self.hits, boundary_correction=self.correction,
                    maximum_boundary_correction=self.max_correction, reference_amount=self.reference,
                    steps=np.array(self.steps), dt=np.array(self.dt),
                    max_budget=np.array(self.max_budget), max_transport=np.array(self.max_transport),
                    min_ligand=np.array(self.min_ligand), all_finite=np.array(self.all_finite))


def metrics(cfg, init, data):
    B = bounds(cfg['parameters'])
    code = activity_bands(data['window_GN'][..., 0], data['window_GN'][..., 1], B)
    rows = []
    for li, omega in enumerate(cfg['omega_levels']):
        P = init['sites'].shape[1]
        h = init['sites'][li, :, 0]
        entries = {}
        for ti, t in enumerate(cfg['readout_times']):
            cc = code[ti, li]
            host_codes = cc[:, np.arange(P), h]
            host = data['window_GN'][ti, li][:, np.arange(P), h] / B
            loss = (host_codes != 0).mean(-1)
            fractions = np.stack([((cc == k)*init['alive'][li]).sum(-1) /
                                   init['alive'][li].sum(-1) for k in range(4)], -1).mean(1)
            entries[str(t)] = dict(host_loss=loss.tolist(), host_codes=host_codes.tolist(),
                                   host_mean_GN=host.mean(1).tolist(),
                                   population_band_fractions=fractions.tolist(),
                                   enclosed_minus_one_side=float(loss[1]-loss[2]))
        hits = data['boundary_hits'][li].sum((1, 2))
        opportunities = init['alive'][li].sum((1, 2))*int(data['steps'])
        rows.append(dict(omega=omega, times=entries,
                         boundary_hits=hits.tolist(),
                         boundary_hit_rates=(hits/opportunities[:, None]).tolist(),
                         boundary_correction=data['boundary_correction'][li].sum((1, 2)).tolist()))
    return rows


def compare_metrics(a, b):
    fraction = host = 0.
    disagreements = []
    for aa, bb in zip(a, b):
        for t, row in aa['times'].items():
            other = bb['times'][t]
            for key in ('host_loss', 'population_band_fractions'):
                fraction = max(fraction, float(np.max(np.abs(np.array(row[key])-np.array(other[key])))))
            host = max(host, float(np.max(np.abs(np.array(row['host_mean_GN'])-np.array(other['host_mean_GN'])))))
            disagreements.append(dict(omega=aa['omega'], time=t,
                                      host_loss_status_disagreements=((np.array(row['host_codes']) == 0) !=
                                                                      (np.array(other['host_codes']) == 0)).sum(-1).tolist()))
    return fraction, host, disagreements


def summarize(cfg, init, outputs, parent):
    rows = {name: metrics(cfg, init, d) for name, d in outputs.items()}
    checks = []
    def check(name, category, value, limit, lower=False):
        checks.append(dict(name=name, category=category, value=float(value), limit=float(limit),
                           comparison='>=' if lower else '<=',
                           passed=bool(value >= limit if lower else value <= limit)))
    lim = cfg['limits']
    for name, d in outputs.items():
        x, F = d['state'], d['ligand']
        invalid = (not bool(d['all_finite'])) or not all(np.isfinite(v).all() for v in d.values())
        invalid |= bool((x < 0).any() or (x[..., 3] > 1).any() or (F < 0).any())
        check(name+'/physical', 'numerical', invalid, 0)
        same = all(np.array_equal(d[k], init[v]) for k, v in
                   [('initial_state', 'x'), ('initial_ligand', 'F'), ('alive', 'alive'), ('left', 'left'), ('right', 'right')])
        check(name+'/common_start_map', 'numerical', not same, lim['fixed_start'])
        check(name+'/budget', 'numerical', d['max_budget'], lim['relative_ligand_budget'])
        check(name+'/transport', 'numerical', d['max_transport'], lim['transport_sum'])
    replay = outputs['clip_h']
    gap = 0.
    for ti, t in enumerate(cfg['readout_times']):
        si = round(t-cfg['insertion_time'])-1
        for key in ('state', 'ligand'):
            gap = max(gap, float(np.max(np.abs(replay[key][si] - parent[key][ti][:, :, init['ids']]))))
        gap = max(gap, float(np.max(np.abs(replay['window_GN'][ti] - parent['window_GN'][ti][:, :, init['ids']]))))
    check('parent_replay', 'numerical', gap, lim['parent_replay'])
    differences = {}
    for category, a, b in [('numerical', 'clip_h2', 'clip_h4'), ('boundary', 'clip_h4', 'reflect_h4')]:
        f, h, detail = compare_metrics(rows[a], rows[b])
        check(category+'/fractions', category, f, lim['fraction_difference'])
        check(category+'/mean_host_GN', category, h, lim['mean_normalized_host_GN_difference'])
        differences[category] = dict(fraction_difference=f, mean_host_GN_difference=h, paired_disagreements=detail)
    last = str(cfg['readout_times'][-1])
    for name, rr in rows.items():
        for row in rr:
            v = row['times'][last]
            check(f'{name}/{row["omega"]}/effect', 'effect', v['enclosed_minus_one_side'],
                  lim['minimum_enclosed_minus_one_side'], lower=True)
            check(f'{name}/{row["omega"]}/controls', 'effect', max(v['host_loss'][0], v['host_loss'][3]),
                  lim['maximum_control_host_loss'])
    return dict(version=cfg['version'], complete=True, population_ids=init['ids'].tolist(),
                rows=rows, comparisons=differences, checks=checks,
                numerical_pass=all(c['passed'] for c in checks if c['category']=='numerical'),
                boundary_sensitivity_pass=all(c['passed'] for c in checks if c['category']=='boundary'),
                effect_direction_pass=all(c['passed'] for c in checks if c['category']=='effect'),
                new_developmental_histories=0)


def run(protocol, root):
    cfg = json.loads(Path(protocol).read_text())
    parent_root = Path(cfg['parent']['root'])
    for name, expected in cfg['parent']['hashes'].items():
        if sha(parent_root/name) != expected:
            raise ValueError('Parent hash changed: '+name)
    parent = dict(np.load(parent_root/'fine.npz'))
    ids = select_ids(parent['sites'], cfg['subset_size'])
    init = initial_state(cfg, parent, ids)
    root = Path(root)
    root.mkdir(parents=True, exist_ok=False)
    (root/'source').mkdir()
    shutil.copyfile(protocol, root/'registration.json')
    source_paths = [Path(__file__), REPO/'embryo/noise_formation.py', REPO/'embryo/noise_ring_enclosure.py',
                    REPO/'embryo/noise_ring_addition.py', REPO/'embryo/noise_ring_removal.py', REPO/'embryo/noise_removal.py',
                    Path(__file__).with_name('noise_enclosure_numerics_audit.py'),
                    Path(__file__).with_name('noise_enclosure_numerics_execute.py')]
    source_hashes = {}
    for path in source_paths:
        shutil.copyfile(path, root/'source'/path.name)
        source_hashes[str(path.relative_to(REPO))] = sha(path)
    write_json(root/'sources.json', source_hashes)
    np.savez_compressed(root/'initial.npz', **init)
    started = time.perf_counter()
    write_json(root/'progress.json', dict(phase='skipping_original_rng_prefix', complete=False,
                                         population_ids=ids.tolist()))
    host_rng = np.random.Generator(np.random.PCG64(cfg['seed']))
    added_rng = np.random.Generator(np.random.PCG64(cfg['added_seed']))
    bridge_rng = np.random.Generator(np.random.PCG64(cfg['bridge_seed']))
    h = cfg['fine_step']
    skip_normals(host_rng, round(cfg['insertion_time']/h), cfg['populations'], cfg['cells'])
    variants = {name: Evolution(cfg, init, **spec) for name, spec in cfg['variants'].items()}
    steps = round((cfg['duration']-cfg['insertion_time'])/h)
    for k in range(1, steps+1):
        xi = np.concatenate([host_rng.standard_normal((cfg['populations'], cfg['cells'], 3)),
                             added_rng.standard_normal((cfg['populations'], 2, 3))], 1)[ids]
        halves, quarters = bridge(xi, bridge_rng.standard_normal((3, len(ids), cfg['cells']+2, 3)))
        variants['clip_h'].step(xi)
        for v in halves:
            variants['clip_h2'].step(v)
        for v in quarters:
            variants['clip_h4'].step(v)
            variants['reflect_h4'].step(v)
        if k % round(5/h) == 0:
            write_json(root/'progress.json', dict(phase='integrating', time=cfg['insertion_time']+k*h,
                                                 end=cfg['duration'], fraction=k/steps,
                                                 elapsed_seconds=time.perf_counter()-started, complete=False))
    outputs = {name: ev.finish() for name, ev in variants.items()}
    for name, d in outputs.items():
        np.savez_compressed(root/(name+'.npz'), **d)
    result = summarize(cfg, init, outputs, parent)
    result['elapsed_seconds'] = time.perf_counter()-started
    result['protocol_sha256'] = sha(root/'registration.json')
    result['artifact_hashes'] = {path.name: sha(path) for path in root.glob('*.npz')}
    write_json(root/'result.json', result)
    write_json(root/'progress.json', dict(phase='integration_complete_audit_pending', complete=True,
                                         elapsed_seconds=result['elapsed_seconds']))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protocol', default=str(REPO/'docs/noise_enclosure_numerics_protocol.json'))
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    result = run(args.protocol, args.output)
    print(json.dumps({k: result[k] for k in ('numerical_pass', 'boundary_sensitivity_pass', 'effect_direction_pass', 'elapsed_seconds')}))
