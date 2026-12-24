"""Intrinsic-noise formation assay on the published G/N/R/E circuit.

Identical cells, no imposed reception heterogeneity. Gene-product variables
G, N and R receive chemical-Langevin noise of system size ``omega``; ERK
activity and ligand stay deterministic. Three ligand contexts share the same
noise increments: one shared pool, a local ring, and a *clamped* control in
which every cell reads the noise-free shared ligand path, so cells do not
communicate. Euler-Maruyama at two paired step sizes. Exploratory model-unit
assay: omega is not calibrated to molecule numbers.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import time
import numpy as np

REPO = Path(__file__).resolve().parents[1]
CONTEXTS = ('well_mixed', 'local', 'clamped')


def hill(x, k, power):
    xp = x**power
    return xp/(k**power+xp)


def bounds(p):
    return np.array([(p['vsg1']+p['vsg2'])/p['kdg'], (p['vsn1']+p['vsn2'])/p['kdn']])


def cell_terms(p, G, N, R, E, S):
    """Production and loss of G, N, R and the net ERK rate, for arrays of cells."""
    pG = (p['vsg1']*hill(E, p['Kag1'], p['r'])+p['vsg2']*hill(G, p['Kag2'], p['s']))*(1-hill(N, p['Kig'], p['q']))
    pN = (p['vsn1']*(1-hill(E, p['Kin1'], p['u']))+p['vsn2']*hill(N, p['Kan'], p['v']))*(1-hill(G, p['Kin2'], p['w']))
    pR = p['vsfr2']*hill(G, p['Kafr'], 1)+p['vsfr1']*(1-hill(N, p['Kifr'], 1))
    dE = p['va']*R*S/(S+p['Kd'])*(1-E)/(p['Ka']+1-E)-p['vin']*E/(p['Ki']+E)
    return pG, p['kdg']*G, pN, p['kdn']*N, pR, p['kdfr']*R, dE


def ligand_production(l, N):
    return l['basal']+l['vsf']*hill(N, l['Kaf'], l['z'])


def ligand_rate(l, context, N, F, conductance):
    q = ligand_production(l, N)
    if context == 'well_mixed':
        return q.mean(-1, keepdims=True)-l['kdf']*F
    if context == 'local':
        return q-l['kdf']*F+conductance*(np.roll(F, 1, -1)+np.roll(F, -1, -1)-2*F)
    raise ValueError('The clamped context has no ligand equation')


def activity_bands(G, N, B):
    """0 N-dominant, 1 G-dominant, 2 coactive, 3 other; same cuts as formation_assay."""
    g, n = G/B[0], N/B[1]
    code = np.full(g.shape, 3, dtype=np.int8)
    code[(n >= .8) & (g <= .1)] = 0
    code[(g >= .8) & (n <= .1)] = 1
    code[(g >= .25) & (n >= .25)] = 2
    return code


class Population:
    """State arrays of shape (levels, contexts, populations, cells)."""
    def __init__(self, cfg, populations):
        self.cfg, self.p, self.l = cfg, cfg['parameters'], cfg['ligand_parameters']
        self.inv_omega = np.array([0. if w is None else 1./w for w in cfg['omega_levels']])[:, None, None, None]
        shape = (len(cfg['omega_levels']), len(CONTEXTS), populations, cfg['cells'])
        self.x = np.empty(shape+(4,))
        self.x[...] = cfg['initial_cell']
        self.F = np.full(shape, float(cfg['initial_ligand_concentration']))
        self.clips = 0

    def step(self, dt, xi):
        """One Euler-Maruyama step; xi has shape (populations, cells, 3), unit variance per unit time**0."""
        x, F = self.x, self.F
        G, N, R, E = (x[..., k] for k in range(4))
        pG, dG, pN, dN, pR, dR, dE = cell_terms(self.p, G, N, R, E, F)
        new = np.empty_like(x)
        for k, (prod, loss) in enumerate(((pG, dG), (pN, dN), (pR, dR))):
            new[..., k] = x[..., k]+(prod-loss)*dt+np.sqrt((prod+loss)*self.inv_omega*dt)*xi[..., k]
        new[..., 3] = E+dE*dt
        newF = np.empty_like(F)
        g = self.cfg['edge_conductance']
        newF[:, 0] = F[:, 0]+ligand_rate(self.l, 'well_mixed', N[:, 0], F[:, 0], g)*dt
        newF[:, 1] = F[:, 1]+ligand_rate(self.l, 'local', N[:, 1], F[:, 1], g)*dt
        newF[:, 2] = newF[0, 0]  # noise-free shared path, identical in every population
        self.clips += int((new[..., :3] < 0).sum()+(new[..., 3] < 0).sum()+(new[..., 3] > 1).sum())
        np.maximum(new, 0., out=new)
        np.minimum(new[..., 3], 1., out=new[..., 3])
        self.x, self.F = new, newF


def simulate(cfg, populations=None, progress=None):
    """Run fine and coarse resolutions on the same Brownian path. Returns arrays keyed by name."""
    P = cfg['populations'] if populations is None else populations
    dt, T, times = cfg['fine_step'], cfg['duration'], cfg['readout_times']
    steps = round(T/dt)
    if steps % 2 or abs(steps*dt-T) > 1e-9:
        raise ValueError('Duration must be an even number of fine steps')
    rng = np.random.Generator(np.random.PCG64(cfg['seed']))
    fine, coarse = Population(cfg, P), Population(cfg, P)
    B = bounds(cfg['parameters'])
    window = round(cfg['readout_window']/dt)
    marks = {round(t/dt): i for i, t in enumerate(times)}
    every = round(cfg['count_interval']/dt)
    shape = fine.F.shape
    out = dict(state=np.zeros((2, len(times))+shape+(4,)), window_GN=np.zeros((2, len(times))+shape+(2,)),
               ligand=np.zeros((2, len(times))+shape), count_times=[], N_counts=[], G_counts=[])
    acc = np.zeros((2,)+shape+(2,))
    held = None
    for k in range(1, steps+1):
        xi = rng.standard_normal((P, cfg['cells'], 3))
        fine.step(dt, xi)
        if k % 2:
            held = xi
        else:
            coarse.step(2*dt, (held+xi)/np.sqrt(2))
        nxt = min((m for m in marks if m >= k), default=None)
        if nxt is not None and nxt-k < window:
            acc[0] += fine.x[..., :2]
            if k % 2 == 0:
                acc[1] += 2*coarse.x[..., :2]
        if k in marks:
            i = marks[k]
            out['state'][0, i], out['state'][1, i] = fine.x, coarse.x
            out['ligand'][0, i], out['ligand'][1, i] = fine.F, coarse.F
            out['window_GN'][:, i] = acc/window
            acc[:] = 0
        if k % every == 0:
            code = activity_bands(fine.x[..., 0], fine.x[..., 1], B)
            out['count_times'].append(k*dt)
            out['N_counts'].append((code == 0).sum(-1))
            out['G_counts'].append((code == 1).sum(-1))
            if progress:
                progress(k*dt)
    out['count_times'] = np.array(out['count_times'])
    out['N_counts'] = np.array(out['N_counts'], dtype=np.int16)
    out['G_counts'] = np.array(out['G_counts'], dtype=np.int16)
    out['clips'] = np.array([fine.clips, coarse.clips])
    return out


def summarize(cfg, data):
    """Registered readouts. The replication unit is a population."""
    B = bounds(cfg['parameters'])
    n, P = cfg['cells'], data['state'].shape[4]
    codes = activity_bands(data['window_GN'][..., 0], data['window_GN'][..., 1], B)  # res,time,L,C,P,n
    counts = np.stack([(codes == k).sum(-1) for k in range(4)], -1)                    # res,time,L,C,P,4
    frac = counts.mean(-2)/n                                                           # res,time,L,C,4
    rng = np.random.Generator(np.random.PCG64(cfg['bootstrap_seed']))
    draws = rng.integers(0, P, (cfg['bootstrap_resamples'], P))
    last = len(cfg['readout_times'])-1
    rows = []
    for li, omega in enumerate(cfg['omega_levels']):
        for ci, context in enumerate(CONTEXTS):
            c = counts[0, :, li, ci]
            row = dict(omega=omega, context=context,
                       mean_band_fractions={str(t): frac[0, i, li, ci].tolist() for i, t in enumerate(cfg['readout_times'])},
                       populations_with_noncoactive=int((c[last, :, 2] < n).sum()),
                       N_count_mean=float(c[last, :, 0].mean()), N_count_variance=float(c[last, :, 0].var(ddof=1)),
                       N_fraction_change_first_to_last=float(frac[0, last, li, ci, 0]-frac[0, 0, li, ci, 0]),
                       cells_N_at_first_not_N_at_last=int(((codes[0, 0, li, ci] == 0) & (codes[0, last, li, ci] != 0)).sum()),
                       cells_N_at_first=int((codes[0, 0, li, ci] == 0).sum()),
                       fine_coarse_fraction_difference=float(np.abs(frac[0, :, li, ci]-frac[1, :, li, ci]).max()))
            if context != 'clamped':
                a, b = c[last, :, 0].astype(float), counts[0, last, li, 2, :, 0].astype(float)
                d = a-b
                va, vb = a[draws].var(1, ddof=1), b[draws].var(1, ddof=1)
                ok = vb > 0
                ratio = va[ok]/vb[ok]
                row['paired_N_count_minus_clamped'] = dict(mean=float(d.mean()), standard_error=float(d.std(ddof=1)/np.sqrt(P)))
                row['N_count_variance_ratio_to_clamped'] = dict(
                    value=float(a.var(ddof=1)/b.var(ddof=1)) if b.var(ddof=1) > 0 else None,
                    bootstrap_95=[float(np.quantile(ratio, .025)), float(np.quantile(ratio, .975))] if ok.sum() >= .9*len(ok) else None)
            rows.append(row)
    lim = cfg['limits']
    zero = data['state'][0, :, 0]
    checks = [dict(name='finite', value=float(not np.isfinite(data['state']).all()), limit=0.),
              dict(name='zero_noise_cell_spread', value=float(np.ptp(zero[:, :2], axis=(-3, -2)).max()), limit=lim['zero_noise_spread']),
              dict(name='zero_noise_clamped_equals_shared', value=float(np.abs(zero[:, 0]-zero[:, 2]).max()), limit=lim['zero_noise_spread']),
              dict(name='fine_coarse_band_fraction', value=float(np.abs(frac[0]-frac[1]).max()), limit=lim['fine_coarse_fraction'])]
    if 'deterministic_reference' in cfg:
        for ci, context in enumerate(CONTEXTS[:2]):
            ref = np.array(cfg['deterministic_reference'][context])
            checks.append(dict(name=f'deterministic_reference_{context}', limit=lim['deterministic_reference'],
                               value=float((np.abs(zero[0, ci, 0, 0, :2]-ref)/B).max())))
    for c in checks:
        c['passed'] = bool(c['value'] <= c['limit'])
    return dict(version=cfg['version'], populations=P, conditions=rows, checks=checks,
                clipped_updates=dict(fine=int(data['clips'][0]), coarse=int(data['clips'][1])),
                all_checks_pass=all(c['passed'] for c in checks))


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run(protocol, root):
    cfg = json.loads(Path(protocol).read_text())
    root = Path(root)
    root.mkdir(parents=True, exist_ok=False)
    (root/'source').mkdir()
    shutil.copy(protocol, root/'registration.json')
    shutil.copy(__file__, root/'source'/'noise_formation.py')
    started = time.perf_counter()
    data = simulate(cfg, progress=lambda t: (root/'progress.json').write_text(json.dumps(dict(time=t))) if round(t) % 20 == 0 else None)
    np.savez_compressed(root/'arrays.npz', **data)
    result = summarize(cfg, data)
    result.update(seconds=time.perf_counter()-started, protocol_sha256=digest(root/'registration.json'),
                  source_sha256=digest(root/'source'/'noise_formation.py'), arrays_sha256=digest(root/'arrays.npz'))
    (root/'result.json').write_text(json.dumps(result, indent=2)+'\n')
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protocol', default=str(REPO/'docs/noise_formation_protocol.json'))
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    r = run(args.protocol, args.output)
    print(json.dumps(dict(all_checks_pass=r['all_checks_pass'], seconds=r['seconds'])))
