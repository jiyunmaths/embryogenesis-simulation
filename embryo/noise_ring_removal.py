"""Removal and recovery under intrinsic noise on the local ring, following noise_removal.

Ring populations are prepared exactly as in noise-formation-v1 to the removal
time, then forked on the same noise increments into: untouched; all N-dominant
cells removed; the same number of coactive cells removed; N-dominant cells
removed with noise switched off. Each cell keeps its own unit ligand capacity.
A removed cell leaves with its ligand and the ring closes: the nearest living
cells on either side become neighbours through one edge of the usual
conductance. Exploratory model-unit assay.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import shutil
import time
import numpy as np
from .noise_formation import REPO, activity_bands, bounds, cell_terms, digest, ligand_production, ligand_rate
from .noise_removal import BRANCHES, choose_removed


def ring_neighbours(alive):
    """Indices of the nearest living cell on each side; a dead cell points at itself."""
    alive = np.asarray(alive, bool)
    n = alive.shape[-1]
    idx = np.broadcast_to(np.arange(n), alive.shape)
    out = []
    for sign in (-1, 1):
        nb, found = idx.copy(), ~alive
        for s in range(1, n):
            cand = (idx+sign*s) % n
            take = ~found & np.take_along_axis(alive, cand, -1)
            nb[take] = cand[take]
            found = found | take
        out.append(nb)
    return out


def step(cfg, x, F, ring, inv_omega, dt, xi):
    """Euler-Maruyama step. ring=None is the intact ring in the parent's arithmetic."""
    p, l, g = cfg['parameters'], cfg['ligand_parameters'], cfg['edge_conductance']
    G, N, R, E = (x[..., k] for k in range(4))
    pG, dG, pN, dN, pR, dR, dE = cell_terms(p, G, N, R, E, F)
    new = np.empty_like(x)
    for k, (prod, loss) in enumerate(((pG, dG), (pN, dN), (pR, dR))):
        new[..., k] = x[..., k]+(prod-loss)*dt+np.sqrt((prod+loss)*inv_omega*dt)*xi[..., k]
    new[..., 3] = E+dE*dt
    if ring is None:
        newF = F+ligand_rate(l, 'local', N, F, g)*dt
    else:
        left, right = ring
        newF = F+(ligand_production(l, N)-l['kdf']*F+g*(np.take_along_axis(F, left, -1)+np.take_along_axis(F, right, -1)-2*F))*dt
    np.maximum(new, 0., out=new)
    np.minimum(new[..., 3], 1., out=new[..., 3])
    return new, newF


def simulate(cfg, coarse=False, populations=None):
    P = cfg['populations'] if populations is None else populations
    n, fine_dt = cfg['cells'], cfg['fine_step']
    dt = fine_dt*(2 if coarse else 1)
    rng = np.random.Generator(np.random.PCG64(cfg['seed']))

    def increment():
        a = rng.standard_normal((P, n, 3))
        return (a+rng.standard_normal((P, n, 3)))/np.sqrt(2) if coarse else a

    B = bounds(cfg['parameters'])
    inv = np.array([1./w for w in cfg['omega_levels']])[:, None, None]          # L,P,n
    L, nb = len(inv), len(BRANCHES)
    x = np.empty((L, P, n, 4)); x[...] = cfg['initial_cell']
    F = np.full((L, P, n), float(cfg['initial_ligand_concentration']))
    t_remove, T, window = cfg['removal_time'], cfg['duration'], round(cfg['readout_window']/dt)
    k1 = round(t_remove/dt)
    acc = np.zeros((L, P, n, 2))
    for k in range(1, k1+1):
        x, F = step(cfg, x, F, None, inv, dt, increment())
        if k1-k < window:
            acc += x[..., :2]
    prep_state, prep_window, prep_ligand = x.copy(), acc/window, F.copy()
    codes0 = activity_bands(prep_window[..., 0], prep_window[..., 1], B)          # L,P,n
    removedN, removedC = choose_removed(codes0)
    alive = np.ones((L, nb, P, n), bool)
    alive[:, 1] = ~removedN; alive[:, 2] = ~removedC; alive[:, 3] = ~removedN
    ring = ring_neighbours(alive)
    noise = np.array([1., 1., 1., 0.])[None, :, None, None]*inv[:, None]
    x = np.repeat(x[:, None], nb, 1)
    F = np.repeat(F[:, None], nb, 1)
    marks = {round(t/dt): i for i, t in enumerate(cfg['readout_times'])}
    every = round(cfg['count_interval']/dt)
    out = dict(prep_state=prep_state, prep_window=prep_window, prep_ligand=prep_ligand, prep_codes=codes0, alive=alive,
               window_GN=np.zeros((len(marks), L, nb, P, n, 2)), state=np.zeros((len(marks), L, nb, P, n, 4)),
               ligand=np.zeros((len(marks), L, nb, P, n)), count_times=[], N_counts=[])
    acc = np.zeros((L, nb, P, n, 2))
    for k in range(k1+1, round(T/dt)+1):
        x, F = step(cfg, x, F, ring, noise, dt, increment())
        nxt = min(m for m in marks if m >= k)
        if nxt-k < window:
            acc += x[..., :2]
        if k in marks:
            i = marks[k]
            out['window_GN'][i], out['state'][i], out['ligand'][i] = acc/window, x, F
            acc[:] = 0
        if k % every == 0:
            code = activity_bands(x[..., 0], x[..., 1], B)
            out['count_times'].append(k*dt)
            out['N_counts'].append(((code == 0) & alive).sum(-1))
    out['count_times'] = np.array(out['count_times'])
    out['N_counts'] = np.array(out['N_counts'], dtype=np.int16)
    return out


def ring_distance(removed):
    """Smallest ring distance from each cell to a removed cell (n if none was removed)."""
    n = removed.shape[-1]
    d = np.full(removed.shape, n)
    for s in range(n//2, 0, -1):
        d[np.roll(removed, s, -1) | np.roll(removed, -s, -1)] = s
    d[removed] = 0
    return d


def _mean_se(v):
    v = np.asarray(v, float)
    return dict(mean=float(v.mean()) if len(v) else None, standard_error=float(v.std(ddof=1)/np.sqrt(len(v))) if len(v) > 1 else None, populations=int(len(v)))


def readouts(cfg, d):
    """Per-level registered readouts from one resolution. Unit: a population."""
    B, n = bounds(cfg['parameters']), cfg['cells']
    alive = d['alive']
    code = activity_bands(d['window_GN'][..., 0], d['window_GN'][..., 1], B)                         # time,L,B,P,n
    isN, isG = (code == 0) & alive[None], (code == 1) & alive[None]
    wasN, wasG = d['prep_codes'] == 0, d['prep_codes'] == 1                                         # L,P,n
    rows = []
    for li, omega in enumerate(cfg['omega_levels']):
        k = wasN[li].sum(-1)
        ok = (k >= 1) & (n-k >= cfg['minimum_survivors'])
        okc = ok & (alive[li, 2].sum(-1) == n-k)
        m = int(ok.sum())
        pairs = (wasN[li] & np.roll(wasN[li], 1, -1)).sum(-1)
        cand = ~wasN[li]                                           # survivors of N removal that could newly become N
        nrem = np.roll(wasN[li], 1, -1).astype(int)+np.roll(wasN[li], -1, -1)
        dist = ring_distance(wasN[li])
        adj, non = cand & (nrem > 0), cand & (nrem == 0)
        both = ok & (adj.sum(-1) > 0) & (non.sum(-1) > 0)
        row = dict(omega=omega, eligible_populations=m, coactive_control_populations=int(okc.sum()),
                   ineligible_no_N=int((k == 0).sum()), ineligible_few_survivors=int(((k > 0) & ~ok).sum()),
                   removed_N_total=int(k[ok].sum()), pre_removal_N_fraction=float(k[ok].mean()/n),
                   pre_removal_adjacent_N_pairs=dict(observed=int(pairs[ok].sum()), expected_if_random=float((k[ok]*(k[ok]-1)/(n-1)).sum())),
                   times={})
        for ti, t in enumerate(cfg['readout_times']):
            new = isN[ti, li, 1] & cand                             # removal branch
            same = isN[ti, li, 0] & cand                            # same cells, untouched
            off = isN[ti, li, 3] & cand
            newN, sameN = new.sum(-1)[ok], same.sum(-1)[ok]
            excess = newN-sameN
            target = (n-k[ok])*k[ok]/n
            ratio = newN/target

            def by(mask):
                sel = mask & ok[:, None]
                return dict(cells=int(sel.sum()), new_N=int((new & sel).sum()), untouched_new_N=int((same & sel).sum()), noise_off_new_N=int((off & sel).sum()))

            frac = lambda hit, mask: (hit & mask).sum(-1)[both]/mask.sum(-1)[both]
            cN = isN[ti, li, 2].sum(-1)[okc]
            candc = alive[li, 2] & ~wasN[li]
            row['times'][str(t)] = dict(
                new_N_total=int(newN.sum()), untouched_same_cells_new_N_total=int(sameN.sum()), noise_off_new_N_total=int(off.sum(-1)[ok].sum()),
                paired_excess=_mean_se(excess),
                recovery_ratio_mean=float(ratio.mean()), recovery_ratio_quartiles=[float(q) for q in np.quantile(ratio, [.25, .5, .75])],
                survivor_N_fraction_after_removal=float((newN/(n-k[ok])).mean()),
                untouched_N_fraction=float(isN[ti, li, 0].sum(-1)[ok].mean()/n),
                nearest_count_pass=int((np.abs(newN-target) <= .5).sum()), overshoot=int((newN-target > .5).sum()),
                populations_with_new_N=int((newN > 0).sum()),
                by_removed_neighbours={str(c): by(cand & (nrem == c)) for c in (0, 1, 2)},
                by_ring_distance={name: by(cand & sel) for name, sel in (('1', dist == 1), ('2', dist == 2), ('3_or_more', dist >= 3))},
                locality_adjacent_minus_nonadjacent=_mean_se(frac(new, adj)-frac(new, non)),
                locality_untouched_adjacent_minus_nonadjacent=_mean_se(frac(same, adj)-frac(same, non)),
                new_G_total=int((isG[ti, li, 1] & ~wasG[li]).sum(-1)[ok].sum()),
                untouched_same_cells_new_G_total=int((isG[ti, li, 0] & ~wasG[li] & cand).sum(-1)[ok].sum()),
                coactive_removal_original_N_lost=int((wasN[li] & ~isN[ti, li, 2]).sum(-1)[okc].sum()),
                coactive_removal_new_N_total=int((isN[ti, li, 2] & candc).sum(-1)[okc].sum()),
                coactive_removal_untouched_same_cells_new_N_total=int((isN[ti, li, 0] & candc).sum(-1)[okc].sum()),
                coactive_removal_N_fraction=float((cN/(n-k[okc])).mean()) if okc.any() else None,
                coactive_removal_untouched_N_fraction=float(isN[ti, li, 0].sum(-1)[okc].mean()/n) if okc.any() else None)
        rows.append(row)
    return rows


def summarize(cfg, fine, coarse, reference=None):
    rows, crows = readouts(cfg, fine), readouts(cfg, coarse)
    last = str(cfg['readout_times'][-1])
    lim = cfg['limits']
    gap = max(abs(a['times'][t][key]-b['times'][t][key]) for a, b in zip(rows, crows) for t in a['times']
              for key in ('survivor_N_fraction_after_removal', 'untouched_N_fraction', 'coactive_removal_N_fraction'))
    checks = [dict(name='finite', value=float(not (np.isfinite(fine['state']).all() and np.isfinite(coarse['state']).all())), limit=0.),
              dict(name='fine_coarse_N_fraction', value=float(gap), limit=lim['fine_coarse_fraction'])]
    if reference is not None:
        checks.append(dict(name='preparation_matches_noise_formation_v1', value=float(max(np.abs(fine['prep_state']-reference[0]).max(), np.abs(coarse['prep_state']-reference[1]).max())), limit=lim['preparation_match']))
    for c in checks:
        c['passed'] = bool(c['value'] <= c['limit'])
    for a, b in zip(rows, crows):
        a['coarse_recovery_ratio_mean_last'] = b['times'][last]['recovery_ratio_mean']
        a['coarse_locality_last'] = b['times'][last]['locality_adjacent_minus_nonadjacent']
    return dict(version=cfg['version'], conditions=rows, checks=checks, all_checks_pass=all(c['passed'] for c in checks))


def run(protocol, root):
    cfg = json.loads(Path(protocol).read_text())
    root = Path(root); root.mkdir(parents=True, exist_ok=False); (root/'source').mkdir()
    shutil.copy(protocol, root/'registration.json')
    for f in ('noise_ring_removal.py', 'noise_removal.py', 'noise_formation.py'):
        shutil.copy(Path(__file__).with_name(f), root/'source'/f)
    started = time.perf_counter()
    fine = simulate(cfg); np.savez_compressed(root/'fine.npz', **fine)
    coarse = simulate(cfg, coarse=True); np.savez_compressed(root/'coarse.npz', **coarse)
    reference = None
    if cfg.get('parent'):
        with np.load(cfg['parent']['arrays']) as z:
            parent = json.loads((Path(cfg['parent']['arrays']).with_name('registration.json')).read_text())
            idx = [parent['omega_levels'].index(w) for w in cfg['omega_levels']]
            ti = parent['readout_times'].index(cfg['removal_time'])
            reference = z['state'][:, ti][:, idx, parent['contexts'].index('local')]
    result = summarize(cfg, fine, coarse, reference)
    result.update(seconds=time.perf_counter()-started, protocol_sha256=digest(root/'registration.json'),
                  fine_sha256=digest(root/'fine.npz'), coarse_sha256=digest(root/'coarse.npz'))
    (root/'result.json').write_text(json.dumps(result, indent=2)+'\n')
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protocol', default=str(REPO/'docs/noise_ring_removal_protocol.json'))
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    r = run(args.protocol, args.output)
    print(json.dumps(dict(all_checks_pass=r['all_checks_pass'], seconds=r['seconds'])))
