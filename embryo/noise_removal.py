"""Removal and recovery under intrinsic noise (shared pool), following noise_formation.

Populations are prepared exactly as in noise-formation-v1 to the removal time,
then forked on the same noise increments into: untouched; all N-dominant cells
removed; the same number of coactive cells removed; N-dominant cells removed
with noise switched off. Removed cells take their share of pool capacity with
them, so ligand concentration is continuous. Exploratory model-unit assay.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import shutil
import time
import numpy as np
from .noise_formation import REPO, activity_bands, bounds, cell_terms, digest, ligand_production

BRANCHES = ('untouched', 'remove_N', 'remove_coactive', 'remove_N_noise_off')


def step(cfg, x, F, alive, inv_omega, dt, xi):
    """Euler-Maruyama step for a shared pool whose capacity is the number of living cells."""
    p, l = cfg['parameters'], cfg['ligand_parameters']
    G, N, R, E = (x[..., k] for k in range(4))
    pG, dG, pN, dN, pR, dR, dE = cell_terms(p, G, N, R, E, F)
    new = np.empty_like(x)
    for k, (prod, loss) in enumerate(((pG, dG), (pN, dN), (pR, dR))):
        new[..., k] = x[..., k]+(prod-loss)*dt+np.sqrt((prod+loss)*inv_omega*dt)*xi[..., k]
    new[..., 3] = E+dE*dt
    q = ligand_production(l, N)
    source = q.mean(-1, keepdims=True) if alive is None else (q*alive).sum(-1, keepdims=True)/alive.sum(-1, keepdims=True)
    newF = F+(source-l['kdf']*F)*dt
    np.maximum(new, 0., out=new)
    np.minimum(new[..., 3], 1., out=new[..., 3])
    return new, newF


def choose_removed(codes):
    """codes: (..., cells). Returns masks of removed N-dominant and matched coactive cells (lowest index first)."""
    isN, isC = codes == 0, codes == 2
    k = isN.sum(-1, keepdims=True)
    return isN, isC & (np.cumsum(isC, -1) <= k)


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
    L = len(inv)
    x = np.empty((L, P, n, 4)); x[...] = cfg['initial_cell']
    F = np.full((L, P, 1), float(cfg['initial_ligand_concentration']))
    t_remove, T, window = cfg['removal_time'], cfg['duration'], round(cfg['readout_window']/dt)
    k1 = round(t_remove/dt)
    acc = np.zeros((L, P, n, 2))
    for k in range(1, k1+1):
        x, F = step(cfg, x, F, None, inv, dt, increment())
        if k1-k < window:
            acc += x[..., :2]
    prep_state, prep_window = x.copy(), acc/window
    codes0 = activity_bands(prep_window[..., 0], prep_window[..., 1], B)          # L,P,n
    removedN, removedC = choose_removed(codes0)
    alive = np.ones((L, len(BRANCHES), P, n))
    alive[:, 1] = ~removedN; alive[:, 2] = ~removedC; alive[:, 3] = ~removedN
    noise = np.array([1., 1., 1., 0.])[None, :, None, None]*inv[:, None]
    x = np.repeat(x[:, None], len(BRANCHES), 1)
    F = np.repeat(F[:, None], len(BRANCHES), 1)
    marks = {round(t/dt): i for i, t in enumerate(cfg['readout_times'])}
    every = round(cfg['count_interval']/dt)
    out = dict(prep_state=prep_state, prep_window=prep_window, prep_codes=codes0, alive=alive.astype(bool),
               window_GN=np.zeros((len(marks), L, len(BRANCHES), P, n, 2)), state=np.zeros((len(marks), L, len(BRANCHES), P, n, 4)),
               ligand=np.zeros((len(marks), L, len(BRANCHES), P)), count_times=[], N_counts=[])
    acc = np.zeros((L, len(BRANCHES), P, n, 2))
    for k in range(k1+1, round(T/dt)+1):
        x, F = step(cfg, x, F, alive, noise, dt, increment())
        nxt = min(m for m in marks if m >= k)
        if nxt-k < window:
            acc += x[..., :2]
        if k in marks:
            i = marks[k]
            out['window_GN'][i], out['state'][i], out['ligand'][i] = acc/window, x, F[..., 0]
            acc[:] = 0
        if k % every == 0:
            code = activity_bands(x[..., 0], x[..., 1], B)
            out['count_times'].append(k*dt)
            out['N_counts'].append(((code == 0) & (alive > 0)).sum(-1))
    out['count_times'] = np.array(out['count_times'])
    out['N_counts'] = np.array(out['N_counts'], dtype=np.int16)
    return out


def readouts(cfg, d):
    """Per-level registered readouts from one resolution. Unit: a population."""
    B, n = bounds(cfg['parameters']), cfg['cells']
    alive = d['alive']
    isN = (activity_bands(d['window_GN'][..., 0], d['window_GN'][..., 1], B) == 0) & alive[None]   # time,L,B,P,n
    wasN = d['prep_codes'] == 0                                                                     # L,P,n
    rows = []
    for li, omega in enumerate(cfg['omega_levels']):
        k = wasN[li].sum(-1)
        ok = (k >= 1) & (alive[li, 2].sum(-1) == n-k) & (n-k >= cfg['minimum_survivors'])
        m = int(ok.sum())
        row = dict(omega=omega, eligible_populations=m, ineligible_no_N=int((k == 0).sum()), ineligible_other=int((~ok & (k > 0)).sum()),
                   removed_N_total=int(k[ok].sum()), pre_removal_N_fraction=float(k[ok].mean()/n), times={})
        for ti, t in enumerate(cfg['readout_times']):
            surv = alive[li, 1]
            newN = (isN[ti, li, 1] & ~wasN[li]).sum(-1)[ok]
            same_untouched = (isN[ti, li, 0] & ~wasN[li] & surv).sum(-1)[ok]
            off = (isN[ti, li, 3]).sum(-1)[ok]
            excess = newN-same_untouched
            target = (n-k[ok])*k[ok]/n
            ratio = newN/target
            cN = isN[ti, li, 2].sum(-1)[ok]
            row['times'][str(t)] = dict(
                new_N_total=int(newN.sum()), untouched_same_cells_new_N_total=int(same_untouched.sum()), noise_off_new_N_total=int(off.sum()),
                paired_excess=dict(mean=float(excess.mean()), standard_error=float(excess.std(ddof=1)/np.sqrt(m))),
                recovery_ratio_mean=float(ratio.mean()), recovery_ratio_quartiles=[float(q) for q in np.quantile(ratio, [.25, .5, .75])],
                survivor_N_fraction_after_removal=float((newN/(n-k[ok])).mean()),
                untouched_N_fraction=float(isN[ti, li, 0].sum(-1)[ok].mean()/n),
                nearest_count_pass=int((np.abs(newN-target) <= .5).sum()), overshoot=int((newN-target > .5).sum()),
                populations_with_new_N=int((newN > 0).sum()),
                coactive_removal_N_count_change=float((cN-k[ok]).mean()),
                coactive_removal_N_fraction=float((cN/(n-k[ok])).mean()))
        rows.append(row)
    return rows


def summarize(cfg, fine, coarse, reference=None):
    rows, crows = readouts(cfg, fine), readouts(cfg, coarse)
    last = str(cfg['readout_times'][-1])
    lim = cfg['limits']
    gap = max(abs(a['times'][t][key]-b['times'][t][key]) for a, b in zip(rows, crows) for t in a['times']
              for key in ('survivor_N_fraction_after_removal', 'untouched_N_fraction', 'coactive_removal_N_fraction'))
    checks = [dict(name='finite', value=float(not (np.isfinite(fine['state']).all() and np.isfinite(coarse['state']).all())), limit=0.),
              dict(name='fine_coarse_N_fraction', value=float(gap), limit=lim['fine_coarse_fraction']),
              dict(name='noise_off_branch_new_N', value=float(sum(r['times'][last]['noise_off_new_N_total'] for r in rows)), limit=float('inf'))]
    if reference is not None:
        checks.append(dict(name='preparation_matches_noise_formation_v1', value=float(max(np.abs(fine['prep_state']-reference[0]).max(), np.abs(coarse['prep_state']-reference[1]).max())), limit=lim['preparation_match']))
    for c in checks:
        c['passed'] = bool(c['value'] <= c['limit'])
    for a, b in zip(rows, crows):
        a['coarse_recovery_ratio_mean_last'] = b['times'][last]['recovery_ratio_mean']
    return dict(version=cfg['version'], conditions=rows, checks=checks, all_checks_pass=all(c['passed'] for c in checks))


def run(protocol, root):
    cfg = json.loads(Path(protocol).read_text())
    root = Path(root); root.mkdir(parents=True, exist_ok=False); (root/'source').mkdir()
    shutil.copy(protocol, root/'registration.json')
    for f in ('noise_removal.py', 'noise_formation.py'):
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
            reference = z['state'][:, ti][:, idx, 0]
    result = summarize(cfg, fine, coarse, reference)
    result.update(seconds=time.perf_counter()-started, protocol_sha256=digest(root/'registration.json'),
                  fine_sha256=digest(root/'fine.npz'), coarse_sha256=digest(root/'coarse.npz'))
    (root/'result.json').write_text(json.dumps(result, indent=2)+'\n')
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protocol', default=str(REPO/'docs/noise_removal_protocol.json'))
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    r = run(args.protocol, args.output)
    print(json.dumps(dict(all_checks_pass=r['all_checks_pass'], seconds=r['seconds'])))
