"""Insertion of one cell into a noise-formed ring: does N-dominant contact cause reversion?

Ring populations are prepared exactly as in noise-formation-v1 to the insertion
time, then forked into: untouched; a copy of an isolated N-dominant host
inserted beside that host; the same copy inserted between two cells that are
not N-dominant; a coactive copy inserted at each of the same two sites. The
inserted cell has unit ligand capacity, starts with its donor's state and
ligand, joins the ring through two edges of the usual conductance (the edge it
splits is removed) and then receives independent noise. Exploratory model-unit
assay.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import shutil
import time
import numpy as np
from .noise_formation import REPO, activity_bands, bounds, digest
from .noise_ring_removal import step

BRANCHES = ('untouched', 'N_beside_N', 'N_apart', 'coactive_beside_N', 'coactive_apart')
SITE = dict(N_beside_N='host', N_apart='apart', coactive_beside_N='host', coactive_apart='apart')
DONOR = dict(N_beside_N='host', N_apart='host', coactive_beside_N='coactive', coactive_apart='coactive')


def choose_sites(codes):
    """codes: (cells,). Lowest-index isolated N-dominant host, lowest-index edge between two cells that are
    not N-dominant (given by its left cell), lowest-index coactive donor; -1 where absent."""
    N = codes == 0
    iso = N & ~np.roll(N, 1) & ~np.roll(N, -1)
    edge = ~N & ~np.roll(N, -1)
    first = lambda m: int(np.argmax(m)) if m.any() else -1
    return dict(host=first(iso), apart=first(edge), coactive=first(codes == 2))


def inserted_ring(n, after):
    """Neighbour indices for n ring cells plus slot n inserted between `after` and after+1 (after<0: slot n isolated)."""
    order = list(range(n)) if after < 0 else list(range(after+1))+[n]+list(range(after+1, n))
    left, right = np.arange(n+1), np.arange(n+1)
    for pos, c in enumerate(order):
        left[c], right[c] = order[pos-1], order[(pos+1) % len(order)]
    return left, right


def simulate(cfg, coarse=False, populations=None):
    P = cfg['populations'] if populations is None else populations
    n = cfg['cells']
    dt = cfg['fine_step']*(2 if coarse else 1)
    host_rng = np.random.Generator(np.random.PCG64(cfg['seed']))
    added_rng = np.random.Generator(np.random.PCG64(cfg['added_seed']))

    def draw(rng, cells):
        a = rng.standard_normal((P, cells, 3))
        return (a+rng.standard_normal((P, cells, 3)))/np.sqrt(2) if coarse else a

    B = bounds(cfg['parameters'])
    inv = np.array([1./w for w in cfg['omega_levels']])[:, None, None]
    L, nb = len(inv), len(BRANCHES)
    x = np.empty((L, P, n, 4)); x[...] = cfg['initial_cell']
    F = np.full((L, P, n), float(cfg['initial_ligand_concentration']))
    window = round(cfg['readout_window']/dt)
    k1 = round(cfg['insertion_time']/dt)
    acc = np.zeros((L, P, n, 2))
    for k in range(1, k1+1):
        x, F = step(cfg, x, F, None, inv, dt, draw(host_rng, n))
        if k1-k < window:
            acc += x[..., :2]
    prep_state, prep_window, prep_ligand = x.copy(), acc/window, F.copy()
    codes0 = activity_bands(prep_window[..., 0], prep_window[..., 1], B)
    sites = np.full((L, P, 3), -1, dtype=np.int16)                     # host, apart, coactive
    bx = np.empty((L, nb, P, n+1, 4)); bF = np.empty((L, nb, P, n+1))
    bx[..., :n, :] = x[:, None]; bF[..., :n] = F[:, None]
    bx[..., n, :] = x[:, None, :, 0]; bF[..., n] = F[:, None, :, 0]    # placeholder for isolated unused slots
    left = np.empty((L, nb, P, n+1), dtype=np.intp); right = np.empty_like(left)
    alive = np.zeros((L, nb, P, n+1), bool); alive[..., :n] = True
    for li in range(L):
        for q in range(P):
            s = choose_sites(codes0[li, q])
            sites[li, q] = s['host'], s['apart'], s['coactive']
            ok = min(s.values()) >= 0
            for b, name in enumerate(BRANCHES):
                use = ok and b > 0
                left[li, b, q], right[li, b, q] = inserted_ring(n, s[SITE[name]] if use else -1)
                if use:
                    donor = s[DONOR[name]]
                    bx[li, b, q, n], bF[li, b, q, n] = x[li, q, donor], F[li, q, donor]
                    alive[li, b, q, n] = True
    x, F, ring = bx, bF, (left, right)
    noise = inv[:, None]
    marks = {round(t/dt): i for i, t in enumerate(cfg['readout_times'])}
    every = round(cfg['count_interval']/dt)
    out = dict(prep_state=prep_state, prep_window=prep_window, prep_ligand=prep_ligand, prep_codes=codes0, sites=sites, alive=alive,
               window_GN=np.zeros((len(marks), L, nb, P, n+1, 2)), state=np.zeros((len(marks), L, nb, P, n+1, 4)),
               ligand=np.zeros((len(marks), L, nb, P, n+1)), count_times=[], pair_N=[])
    acc = np.zeros((L, nb, P, n+1, 2))
    host = np.maximum(sites[..., 0], 0).astype(np.intp)[:, None, :, None]
    for k in range(k1+1, round(cfg['duration']/dt)+1):
        xi = np.concatenate([draw(host_rng, n), draw(added_rng, 1)], 1)
        x, F = step(cfg, x, F, ring, noise, dt, xi)
        nxt = min(m for m in marks if m >= k)
        if nxt-k < window:
            acc += x[..., :2]
        if k in marks:
            i = marks[k]
            out['window_GN'][i], out['state'][i], out['ligand'][i] = acc/window, x, F
            acc[:] = 0
        if k % every == 0:
            code = activity_bands(x[..., 0], x[..., 1], B)
            hostN = np.take_along_axis(code, np.broadcast_to(host, code.shape[:3]+(1,)), -1)[..., 0] == 0
            out['count_times'].append(k*dt)
            out['pair_N'].append(np.stack([hostN, (code[..., n] == 0) & alive[..., n]], -1))
    out['count_times'] = np.array(out['count_times'])
    out['pair_N'] = np.array(out['pair_N'])                          # time,L,branch,P,(host, inserted)
    return out


def _mean_se(v):
    v = np.asarray(v, float)
    return dict(mean=float(v.mean()), standard_error=float(v.std(ddof=1)/np.sqrt(len(v))), populations=int(len(v)))


def readouts(cfg, d):
    """Per-level registered readouts from one resolution. Unit: a population."""
    B, n = bounds(cfg['parameters']), cfg['cells']
    code = activity_bands(d['window_GN'][..., 0], d['window_GN'][..., 1], B)          # time,L,branch,P,n+1
    rows = []
    for li, omega in enumerate(cfg['omega_levels']):
        s = d['sites'][li]
        ok = (s >= 0).all(-1)
        h, a = s[ok, 0].astype(int), s[ok, 1].astype(int)
        was = d['prep_codes'][li][ok]
        m = int(ok.sum())
        r = np.arange(m)
        row = dict(omega=omega, eligible_populations=m, ineligible=int((~ok).sum()), times={})
        for ti, t in enumerate(cfg['readout_times']):
            c = code[ti, li][:, ok]                                                  # branch,m,n+1
            hostN = c[:, r, h] == 0
            insN = c[:, :, n] == 0
            lost = {name: (~hostN[b]).astype(int)+(~insN[b]).astype(int) for b, name in enumerate(BRANCHES) if name.startswith('N_')}
            fate = lambda codes: {str(v): int((codes == v).sum()) for v in range(4)}

            def flank(b, cells):
                idx = np.stack([x % n for x in cells], 1)
                before = np.take_along_axis(was, idx, 1)
                now, ref = np.take_along_axis(c[b][:, :n], idx, 1), np.take_along_axis(c[0][:, :n], idx, 1)
                return dict(cells=int(idx.size), not_N_before=int((before != 0).sum()),
                            new_N=int(((now == 0) & (before != 0)).sum()), untouched_new_N=int(((ref == 0) & (before != 0)).sum()),
                            new_G=int(((now == 1) & (before != 1)).sum()), untouched_new_G=int(((ref == 1) & (before != 1)).sum()))

            hostsN = (c[:, :, :n] == 0).sum(-1)
            row['times'][str(t)] = dict(
                host_not_N={name: int((~hostN[b]).sum()) for b, name in enumerate(BRANCHES)},
                inserted_N={name: int(insN[b].sum()) for b, name in enumerate(BRANCHES) if b},
                pair_members_lost={k: _mean_se(v) for k, v in lost.items()},
                pairs_losing_a_member={k: int((v > 0).sum()) for k, v in lost.items()},
                beside_minus_apart_members_lost=_mean_se(lost['N_beside_N']-lost['N_apart']),
                beside_pair_outcome=dict(both_N=int((hostN[1] & insN[1]).sum()), host_only_lost=int((~hostN[1] & insN[1]).sum()),
                                         inserted_only_lost=int((hostN[1] & ~insN[1]).sum()), both_lost=int((~hostN[1] & ~insN[1]).sum())),
                beside_host_fate=fate(c[1, r, h]), beside_inserted_fate=fate(c[1, :, n]), apart_inserted_fate=fate(c[2, :, n]),
                coactive_inserted_fate=dict(beside=fate(c[3, :, n]), apart=fate(c[4, :, n])),
                flanks=dict(N_beside_N_outer=flank(1, [h-1, h+1]), N_apart=flank(2, [a, a+1]), coactive_apart=flank(4, [a, a+1])),
                host_population_N_count={name: _mean_se(hostsN[b]) for b, name in enumerate(BRANCHES)},
                host_population_N_change={name: _mean_se(hostsN[b]-hostsN[0]) for b, name in enumerate(BRANCHES) if b})
        rows.append(row)
    return rows


def summarize(cfg, fine, coarse, reference=None):
    rows, crows = readouts(cfg, fine), readouts(cfg, coarse)
    lim = cfg['limits']
    gap = max(abs(a['times'][t]['pair_members_lost'][k]['mean']-b['times'][t]['pair_members_lost'][k]['mean'])/2
              for a, b in zip(rows, crows) for t in a['times'] for k in ('N_beside_N', 'N_apart'))
    checks = [dict(name='finite', value=float(not (np.isfinite(fine['state']).all() and np.isfinite(coarse['state']).all())), limit=0.),
              dict(name='fine_coarse_pair_loss_fraction', value=float(gap), limit=lim['fine_coarse_fraction']),
              dict(name='same_sites_at_both_steps', value=float((fine['sites'] != coarse['sites']).sum()), limit=float(lim['site_mismatches']))]
    if reference is not None:
        checks.append(dict(name='preparation_matches_noise_formation_v1', value=float(max(np.abs(fine['prep_state']-reference[0]).max(), np.abs(coarse['prep_state']-reference[1]).max())), limit=lim['preparation_match']))
    for c in checks:
        c['passed'] = bool(c['value'] <= c['limit'])
    last = str(cfg['readout_times'][-1])
    for a, b in zip(rows, crows):
        a['coarse_beside_minus_apart_last'] = b['times'][last]['beside_minus_apart_members_lost']
        a['coarse_eligible_populations'] = b['eligible_populations']
    return dict(version=cfg['version'], conditions=rows, checks=checks, all_checks_pass=all(c['passed'] for c in checks))


def run(protocol, root):
    cfg = json.loads(Path(protocol).read_text())
    root = Path(root); root.mkdir(parents=True, exist_ok=False); (root/'source').mkdir()
    shutil.copy(protocol, root/'registration.json')
    for f in ('noise_ring_addition.py', 'noise_ring_removal.py', 'noise_removal.py', 'noise_formation.py'):
        shutil.copy(Path(__file__).with_name(f), root/'source'/f)
    started = time.perf_counter()
    fine = simulate(cfg); np.savez_compressed(root/'fine.npz', **fine)
    coarse = simulate(cfg, coarse=True); np.savez_compressed(root/'coarse.npz', **coarse)
    reference = None
    if cfg.get('parent'):
        with np.load(cfg['parent']['arrays']) as z:
            parent = json.loads((Path(cfg['parent']['arrays']).with_name('registration.json')).read_text())
            idx = [parent['omega_levels'].index(w) for w in cfg['omega_levels']]
            ti = parent['readout_times'].index(cfg['insertion_time'])
            reference = z['state'][:, ti][:, idx, parent['contexts'].index('local')]
    result = summarize(cfg, fine, coarse, reference)
    result.update(seconds=time.perf_counter()-started, protocol_sha256=digest(root/'registration.json'),
                  fine_sha256=digest(root/'fine.npz'), coarse_sha256=digest(root/'coarse.npz'))
    (root/'result.json').write_text(json.dumps(result, indent=2)+'\n')
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protocol', default=str(REPO/'docs/noise_ring_addition_protocol.json'))
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    r = run(args.protocol, args.output)
    print(json.dumps(dict(all_checks_pass=r['all_checks_pass'], seconds=r['seconds'])))
