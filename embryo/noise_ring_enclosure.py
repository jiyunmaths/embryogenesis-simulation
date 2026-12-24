"""Enclosure test on a noise-formed ring: does an N-dominant cell revert with N-dominant cells on both sides?

Ring populations are prepared exactly as in noise-formation-v1 to the insertion
time. Two cells are then inserted per population: copies of an isolated
N-dominant host on both of its sides (enclosed); one copy beside the host and
one between two cells that are not N-dominant (control, host has one N-dominant
neighbour); coactive copies on both sides of the host (graph control); or none.
Inserted cells have unit ligand capacity, start with the donor's state and
ligand, and receive independent noise. Sites are chosen once, at the fine step.
Exploratory model-unit assay.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import shutil
import time
import numpy as np
from .noise_formation import REPO, activity_bands, bounds, digest
from .noise_ring_addition import choose_sites
from .noise_ring_removal import step

BRANCHES = ('untouched', 'enclosed', 'one_side', 'coactive_both_sides')


def placements(name, s, n):
    """(cell after which slot is inserted) for slots n and n+1; None for the untouched branch."""
    h = s['host']
    if name == 'untouched':
        return None
    if name == 'one_side':
        return [h, s['apart']]
    return [h, (h-1) % n]


def ring_with_insertions(n, after):
    """Neighbour indices for n ring cells plus slots n, n+1 inserted after the given cells (None: both isolated)."""
    order = list(range(n))
    if after is not None:
        for slot, a in enumerate(after):
            order.insert(order.index(a)+1, n+slot)
    left, right = np.arange(n+2), np.arange(n+2)
    for pos, c in enumerate(order):
        left[c], right[c] = order[pos-1], order[(pos+1) % len(order)]
    return left, right


def simulate(cfg, coarse=False, populations=None, sites=None):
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
    if sites is None:
        sites = np.full((L, P, 3), -1, dtype=np.int16)                 # host, apart, coactive
        for li in range(L):
            for q in range(P):
                s = choose_sites(codes0[li, q])
                sites[li, q] = s['host'], s['apart'], s['coactive']
    bx = np.empty((L, nb, P, n+2, 4)); bF = np.empty((L, nb, P, n+2))
    bx[..., :n, :] = x[:, None]; bF[..., :n] = F[:, None]
    bx[..., n:, :] = x[:, None, :, :2]; bF[..., n:] = F[:, None, :, :2]   # placeholders for isolated unused slots
    left = np.empty((L, nb, P, n+2), dtype=np.intp); right = np.empty_like(left)
    alive = np.zeros((L, nb, P, n+2), bool); alive[..., :n] = True
    for li in range(L):
        for q in range(P):
            s = dict(zip(('host', 'apart', 'coactive'), (int(v) for v in sites[li, q])))
            ok = min(s.values()) >= 0
            for b, name in enumerate(BRANCHES):
                after = placements(name, s, n) if ok else None
                left[li, b, q], right[li, b, q] = ring_with_insertions(n, after)
                if after is not None:
                    donor = s['coactive'] if name.startswith('coactive') else s['host']
                    bx[li, b, q, n:], bF[li, b, q, n:] = x[li, q, donor], F[li, q, donor]
                    alive[li, b, q, n:] = True
    x, F, ring = bx, bF, (left, right)
    noise = inv[:, None]
    marks = {round(t/dt): i for i, t in enumerate(cfg['readout_times'])}
    every = round(cfg['count_interval']/dt)
    out = dict(prep_state=prep_state, prep_window=prep_window, prep_ligand=prep_ligand, prep_codes=codes0, sites=sites, alive=alive,
               window_GN=np.zeros((len(marks), L, nb, P, n+2, 2)), state=np.zeros((len(marks), L, nb, P, n+2, 4)),
               ligand=np.zeros((len(marks), L, nb, P, n+2)), count_times=[], trio_N=[])
    acc = np.zeros((L, nb, P, n+2, 2))
    host = np.maximum(sites[..., 0], 0).astype(np.intp)[:, None, :, None]
    for k in range(k1+1, round(cfg['duration']/dt)+1):
        xi = np.concatenate([draw(host_rng, n), draw(added_rng, 2)], 1)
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
            hostN = np.take_along_axis(code, np.broadcast_to(host, code.shape[:3]+(1,)), -1) == 0
            out['count_times'].append(k*dt)
            out['trio_N'].append(np.concatenate([hostN, (code[..., n:] == 0) & alive[..., n:]], -1))
    out['count_times'] = np.array(out['count_times'])
    out['trio_N'] = np.array(out['trio_N'])                          # time,L,branch,P,(host, slot n, slot n+1)
    return out


def _mean_se(v):
    v = np.asarray(v, float)
    return dict(mean=float(v.mean()), standard_error=float(v.std(ddof=1)/np.sqrt(len(v))), populations=int(len(v)))


def readouts(cfg, d):
    """Per-level registered readouts from one resolution. Unit: a population."""
    B, n = bounds(cfg['parameters']), cfg['cells']
    code = activity_bands(d['window_GN'][..., 0], d['window_GN'][..., 1], B)          # time,L,branch,P,n+2
    rows = []
    for li, omega in enumerate(cfg['omega_levels']):
        s = d['sites'][li]
        ok = (s >= 0).all(-1)
        h = s[ok, 0].astype(int)
        was = d['prep_codes'][li][ok]
        m = int(ok.sum()); r = np.arange(m)
        row = dict(omega=omega, eligible_populations=m, ineligible=int((~ok).sum()), times={})
        for ti, t in enumerate(cfg['readout_times']):
            c = code[ti, li][:, ok]                                                  # branch,m,n+2
            hostN = c[:, r, h] == 0
            ins = c[:, :, n:] == 0                                                    # branch,m,2
            fate = lambda codes: {str(v): int((codes == v).sum()) for v in range(4)}
            idx = np.stack([(h-1) % n, (h+1) % n], 1)
            before = np.take_along_axis(was, idx, 1)

            def outer(b):
                now, ref = np.take_along_axis(c[b][:, :n], idx, 1), np.take_along_axis(c[0][:, :n], idx, 1)
                return dict(cells=int(idx.size), new_N=int(((now == 0) & (before != 0)).sum()), untouched_new_N=int(((ref == 0) & (before != 0)).sum()),
                            new_G=int(((now == 1) & (before != 1)).sum()), untouched_new_G=int(((ref == 1) & (before != 1)).sum()))

            hostsN = (c[:, :, :n] == 0).sum(-1)
            trio = hostN[1].astype(int)+ins[1].sum(-1)
            row['times'][str(t)] = dict(
                host_not_N={name: int((~hostN[b]).sum()) for b, name in enumerate(BRANCHES)},
                enclosed_minus_one_side_host_lost=_mean_se((~hostN[1]).astype(int)-(~hostN[2]).astype(int)),
                enclosed_host_fate=fate(c[1, r, h]),
                enclosed_trio_N_members={str(v): int((trio == v).sum()) for v in range(4)},
                enclosed_end_cells_not_N=int((~ins[1]).sum()),
                enclosed_which_lost=dict(middle_only=int((~hostN[1] & ins[1].all(-1)).sum()), an_end_only=int((hostN[1] & ~ins[1].all(-1)).sum()),
                                         middle_and_end=int((~hostN[1] & ~ins[1].all(-1)).sum()), none=int((hostN[1] & ins[1].all(-1)).sum())),
                one_side_inserted_not_N=dict(beside=int((~ins[2][:, 0]).sum()), apart=int((~ins[2][:, 1]).sum())),
                coactive_inserted_fate=fate(c[3][:, n:]),
                outer_flanks={name: outer(b) for b, name in enumerate(BRANCHES) if b},
                host_population_N_change={name: _mean_se(hostsN[b]-hostsN[0]) for b, name in enumerate(BRANCHES) if b})
        rows.append(row)
    return rows


def summarize(cfg, fine, coarse, reference=None):
    rows, crows = readouts(cfg, fine), readouts(cfg, coarse)
    lim = cfg['limits']
    m = lambda row, t, k: row['times'][t]['host_not_N'][k]/row['eligible_populations']
    gap = max(abs(m(a, t, k)-m(b, t, k)) for a, b in zip(rows, crows) for t in a['times'] for k in ('enclosed', 'one_side'))
    checks = [dict(name='finite', value=float(not (np.isfinite(fine['state']).all() and np.isfinite(coarse['state']).all())), limit=0.),
              dict(name='fine_coarse_host_loss_fraction', value=float(gap), limit=lim['fine_coarse_fraction']),
              dict(name='coarse_band_site_disagreements_reported_only', value=float((coarse['prep_codes'] != fine['prep_codes']).sum()), limit=float('inf'))]
    if reference is not None:
        checks.append(dict(name='preparation_matches_noise_formation_v1', value=float(max(np.abs(fine['prep_state']-reference[0]).max(), np.abs(coarse['prep_state']-reference[1]).max())), limit=lim['preparation_match']))
    for c in checks:
        c['passed'] = bool(c['value'] <= c['limit'])
    last = str(cfg['readout_times'][-1])
    for a, b in zip(rows, crows):
        a['coarse_last'] = dict(host_not_N=b['times'][last]['host_not_N'], difference=b['times'][last]['enclosed_minus_one_side_host_lost'])
    return dict(version=cfg['version'], conditions=rows, checks=checks, all_checks_pass=all(c['passed'] for c in checks))


def run(protocol, root):
    cfg = json.loads(Path(protocol).read_text())
    root = Path(root); root.mkdir(parents=True, exist_ok=False); (root/'source').mkdir()
    shutil.copy(protocol, root/'registration.json')
    for f in ('noise_ring_enclosure.py', 'noise_ring_addition.py', 'noise_ring_removal.py', 'noise_removal.py', 'noise_formation.py'):
        shutil.copy(Path(__file__).with_name(f), root/'source'/f)
    started = time.perf_counter()
    fine = simulate(cfg); np.savez_compressed(root/'fine.npz', **fine)
    coarse = simulate(cfg, coarse=True, sites=fine['sites']); np.savez_compressed(root/'coarse.npz', **coarse)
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
    parser.add_argument('--protocol', default=str(REPO/'docs/noise_ring_enclosure_protocol.json'))
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    r = run(args.protocol, args.output)
    print(json.dumps(dict(all_checks_pass=r['all_checks_pass'], seconds=r['seconds'])))
