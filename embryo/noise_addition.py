"""Cell addition under intrinsic noise (shared pool), the reverse of noise_removal.

Populations are prepared exactly as in noise-formation-v1 to the addition time,
then forked into: untouched; N-dominant cells added at two doses; the same
numbers of coactive cells added. Added cells are copies of cells of the same
population (donors cycled, lowest index first), bring their share of pool
capacity (ligand concentration continuous) and then receive independent noise.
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
from .noise_removal import step


def branches(cfg):
    return [('untouched', None, 0)]+[(f'add_{k}_{d}', k, d) for k in ('N', 'coactive') for d in cfg['doses']]


def donor_indices(mask, slots):
    """mask: (..., cells) Boolean donors. Returns (..., slots) donor indices cycled lowest first, and validity."""
    count = mask.sum(-1)
    order = np.argsort(~mask, axis=-1, kind='stable')
    pick = np.arange(slots) % np.maximum(count, 1)[..., None]
    return np.take_along_axis(order, pick, -1), count > 0


def simulate(cfg, coarse=False, populations=None):
    P = cfg['populations'] if populations is None else populations
    n, extra = cfg['cells'], max(cfg['doses'])
    dt = cfg['fine_step']*(2 if coarse else 1)
    host_rng = np.random.Generator(np.random.PCG64(cfg['seed']))
    added_rng = np.random.Generator(np.random.PCG64(cfg['added_seed']))

    def draw(rng, cells):
        a = rng.standard_normal((P, cells, 3))
        return (a+rng.standard_normal((P, cells, 3)))/np.sqrt(2) if coarse else a

    B = bounds(cfg['parameters'])
    inv = np.array([1./w for w in cfg['omega_levels']])[:, None, None]
    L, names = len(inv), branches(cfg)
    x = np.empty((L, P, n, 4)); x[...] = cfg['initial_cell']
    F = np.full((L, P, 1), float(cfg['initial_ligand_concentration']))
    window = round(cfg['readout_window']/dt)
    k1 = round(cfg['addition_time']/dt)
    acc = np.zeros((L, P, n, 2))
    for k in range(1, k1+1):
        x, F = step(cfg, x, F, None, inv, dt, draw(host_rng, n))
        if k1-k < window:
            acc += x[..., :2]
    prep_state, prep_window = x.copy(), acc/window
    codes0 = activity_bands(prep_window[..., 0], prep_window[..., 1], B)
    big = np.empty((L, len(names), P, n+extra, 4))
    alive = np.zeros((L, len(names), P, n+extra))
    alive[..., :n] = 1
    donors = np.zeros((L, len(names), P, extra), dtype=np.int16)
    eligible = {}
    for kind, code in (('N', 0), ('coactive', 2)):
        idx, ok = donor_indices(codes0 == code, extra)
        eligible[kind] = ok
        copies = np.take_along_axis(x, idx[..., None], 2)
        for b, (_, k, dose) in enumerate(names):
            if k == kind:
                big[:, b, :, n:] = copies
                alive[:, b, :, n:n+dose] = 1
                donors[:, b] = idx
    big[:, 0, :, n:] = x[:, :, :1]
    big[..., :n, :] = x[:, None]
    x = big
    F = np.repeat(F[:, None], len(names), 1)
    noise = inv[:, None]
    marks = {round(t/dt): i for i, t in enumerate(cfg['readout_times'])}
    out = dict(prep_state=prep_state, prep_codes=codes0, alive=alive.astype(bool), donors=donors,
               eligible_N=eligible['N'], eligible_coactive=eligible['coactive'],
               window_GN=np.zeros((len(marks), L, len(names), P, n+extra, 2)), ligand=np.zeros((len(marks), L, len(names), P)))
    acc = np.zeros((L, len(names), P, n+extra, 2))
    for k in range(k1+1, round(cfg['duration']/dt)+1):
        xi = np.concatenate([draw(host_rng, n), draw(added_rng, extra)], 1)
        x, F = step(cfg, x, F, alive, noise, dt, xi)
        nxt = min(m for m in marks if m >= k)
        if nxt-k < window:
            acc += x[..., :2]
        if k in marks:
            out['window_GN'][marks[k]], out['ligand'][marks[k]] = acc/window, F[..., 0]
            acc[:] = 0
    out['final_state'] = x
    return out


def readouts(cfg, d):
    B, n = bounds(cfg['parameters']), cfg['cells']
    names = branches(cfg)
    code = activity_bands(d['window_GN'][..., 0], d['window_GN'][..., 1], B)     # time,L,B,P,slots
    c0 = d['prep_codes']
    ok_all = d['eligible_N'] & d['eligible_coactive']
    rows = []

    def paired(a, b):
        diff = (a-b).astype(float)
        return dict(mean=float(diff.mean()), standard_error=float(diff.std(ddof=1)/np.sqrt(len(diff))))

    for li, omega in enumerate(cfg['omega_levels']):
        ok = ok_all[li]
        free = c0[li] != 0
        row = dict(omega=omega, eligible_populations=int(ok.sum()), pre_addition_N_fraction=float((c0[li][ok] == 0).mean()),
                   pre_addition_G_fraction=float((c0[li][ok] == 1).mean()), times={})
        for ti, t in enumerate(cfg['readout_times']):
            host = code[ti, li, :, :, :n]
            newN = ((host == 0) & free).sum(-1)[:, ok]                      # B,eligible
            newG = ((host == 1) & (c0[li] != 1)).sum(-1)[:, ok]
            entry = {}
            for b, (name, kind, dose) in enumerate(names):
                e = dict(host_new_N_total=int(newN[b].sum()), host_new_G_total=int(newG[b].sum()),
                         host_original_N_reverted=int(((c0[li] == 0) & (host[b] != 0))[ok].sum()),
                         host_original_N_total=int((c0[li] == 0)[ok].sum()))
                if kind:
                    added = code[ti, li, b, :, n:n+dose][ok]
                    e['added_cells'] = int(added.size)
                    e['added_band_counts'] = [int((added == k).sum()) for k in range(4)]
                    e['host_new_N_minus_untouched'] = paired(newN[b], newN[0])
                    e['host_new_G_minus_untouched'] = paired(newG[b], newG[0])
                    whole = np.concatenate([host[b][ok], added], 1)
                    e['whole_population_band_fractions'] = [float((whole == k).mean()) for k in range(4)]
                    if kind == 'N':
                        c = [i for i, (_, kk, dd) in enumerate(names) if kk == 'coactive' and dd == dose][0]
                        e['host_new_N_minus_coactive_addition'] = paired(newN[b], newN[c])
                        e['host_new_G_minus_coactive_addition'] = paired(newG[b], newG[c])
                else:
                    e['whole_population_band_fractions'] = [float((host[b][ok] == k).mean()) for k in range(4)]
                entry[name] = e
            row['times'][str(t)] = entry
        rows.append(row)
    return rows


def summarize(cfg, fine, coarse, reference=None):
    rows, crows = readouts(cfg, fine), readouts(cfg, coarse)
    gap = max(abs(x-y) for a, b in zip(rows, crows) for t in a['times'] for name in a['times'][t]
              for x, y in zip(a['times'][t][name]['whole_population_band_fractions'], b['times'][t][name]['whole_population_band_fractions']))
    lim = cfg['limits']
    checks = [dict(name='finite', value=float(not (np.isfinite(fine['final_state']).all() and np.isfinite(coarse['final_state']).all())), limit=0.),
              dict(name='fine_coarse_band_fraction', value=float(gap), limit=lim['fine_coarse_fraction'])]
    if reference is not None:
        checks.append(dict(name='preparation_matches_noise_formation_v1', limit=lim['preparation_match'],
                           value=float(max(np.abs(fine['prep_state']-reference[0]).max(), np.abs(coarse['prep_state']-reference[1]).max()))))
    for c in checks:
        c['passed'] = bool(c['value'] <= c['limit'])
    return dict(version=cfg['version'], branches=[b[0] for b in branches(cfg)], conditions=rows, checks=checks,
                all_checks_pass=all(c['passed'] for c in checks))


def run(protocol, root):
    cfg = json.loads(Path(protocol).read_text())
    root = Path(root); root.mkdir(parents=True, exist_ok=False); (root/'source').mkdir()
    shutil.copy(protocol, root/'registration.json')
    for f in ('noise_addition.py', 'noise_removal.py', 'noise_formation.py'):
        shutil.copy(Path(__file__).with_name(f), root/'source'/f)
    started = time.perf_counter()
    fine = simulate(cfg); np.savez_compressed(root/'fine.npz', **fine)
    coarse = simulate(cfg, coarse=True); np.savez_compressed(root/'coarse.npz', **coarse)
    with np.load(cfg['parent']['arrays']) as z:
        parent = json.loads(Path(cfg['parent']['arrays']).with_name('registration.json').read_text())
        idx = [parent['omega_levels'].index(w) for w in cfg['omega_levels']]
        reference = z['state'][:, parent['readout_times'].index(cfg['addition_time'])][:, idx, 0]
    result = summarize(cfg, fine, coarse, reference)
    result.update(seconds=time.perf_counter()-started, protocol_sha256=digest(root/'registration.json'),
                  fine_sha256=digest(root/'fine.npz'), coarse_sha256=digest(root/'coarse.npz'))
    (root/'result.json').write_text(json.dumps(result, indent=2)+'\n')
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protocol', default=str(REPO/'docs/noise_addition_protocol.json'))
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    r = run(args.protocol, args.output)
    print(json.dumps(dict(all_checks_pass=r['all_checks_pass'], seconds=r['seconds'])))
