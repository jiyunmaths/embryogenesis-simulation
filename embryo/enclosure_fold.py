"""Noise-free thresholds for loss of N dominance: single cell and small clusters.

Part A finds the constant ligand input at which the N-dominant fixed point of one
cell disappears. Part B places a host and k N-dominant neighbours in a coactive
background on a circulant graph of degree d, then lowers the edge conductance
quasi-statically and records where the host leaves the N-dominant band.
No noise, no fitting; kinetics are those of `noise_formation`.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from multiprocessing import get_context
from pathlib import Path
import shutil
import time

import numpy as np
from scipy.integrate import solve_ivp

from embryo.noise_formation import activity_bands, bounds, cell_terms, ligand_production

OFFSETS = {2: (1,), 3: (1, 8), 4: (1, 2), 6: (1, 2, 3)}


def adjacency(n, degree):
    A = np.zeros((n, n))
    for o in OFFSETS[degree]:
        for i in range(n):
            A[i, (i + o) % n] = A[(i + o) % n, i] = 1.
    if not (A.sum(1) == degree).all():
        raise ValueError('graph is not regular of the requested degree')
    return A


def neighbour_order(n, degree):
    """Host is cell 0; neighbours are filled +o, -o for each offset in order."""
    out = []
    for o in OFFSETS[degree]:
        for c in ((o) % n, (-o) % n):
            if c not in out:
                out.append(c)
    return out


def cell_rate(p, x, S):
    pG, dG, pN, dN, pR, dR, dE = cell_terms(p, x[..., 0], x[..., 1], x[..., 2], x[..., 3], S)
    return np.stack([pG - dG, pN - dN, pR - dR, dE], -1)


def population_rate(cfg, A, g, y):
    n = A.shape[0]
    x, F = y[:4*n].reshape(n, 4), y[4*n:]
    l = cfg['ligand_parameters']
    dF = ligand_production(l, x[:, 1]) - l['kdf']*F + g*(A @ F - A.sum(1)*F)
    return np.concatenate([cell_rate(cfg['parameters'], x, F).ravel(), dF])


def relax(fun, y, cfg, method):
    """Integrate in chunks until the largest rate is below the settle limit."""
    s = cfg['solver']
    for chunk in range(1, s['max_chunks'] + 1):
        sol = solve_ivp(lambda t, v: fun(v), (0., s['chunk']), y, method=method,
                        rtol=s['rtol'], atol=s['atol'])
        if not sol.success:
            raise RuntimeError(sol.message)
        y = sol.y[:, -1]
        if np.abs(fun(y)).max() < s['settle']:
            return y, True, chunk
    return y, False, chunk


def single_cell_states(cfg, method):
    p, B = cfg['parameters'], bounds(cfg['parameters'])
    hi, ok1, _ = relax(lambda v: cell_rate(p, v, cfg['N_state_input']), np.array([0., B[1], 0., 0.]), cfg, method)
    def background(v):
        d = cell_rate(p, v[:4], v[4])
        l = cfg['ligand_parameters']
        return np.append(d, ligand_production(l, v[1]) - l['kdf']*v[4])
    bg, ok2, _ = relax(background, np.append(cfg['initial_cell'], cfg['initial_ligand_concentration']), cfg, method)
    return hi, bg, ok1 and ok2


def fold(cfg, method, start, low, high, keeps):
    """Bisect the constant input between `low` (state kept) and `high` (state lost)."""
    p = cfg['parameters']
    settled = True
    def kept(S):
        nonlocal settled
        x, ok, _ = relax(lambda v: cell_rate(p, v, S), start, cfg, method)
        settled &= ok
        return keeps(x)
    if not kept(low) or kept(high):
        return dict(low=low, high=high, bracketed=False, settled=settled)
    while abs(high - low) > cfg['fold_bracket']:
        mid = .5*(low + high)
        low, high = (mid, high) if kept(mid) else (low, mid)
    x, _, _ = relax(lambda v: cell_rate(p, v, low), start, cfg, method)
    J = np.empty((4, 4))
    for k in range(4):
        e = np.zeros(4); e[k] = 1e-7
        J[:, k] = (cell_rate(p, x + e, low) - cell_rate(p, x - e, low))/2e-7
    return dict(low=float(low), high=float(high), bracketed=True, settled=settled,
                state_at_low=x.tolist(), largest_eigenvalue=float(np.linalg.eigvals(J).real.max()))


def sweep(cfg, method, degree, k):
    n, B, g0 = cfg['cells'], bounds(cfg['parameters']), cfg['edge_conductance']
    A = adjacency(n, degree)
    hi, bg, _ = single_cell_states(cfg, method)
    x = np.tile(bg[:4], (n, 1))
    cluster = [0] + neighbour_order(n, degree)[:k]
    x[cluster] = hi
    y = np.concatenate([x.ravel(), np.full(n, bg[4])])
    mult = np.array(cfg['conductance_multipliers'])
    out = dict(multiplier=mult, state=np.empty((len(mult), n, 4)), ligand=np.empty((len(mult), n)),
               settled=np.zeros(len(mult), bool), chunks=np.zeros(len(mult), int),
               cluster=np.array(cluster), transport_sum=np.zeros(len(mult)))
    for i, m in enumerate(mult):
        y, ok, chunks = relax(lambda v: population_rate(cfg, A, m*g0, v), y, cfg, method)
        F = y[4*n:]
        out['state'][i], out['ligand'][i] = y[:4*n].reshape(n, 4), F
        out['settled'][i], out['chunks'][i] = ok, chunks
        out['transport_sum'][i] = abs((A @ F - A.sum(1)*F).sum())
    out['codes'] = activity_bands(out['state'][..., 0], out['state'][..., 1], B)
    return out


def describe(cfg, data, fold_low):
    """Events on one downward sweep; multipliers are in units of the reference conductance."""
    mult, codes, cluster = data['multiplier'], data['codes'], data['cluster']
    host_N = codes[:, 0] == 0
    cluster_N = (codes[:, cluster] == 0).sum(1)
    margin = (fold_low - data['ligand'][:, 0])/fold_low
    def first_false(flags):
        idx = np.flatnonzero(~flags)
        return None if len(idx) == 0 else int(idx[0])
    hl, cl = first_false(host_N), first_false(cluster_N == len(cluster))
    narrow = host_N & (margin < cfg['narrow_margin'])
    if hl is not None:
        narrow[hl:] = False
    ref = int(np.argmin(np.abs(mult - 1.)))
    return dict(cluster_size=len(cluster), sustained_at_start=bool(host_N[0]),
                host_lost_at=None if hl is None else float(mult[hl]),
                host_last_N_at=None if hl in (None, 0) else float(mult[hl-1]),
                any_cluster_cell_lost_at=None if cl is None else float(mult[cl]),
                host_band_after_loss=None if hl is None else int(codes[hl, 0]),
                narrow_margin_points=int(narrow.sum()),
                narrow_margin_range=[float(mult[narrow].min()), float(mult[narrow].max())] if narrow.any() else None,
                at_reference=dict(host_N=bool(host_N[ref]), host_input=float(data['ligand'][ref, 0]),
                                  margin=float(margin[ref]), cluster_N=int(cluster_N[ref]),
                                  bands=[int((codes[ref] == b).sum()) for b in range(4)]),
                all_settled=bool(data['settled'].all()), max_transport_sum=float(data['transport_sum'].max()),
                min_state=float(min(data['state'].min(), data['ligand'].min())))


def worker(cfg, root, method):
    root = Path(root)
    B = bounds(cfg['parameters'])
    hi, bg, ok = single_cell_states(cfg, method)
    r = cfg['fold_search']
    upper = fold(cfg, method, hi, r['N_low'], r['N_high'], lambda x: x[1]/B[1] > .5)
    g_start, ok_g, _ = relax(lambda v: cell_rate(cfg['parameters'], v, r['N_high']), hi, cfg, method)
    lower = fold(cfg, method, g_start, r['G_high'], r['G_low'], lambda x: x[0]/B[0] > .5)
    arrays, rows = {}, {}
    for degree, ks in cfg['conditions'].items():
        for k in ks:
            key = f'd{degree}_k{k}'
            d = sweep(cfg, method, int(degree), k)
            for name, v in d.items():
                arrays[key + '/' + name] = v
            rows[key] = describe(cfg, d, upper['low'])
            (root/(method + '-progress.json')).write_text(json.dumps(dict(done=key)))
    np.savez_compressed(root/(method + '.npz'), N_state=hi, background=bg, **arrays)
    return dict(method=method, states_settled=bool(ok and ok_g), N_fold=upper, G_fold=lower,
                N_state=hi.tolist(), background=bg.tolist(),
                background_band=int(activity_bands(bg[0], bg[1], B)), rows=rows)


def summarize(cfg, results):
    a, b = (results[m] for m in cfg['methods'])
    lim, checks = cfg['limits'], []
    def check(name, value, limit):
        checks.append(dict(name=name, value=float(value), limit=float(limit), passed=bool(value <= limit)))
    for r in (a, b):
        m = r['method']
        check(m+'/states_settled', not r['states_settled'], 0)
        check(m+'/N_fold_bracketed', not (r['N_fold']['bracketed'] and r['N_fold']['settled']), 0)
        if r['N_fold']['bracketed']:
            check(m+'/N_fold_width', r['N_fold']['high'] - r['N_fold']['low'], lim['fold_width'])
            check(m+'/N_fold_stable_at_low', r['N_fold']['largest_eigenvalue'], 0)
        check(m+'/all_settled', sum(not v['all_settled'] for v in r['rows'].values()), 0)
        check(m+'/transport', max(v['max_transport_sum'] for v in r['rows'].values()), lim['transport_sum'])
        check(m+'/nonnegative', -min(v['min_state'] for v in r['rows'].values()), lim['negative_state'])
    if a['N_fold']['bracketed'] and b['N_fold']['bracketed']:
        check('methods/N_fold', abs(a['N_fold']['low'] - b['N_fold']['low']), lim['method_fold'])
    events = sum(a['rows'][k][f] != b['rows'][k][f] for k in a['rows']
                 for f in ('host_lost_at', 'any_cluster_cell_lost_at', 'sustained_at_start'))
    check('methods/events', events, 0)
    check('methods/reference_input', max(abs(a['rows'][k]['at_reference']['host_input'] -
                                             b['rows'][k]['at_reference']['host_input']) for k in a['rows']),
          lim['method_input'])
    corr = []
    for key, saved, tol in cfg['correspondence']:
        v = a['rows'][key]['at_reference']['host_input']
        corr.append(dict(condition=key, value=v, saved=saved, limit=tol, passed=bool(abs(v - saved) <= tol)))
    return dict(version=cfg['version'], complete=True, primary=a, secondary=b, checks=checks,
                numerical_pass=all(c['passed'] for c in checks), correspondence=corr,
                correspondence_pass=all(c['passed'] for c in corr))


def run(protocol, root):
    cfg = json.loads(Path(protocol).read_text())
    root = Path(root)
    root.mkdir(parents=True, exist_ok=False)
    (root/'source').mkdir()
    shutil.copyfile(protocol, root/'registration.json')
    hashes = {}
    for path in (Path(__file__), Path(__file__).with_name('noise_formation.py')):
        shutil.copyfile(path, root/'source'/path.name)
        hashes[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    (root/'sources.json').write_text(json.dumps(hashes, indent=2))
    started = time.perf_counter()
    with ProcessPoolExecutor(max_workers=2, mp_context=get_context('spawn')) as pool:
        jobs = [pool.submit(worker, cfg, str(root), m) for m in cfg['methods']]
        results = {j.result()['method']: j.result() for j in jobs}
    result = summarize(cfg, results)
    result['elapsed_seconds'] = time.perf_counter() - started
    (root/'result.json').write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protocol', default='docs/enclosure_fold_protocol.json')
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    r = run(args.protocol, args.output)
    print(json.dumps(dict(numerical_pass=r['numerical_pass'], correspondence_pass=r['correspondence_pass'],
                          elapsed_seconds=r['elapsed_seconds'])))
