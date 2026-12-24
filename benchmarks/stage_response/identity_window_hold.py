"""Hold a uniform ligand source inside the computed transverse-instability window.

Registered in docs/identity_window_hold_protocol.json. Uses the unchanged
parent circuit and full ligand dynamics (shared finite pool and 16-cell ring).
A slow ramp brings the unseeded uniform population to a held source; a fixed
receptor seed is applied at T_SEED; growth and final types are then read out.
"""
import argparse
import hashlib
import json
import resource
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from embryo import identity_mode_ramp as M
from embryo.reporting import write_json

ROOT = Path(__file__).resolve().parents[2]
PROTOCOL = ROOT/'docs/identity_window_hold_protocol.json'
PARENT = ROOT/'docs/fresh_identity_protocol.json'
N = 16
HOLDS = (0.00505, 0.00516, 0.00530)
RAMP_END, T_SEED, T_END = 300., 500., 3000.
EPS = 1e-4
PROFILES = ('uniform', 'common', 'alternating_plus', 'alternating_minus', 'long_plus', 'long_minus')
TIMES = np.arange(0., T_END+1, 5.)


def src(t, hold):
    return hold*min(max(t, 0.)/RAMP_END, 1.)


def classify(G, Nn):
    d = G-Nn
    return np.where(d > .5, 1, np.where(d < -.5, -1, 0))  # 1 G-type, -1 N-type, 0 coexpressing


def run(task):
    resource.setrlimit(resource.RLIMIT_AS, (6*2**30, 6*2**30))
    context, hold, prof, method = task
    parent = json.loads(PARENT.read_text())
    model, graph = M.make_model(parent, context, N)
    y0 = M.initial(parent, context, 'uniform', N)
    sl = slice(4*N, 4*N+1) if context == 'shared' else slice(4*N, 5*N)

    def fun(t, y):
        out = model.augmented_rhs(t, y) if context == 'shared' else model.augmented_rhs(t, y, graph)
        out[sl] += src(t, hold)
        return out

    def jac(t, y):
        return model.augmented_jacobian(t, y) if context == 'shared' else model.augmented_jacobian(t, y, graph)
    started = time.monotonic()
    kw = dict(method=method, jac=jac, rtol=1e-10, atol=1e-12, max_step=1.)
    a = solve_ivp(fun, (0., T_SEED), y0, t_eval=TIMES[TIMES <= T_SEED], **kw)
    ys = a.y[:, -1].copy()
    cells = ys[:4*N].reshape(N, 4)
    pre_seed_spread = float(np.max(np.ptp(cells, axis=0)))
    cells[:, 2] *= 1+EPS*M.profile(prof, N)
    ys[:4*N] = cells.ravel()
    b = solve_ivp(fun, (T_SEED, T_END), ys, t_eval=TIMES[TIMES >= T_SEED], **kw)
    ok = bool(a.success and b.success)
    t = np.r_[a.t, b.t]
    Y = np.c_[a.y, b.y].T
    G = Y[:, 0:4*N:4]
    Nn = Y[:, 1:4*N:4]
    F = Y[:, sl].mean(axis=1)
    contrast = np.maximum(np.ptp(G, axis=1), np.ptp(Nn, axis=1))
    post = t >= T_SEED
    tp, cp = t[post], contrast[post]
    fit_mask = (tp >= T_SEED+50) & (tp <= T_SEED+600) & (cp > 1e-14) & (cp < 1e-2)
    rate = float(np.polyfit(tp[fit_mask], np.log(cp[fit_mask]), 1)[0]) if fit_mask.sum() >= 5 else None
    types = classify(G[-1], Nn[-1])
    res = dict(task=list(task), success=ok, message=b.message, seconds=time.monotonic()-started,
               uniform_state_at_seed=Y[np.searchsorted(t, T_SEED-1e-9), :4].tolist(),
               ligand_at_seed=float(F[np.searchsorted(t, T_SEED-1e-9)]), pre_seed_spread=pre_seed_spread,
               fitted_growth_rate=rate, fit_points=int(fit_mask.sum()), contrast_at_seed_plus_5=float(cp[1]),
               max_contrast=float(cp.max()), final_contrast=float(cp[-1]), final_ligand=float(F[-1]),
               final_G=G[-1].tolist(), final_N=Nn[-1].tolist(), n_G=int((types == 1).sum()),
               n_N=int((types == -1).sum()), n_coexpressing=int((types == 0).sum()),
               mixed=bool((types == 1).any() and (types == -1).any()), min_state=float(Y[:, :4*N].min()))
    name = '-'.join([context, f'{hold:.5f}', prof, method])
    np.savez_compressed(OUT/'cases'/f'{name}.npz', times=t, G=G, N=Nn, ligand=F, state=Y)
    return res


def main():
    global OUT
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', required=True)
    ap.add_argument('--workers', type=int, default=2)
    a = ap.parse_args()
    OUT = Path(a.output)
    (OUT/'cases').mkdir(parents=True, exist_ok=False)
    tasks = [(c, h, p, m) for c in ('shared', 'ring') for h in HOLDS for p in PROFILES for m in ('Radau', 'BDF')]
    with ProcessPoolExecutor(a.workers, initializer=_init, initargs=(str(OUT),)) as ex:
        results = list(ex.map(run, tasks))
    write_json(OUT/'cases.json', results)
    print('done', len(results), sum(r['success'] for r in results))


def _init(out):
    global OUT
    OUT = Path(out)


if __name__ == '__main__':
    main()
