"""high-both-progenitor-v1: spread versus an unrepressed shared drive (DRAFT runner).

Part S reads saved sham end states of progenitor-repair-v1 (no integration).
Part H integrates 16-cell shared-pool populations of the published circuit plus
an ERK-independent drive vA*A_i(t) added to GATA6 and NANOG production outside
the mutual-repression factors, with intrinsic noise (projected Euler-Maruyama,
progenitor-formation-v1 noise law) and paired fine/coarse timesteps.

Protocol draft: docs/high_both_progenitor_protocol_DRAFT.md. Not registered.
"""
from __future__ import annotations

import argparse
import json
import math
import platform
import resource
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import scipy
from scipy.integrate import solve_ivp
from scipy.optimize import fsolve

from benchmarks.stage_response import identity_gaps_battery as X
from benchmarks.stage_response import progenitor_repair as P
from embryo.noise_formation import activity_bands, cell_terms, ligand_production
from embryo.reporting import write_json

REPO = Path(__file__).resolve().parents[2]
OUTROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
PROTOCOL = REPO/'docs/high_both_progenitor_protocol.json'
REPAIR_ROWS = OUTROOT/'progenitor-repair-v1/rows.json'
CALIBRATION_CELLS = OUTROOT/'saiz2016-stage-response/prepared/calibration_cells.json'

SEED = 20261125
N0 = 16
VA = 1.0
OMEGA = 100.
TAUS = (50., 200.)
ASYNC_CV = 0.30
GAIN_CV = 0.10
HISTORIES = 24
PILOT_HISTORY = 999            # design-stage pilot only; not in the registered set
FINE = 0.00125
PER_UNIT = 800                 # fine steps per model time unit
TAIL = 600                     # deterministic units after noise stops
ABRUPT_NOISE = math.ceil(50.*math.log(1000.))
F_REF = 0.0625
HB_FRACTION = 0.8
ARMS = ('sync', 'async', 'wide', 'gain', 'abrupt')
WIDE_SPAN = 600.               # wide arm: release delays uniform on [0, WIDE_SPAN]
OP_ARMS = ('async', 'wide', 'gain')
OPS = ('sham', 'remove_N2', 'remove_G2')
S_NOISE = (0.1, 0.3, 0.6)
S_REPS = 256
H2_CV = 0.10
H2_REPS = 256
CODES = {0: 'N', 1: 'G', 2: 'C', 3: 'O', 4: 'HB'}
LIMITS = dict(start_residual=1e-10, budget=1e-10, fine_coarse_band_fraction=0.03, fine_coarse_mean_GN=0.03,
              projection_hit_fraction=0.05, normalized_projection_rate=0.005, reference_endpoint=2e-3,
              reference_solver=1e-6)
REFERENCE_CASES = (('sync', 50.), ('sync', 200.), ('async', 50.), ('wide', 50.), ('gain', 50.))


# ---------------------------------------------------------------- model
def params():
    return P.params()


def lig():
    return P.ligand()


def bounds(p):
    return np.array([(p['vsg1']+p['vsg2']+VA)/p['kdg'], (p['vsn1']+p['vsn2']+VA)/p['kdn'],
                     (p['vsfr1']+p['vsfr2'])/p['kdfr'], 1.])


def published_bounds(p):
    return np.array([(p['vsg1']+p['vsg2'])/p['kdg'], (p['vsn1']+p['vsn2'])/p['kdn']])


def terms(p, x, F, A, gain):
    """Production and loss of G, N, R (drive added outside repression) and net ERK rate."""
    G, N, R, E = x[..., 0], x[..., 1], x[..., 2], x[..., 3]
    pG, dG, pN, dN, pR, dR, _ = cell_terms(p, G, N, R, E, F)
    dE = gain*p['va']*R*F/(F+p['Kd'])*(1-E)/(p['Ka']+1-E)-p['vin']*E/(p['Ki']+E)
    return pG+VA*A, dG, pN+VA*A, dN, pR, dR, dE


def drift(p, l, x, F, A, gain):
    pG, dG, pN, dN, pR, dR, dE = terms(p, x, F, A, gain)
    dx = np.stack([pG-dG, pN-dN, pR-dR, dE], axis=-1)
    q = ligand_production(l, x[:, 1])
    return dx, float(q.mean()-l['kdf']*F), float(q.mean())


def single_stable_states(p, F, A=0., seeds=7):
    """Stable single-cell states at fixed F and drive A (gain 1)."""
    found = []
    ub = bounds(p)
    for g in np.linspace(0, ub[0], seeds):
        for n in np.linspace(0, ub[1], seeds):
            for e in (0.1, 0.5, 0.9):
                f = lambda y: drift(p, lig(), y[None, :], F, A, 1.)[0][0]
                y, _, ier, _ = fsolve(f, np.r_[g, n, 3., e], full_output=True, xtol=1e-13)
                if ier != 1 or np.abs(f(y)).max() > 1e-10 or (y < -1e-12).any() or y[3] > 1:
                    continue
                if np.linalg.eigvals(numjac(f, y)).real.max() >= 0:
                    continue
                if not any(np.abs(y-z).max() < 1e-6 for z in found):
                    found.append(y)
    return found


def numjac(f, y, h=1e-7):
    f0 = np.asarray(f(y))
    J = np.empty((len(f0), len(y)))
    for j in range(len(y)):
        e = np.zeros_like(y); e[j] = h*max(1., abs(y[j]))
        J[:, j] = (np.asarray(f(y+e))-np.asarray(f(y-e)))/(2*e[j])
    return J


def lineage_refs(p):
    """Published N-band NANOG and G-band GATA6 levels at F_REF (no drive)."""
    B = published_bounds(p)
    st = single_stable_states(p, F_REF, 0.)
    codes = [int(activity_bands(np.array([y[0]]), np.array([y[1]]), B)[0]) for y in st]
    n = [y for y, c in zip(st, codes) if c == 0]
    g = [y for y, c in zip(st, codes) if c == 1]
    if len(n) != 1 or len(g) != 1:
        raise ValueError('expected one N-band and one G-band state at F_REF')
    return float(n[0][1]), float(g[0][0])


def classify(p, refs, G, N):
    """0 N, 1 G, 2 coactive, 3 other (published bands), 4 HB checked first."""
    code = activity_bands(G, N, published_bounds(p))
    code[(G >= HB_FRACTION*refs[1]) & (N >= HB_FRACTION*refs[0])] = 4
    return code


def homogeneous_point(p, l, A=1., guess=None):
    """Homogeneous population fixed point (cell + shared pool) at drive A, gain 1."""
    def f(z):
        dx, dF, _ = drift(p, l, z[None, :4], z[4], A, 1.)
        return np.r_[dx[0], dF]
    z0 = np.r_[1.9, 1.8, 3., 0.5, 0.1] if guess is None else guess
    z, _, ier, _ = fsolve(f, z0, full_output=True, xtol=1e-14)
    res = float(np.abs(f(z)).max())
    Jh = numjac(f, z)
    cell = lambda y: drift(p, l, y[None, :], z[4], A, 1.)[0][0]
    Jc = numjac(cell, z[:4])
    return dict(state=z[:4], F=float(z[4]), residual=res, ier=int(ier),
                homogeneous_max_real=float(np.linalg.eigvals(Jh).real.max()),
                antisymmetric_max_real=float(np.linalg.eigvals(Jc).real.max()))


# ---------------------------------------------------------------- arms
def tau_vector(arm, tau, h):
    if arm == 'async':
        return tau*X.lognormal(np.random.default_rng([SEED, 2, h]), ASYNC_CV, N0)
    return np.full(N0, tau)


def gain_vector(arm, h):
    if arm == 'gain':
        return X.lognormal(np.random.default_rng([SEED, 1, h]), GAIN_CV, N0)
    return np.ones(N0)


def delay_vector(arm, h):
    if arm == 'wide':
        return WIDE_SPAN*np.random.default_rng([SEED, 3, h]).uniform(0., 1., N0)
    return np.zeros(N0)


def noise_units(arm, taus, delays=0.):
    if arm == 'abrupt':
        return ABRUPT_NOISE
    return math.ceil(float(np.max(np.asarray(delays)+np.asarray(taus)*math.log(1000.))))


def drive(arm, taus, t, delays=0.):
    if arm == 'abrupt':
        return np.zeros_like(taus, dtype=float)
    return np.exp(-np.maximum(t-delays, 0.)/taus)


# ---------------------------------------------------------------- integrator
class Batch:
    """All histories of one (arm, tau, op) at one timestep; removed cells are masked."""

    def __init__(self, p, l, x0, F0, gains, taus, dt, noise, delays=None):
        H = gains.shape[0]
        self.delays = np.zeros_like(taus) if delays is None else delays
        self.p, self.l, self.dt, self.noise = p, l, dt, noise
        self.x = np.broadcast_to(np.asarray(x0, float), (H, N0, 4)).copy()
        self.F = np.full(H, float(F0)); self.F0 = float(F0)
        self.alive = np.ones((H, N0), bool)
        self.gains, self.taus = gains, taus
        self.Pint = np.zeros(H); self.Dint = np.zeros(H); self.max_budget = np.zeros(H)
        self.hits = np.zeros(H, np.int64); self.cell_steps = np.zeros(H, np.int64)
        self.correction = np.zeros((H, 4))

    def step(self, t, arm, xi, noise_mask):
        p, x, F, dt, alive = self.p, self.x, self.F, self.dt, self.alive
        A = drive(arm, self.taus, t, self.delays)
        pG, dG, pN, dN, pR, dR, dE = terms(p, x, F[:, None], A, self.gains)
        new = np.empty_like(x)
        for j, (prod, loss) in enumerate(((pG, dG), (pN, dN), (pR, dR))):
            new[..., j] = x[..., j]+dt*(prod-loss)
            if xi is not None and self.noise:
                new[..., j] += np.sqrt(dt*(prod+loss)/OMEGA)*xi[..., j]*noise_mask[:, None]
        new[..., 3] = x[..., 3]+dt*dE
        new[~alive] = x[~alive]
        low = (new < 0.) & alive[..., None]
        high = (new[..., 3] > 1.) & alive
        self.hits += low.sum((1, 2))+high.sum(1); self.cell_steps += alive.sum(1)
        self.correction += (-np.minimum(new, 0.)*alive[..., None]).sum(1)
        self.correction[:, 3] += (np.maximum(new[..., 3]-1., 0.)*alive).sum(1)
        np.maximum(new, 0., out=new)
        np.minimum(new[..., 3], 1., out=new[..., 3])
        q = (ligand_production(self.l, x[..., 1])*alive).sum(1)/alive.sum(1)
        self.Pint += dt*q
        self.Dint += dt*self.l['kdf']*F
        self.F = F+dt*(q-self.l['kdf']*F)
        self.x = new
        scale = np.maximum(self.F0, np.maximum(abs(self.Pint), abs(self.Dint)))
        np.maximum(self.max_budget, abs(self.F-self.F0-self.Pint+self.Dint)/scale, out=self.max_budget)
        if not (np.isfinite(new).all() and np.isfinite(self.F).all() and (self.F >= 0).all()):
            raise FloatingPointError('nonfinite or negative state')


def run_batch(arm, tau, op, histories, out_dir=None, noise=True, horizon=None, capture=False):
    """One (arm, tau, op) over histories, both timestep levels, per-(history, cell) noise streams.

    Noise stops per history at its own noise_units; all histories end at the common
    horizon max(noise_units)+TAIL (or `horizon`)."""
    histories = list(histories)
    H = len(histories)
    p, l = params(), lig()
    refs = lineage_refs(p)
    start = homogeneous_point(p, l, 1.)
    taus = np.stack([tau_vector(arm, tau, h) for h in histories])
    gains = np.stack([gain_vector(arm, h) for h in histories])
    delays = np.stack([delay_vector(arm, h) for h in histories])
    nunits = np.array([noise_units(arm, t, d) for t, d in zip(taus, delays)])
    units = horizon if horizon is not None else int(nunits.max())+TAIL
    gens = [[np.random.default_rng([SEED, 7, h, c]) for c in range(N0)] for h in histories]
    levels = [Batch(p, l, start['state'], start['F'], gains, taus, FINE, noise, delays),
              Batch(p, l, start['state'], start['F'], gains, taus, 2*FINE, noise, delays)]
    cls_rec = np.full((2, units, H, N0), -1, np.int8)
    GN_rec = np.full((2, units, H, N0, 2), np.nan, np.float32)
    F_rec = np.empty((2, units, H))
    states = np.empty((2, units, H, 4*N0+1)) if capture else None
    t_op = [[None]*H for _ in levels]
    op_info = [[None]*H for _ in levels]
    started = time.monotonic()
    for u in range(units):
        mask = (u < nunits) & noise
        z = None
        if mask.any():
            z = np.empty((PER_UNIT, H, N0, 3))
            for hi in range(H):
                for c in range(N0):
                    z[:, hi, c] = gens[hi][c].standard_normal((PER_UNIT, 3))
        for k in range(PER_UNIT):
            levels[0].step(u+k*FINE, arm, None if z is None else z[k], mask)
            if k % 2 == 1:
                xi = None if z is None else (z[k-1]+z[k])/np.sqrt(2.)
                levels[1].step(u+(k-1)*FINE, arm, xi, mask)
        for li, lev in enumerate(levels):
            cls = classify(p, refs, lev.x[..., 0], lev.x[..., 1])
            cls[~lev.alive] = -1
            cls_rec[li, u] = cls
            GN_rec[li, u] = np.where(lev.alive[..., None], lev.x[..., :2], np.nan)
            F_rec[li, u] = lev.F
            if capture:
                states[li, u] = np.concatenate([lev.x.reshape(H, -1), lev.F[:, None]], axis=1)
            if arm in OP_ARMS:
                for hi in range(H):
                    if t_op[li][hi] is not None:
                        continue
                    c = cls[hi]
                    if (c == 0).sum() >= 2 and (c == 1).sum() >= 2 and np.isin(c, (2, 4)).sum() >= 4:
                        t_op[li][hi] = u+1
                        info = dict(op_ids=np.flatnonzero(lev.alive[hi]).tolist(), op_cls=c[lev.alive[hi]].tolist(),
                                    removed=[])
                        if op != 'sham':
                            drop = np.flatnonzero(c == (0 if op == 'remove_N2' else 1))[:2]
                            lev.alive[hi, drop] = False
                            info['removed'] = drop.tolist()
                        op_info[li][hi] = info
    seconds = time.monotonic()-started
    name = f"{arm}-{int(tau)}-{op}{'' if noise else '-det'}"
    if out_dir is not None:
        path = Path(out_dir)/'cases'/f'{name}.npz'
        np.savez_compressed(path, cls=cls_rec, GN=GN_rec, F=F_rec, histories=np.array(histories), taus=taus, gains=gains, delays=delays)
        sha = X.B.digest(path)
    rows = []
    for hi, h in enumerate(histories):
        lv = []
        for li, lev in enumerate(levels):
            present = np.flatnonzero(lev.alive[hi])
            end_cls = cls_rec[li, -1, hi, present]
            info = op_info[li][hi] or dict(op_ids=None, op_cls=None, removed=[])
            lv.append(dict(level=li, t_op=t_op[li][hi], **info, end_ids=present.tolist(), end_cls=end_cls.tolist(),
                           end_G=lev.x[hi, present, 0].tolist(), end_N=lev.x[hi, present, 1].tolist(),
                           F_end=float(lev.F[hi]),
                           constant_last_100=bool((cls_rec[li, -101:, hi][:, present] == end_cls[None, :]).all()),
                           budget=float(lev.max_budget[hi]), hit_fraction=float(lev.hits[hi]/max(lev.cell_steps[hi], 1)),
                           projection_rate=float((lev.correction[hi]/(N0*units*bounds(p))).max())))
        row = dict(task=[arm, tau, h, op], noise=noise, index=hi, units=units, noise_units=int(nunits[hi]),
                   taus=taus[hi].tolist(), gains=gains[hi].tolist(), delays=delays[hi].tolist(), start_F=start['F'], levels=lv,
                   seconds=seconds/H)
        if out_dir is not None:
            row.update(file=f'cases/{name}.npz', sha=sha)
        rows.append(row)
    return (rows, states) if capture else rows


# ---------------------------------------------------------------- deterministic references
def reference(case, out_dir=None):
    """Noise-off EM (both levels) versus BDF and Radau at every unit sample, history 0."""
    arm, tau = case
    p, l = params(), lig()
    start = homogeneous_point(p, l, 1.)
    taus, gains, delays = tau_vector(arm, tau, 0), gain_vector(arm, 0), delay_vector(arm, 0)
    units = noise_units(arm, taus, delays)+TAIL
    _, states = run_batch(arm, tau, 'sham', [0], noise=False, horizon=units, capture=True)
    em_states = states[:, :, 0]

    def rhs(t, y):
        x = y[:4*N0].reshape(N0, 4)
        dx, dF, _ = drift(p, l, x, y[4*N0], drive(arm, taus, t, delays), gains)
        return np.r_[dx.ravel(), dF]
    y0 = np.r_[np.tile(start['state'], N0), start['F']]
    tt = np.arange(1, units+1, dtype=float)
    sols = {m: solve_ivp(rhs, (0., float(units)), y0, method=m, t_eval=tt, rtol=1e-9, atol=1e-11, max_step=1.)
            for m in ('BDF', 'Radau')}
    scale = np.r_[np.tile(bounds(p), N0), start['F']]
    out = dict(case=[arm, tau], success={m: bool(s.success) for m, s in sols.items()})
    out['solver_difference'] = float(np.abs((sols['BDF'].y-sols['Radau'].y).T/scale).max())
    out['em_difference'] = [float(np.abs((em_states[li]-sols['BDF'].y.T)/scale).max()) for li in range(2)]
    return out


# ---------------------------------------------------------------- Part S
def auc(a, b):
    a, b = np.asarray(a)[:, None], np.asarray(b)[None, :]
    return float(np.mean(a > b)+0.5*np.mean(a == b))


def anchor_slopes(p):
    """Per-marker log-linear map from data-log to model-log units, matching the
    starting-littermate (sp) k-means EPI/PRE medians to the published lineage
    states at F_REF. Returns model-log units per data-log unit."""
    cells = json.loads(CALIBRATION_CELLS.read_text())
    sp = [r for r in cells if r['Xpoint'] == 'sp' and r['Treatment'] == 'Littermate' and r['TE_ICM'] == 'ICM']
    med = lambda k, ch: float(np.median([float(r[ch]) for r in sp if r['Identity.km'] == k]))
    st = single_stable_states(p, F_REF, 0.)
    B = published_bounds(p)
    codes = [int(activity_bands(np.array([y[0]]), np.array([y[1]]), B)[0]) for y in st]
    nb = [y for y, c in zip(st, codes) if c == 0][0]; gb = [y for y, c in zip(st, codes) if c == 1][0]
    sN = math.log(nb[1]/gb[1])/(med('EPI', 'CH5.ebLogCor')-med('PRE', 'CH5.ebLogCor'))
    sG = math.log(gb[0]/nb[0])/(med('PRE', 'CH4.ebLogCor')-med('EPI', 'CH4.ebLogCor'))
    return dict(N=sN, G=sG)


def part_s():
    rows = json.loads(REPAIR_ROWS.read_text())
    shams = [r for r in rows if r['task'][4] == 'sham' and r['task'][6] == 'BDF' and not r.get('skipped')]
    p = params()
    slopes = anchor_slopes(p)
    rng = np.random.default_rng([SEED, 50])
    out = dict(anchor_slopes=slopes, populations=[])
    for r in shams:
        b = np.array(r['end_bands']); G = np.array(r['end_G']); N = np.array(r['end_N'])
        row = dict(arm=r['task'][1], spread=r['task'][2], pop=r['task'][3],
                   counts={k: int((b == k).sum()) for k in 'NGCO'})
        nb, gb, cb = b == 'N', b == 'G', b == 'C'
        if cb.any() and nb.any() and gb.any():
            row['latent'] = dict(N_high_over_C=auc(N[nb], N[cb]), G_high_over_C=auc(G[gb], G[cb]),
                                 C_over_low_N=auc(N[cb], N[gb]), C_over_low_G=auc(G[cb], G[nb]))
            noisy = {}
            for mapname, sl in (('unit', dict(N=1., G=1.)), ('anchor', slopes)):
                for s in S_NOISE:
                    vals = []
                    for _ in range(S_REPS):
                        Nm = N*np.exp(s*sl['N']*rng.standard_normal(N.size))
                        Gm = G*np.exp(s*sl['G']*rng.standard_normal(G.size))
                        vals.append([auc(Nm[nb], Nm[cb]), auc(Gm[gb], Gm[cb]), auc(Nm[cb], Nm[gb]), auc(Gm[cb], Gm[nb])])
                    noisy[f'{mapname}/{s}'] = np.mean(vals, axis=0).tolist()
            row['noisy_mean_auc'] = noisy
        out['populations'].append(row)
    return out


# ---------------------------------------------------------------- tasks, gates, items
def tasks(histories, noise=True):
    """Batches: (arm, tau, op, histories, noise)."""
    hs = tuple(histories)
    out = [('abrupt', 0., 'sham', hs, noise)]
    for tau in TAUS:
        out.append(('sync', tau, 'sham', hs, noise))
        for arm in OP_ARMS:
            for op in OPS:
                out.append((arm, tau, op, hs, noise))
    return out


def spearman_noisy(G, N, cv, reps, rng):
    s = np.sqrt(np.log(1+cv**2))
    vals = []
    for _ in range(reps):
        g = G*np.exp(s*rng.standard_normal(G.size)); n = N*np.exp(s*rng.standard_normal(N.size))
        vals.append(X.rho(g, n))
    return float(np.mean(vals))


def gates(rows, refs_rows, start):
    lv = [v for r in rows for v in r['levels']]
    g = {}
    g['start_residual'] = start['residual'] <= LIMITS['start_residual']
    g['start_stable'] = start['homogeneous_max_real'] < 0 and start['antisymmetric_max_real'] < 0
    g['budget'] = max(v['budget'] for v in lv) <= LIMITS['budget']
    g['projection_hits'] = max(v['hit_fraction'] for v in lv) <= LIMITS['projection_hit_fraction']
    g['projection_rate'] = max(v['projection_rate'] for v in lv) <= LIMITS['normalized_projection_rate']
    g['constant_last_100'] = all(v['constant_last_100'] for v in lv)
    fr, gn = fine_coarse(rows)
    g['fine_coarse_band_fraction'] = fr <= LIMITS['fine_coarse_band_fraction']
    g['fine_coarse_mean_GN'] = gn <= LIMITS['fine_coarse_mean_GN']
    if refs_rows:
        g['reference_endpoint'] = all(max(r['em_difference']) <= LIMITS['reference_endpoint'] for r in refs_rows)
        g['reference_solver'] = all(r['solver_difference'] <= LIMITS['reference_solver'] and all(r['success'].values())
                                    for r in refs_rows)
    values = dict(budget=max(v['budget'] for v in lv), hit_fraction=max(v['hit_fraction'] for v in lv),
                  projection_rate=max(v['projection_rate'] for v in lv),
                  fine_coarse_band_fraction=fr, fine_coarse_mean_GN=gn,
                  reference_endpoint=max((max(r['em_difference']) for r in refs_rows), default=None),
                  reference_solver=max((r['solver_difference'] for r in refs_rows), default=None),
                  start=start)
    return g, values


def fine_coarse(rows):
    """Max over (arm, tau, op) groups of end band-fraction and mean G,N differences."""
    B = published_bounds(params())
    groups = {}
    for r in rows:
        arm, tau, h, op = r['task']
        groups.setdefault((arm, tau, op, r['noise']), []).append(r)
    fr = gn = 0.
    for rs in groups.values():
        f, m = [], []
        for li in range(2):
            cls = np.concatenate([np.array(r['levels'][li]['end_cls']) for r in rs])
            f.append(np.array([(cls == c).mean() for c in range(5)]))
            m.append(np.array([np.mean(np.concatenate([r['levels'][li]['end_G'] for r in rs]))/B[0],
                               np.mean(np.concatenate([r['levels'][li]['end_N'] for r in rs]))/B[1]]))
        fr = max(fr, float(np.abs(f[0]-f[1]).max())); gn = max(gn, float(np.abs(m[0]-m[1]).max()))
    return fr, gn


class Cases:
    def __init__(self, out_dir):
        self.out, self.cache = Path(out_dir), {}

    def __call__(self, row):
        f = row['file']
        if f not in self.cache:
            with np.load(self.out/f) as a:
                self.cache[f] = {k: a[k] for k in ('cls', 'GN')}
        return self.cache[f]


def items(rows, out_dir):
    """Registered-item readouts per timestep level (level 0 primary)."""
    rows = [r for r in rows if r['noise']]
    by = {tuple(r['task']): r for r in rows}
    hist = sorted({r['task'][2] for r in rows})
    taus_present = sorted({r['task'][1] for r in rows if r['task'][0] == 'sync'})
    cases = Cases(out_dir)
    frac = lambda v: sum(bool(x) for x in v if x is not None)/max(1, sum(x is not None for x in v))
    res = {}
    refs = lineage_refs(params())
    for li in (0, 1):
        h1, h2, levels6 = [], [], []
        rng = np.random.default_rng([SEED, 60, li])
        for tau in taus_present:
            u6, u7 = math.ceil(tau*math.log(1/0.6))-1, math.ceil(tau*math.log(1/0.7))-1
            for h in hist:
                r = by[('sync', tau, h, 'sham')]; a = cases(r)
                h1.append(float((a['cls'][li, u6, r['index']] == 4).mean()))
                lv6 = a['GN'][li, u6, r['index']].astype(float)
                levels6.append(np.c_[lv6[:, 1]/refs[0], lv6[:, 0]/refs[1]])
                GN = a['GN'][li, u7, r['index']].astype(float)
                h2.append(spearman_noisy(GN[:, 0], GN[:, 1], H2_CV, H2_REPS, rng))

        def h3_ind(arm):
            vals = []
            for tau in taus_present:
                for h in hist:
                    r = by[(arm, tau, h, 'sham')]
                    cls = cases(r)['cls'][li, :, r['index']]
                    hit = np.flatnonzero(((cls == 0).sum(1) >= 2) & ((cls == 1).sum(1) >= 2))
                    vals.append(bool(hit.size and (cls[hit[0]] == 4).sum() >= 2))
            return vals
        h3w, h3a, h3s = h3_ind('wide'), h3_ind('async'), h3_ind('sync')

        def coexist_any(arm):
            """Descriptive: any sample with >= 2 HB and >= 2 committed (N or G) cells; which lineage first."""
            vals, first = [], {'N': 0, 'G': 0, 'none': 0}
            for tau in taus_present:
                for h in hist:
                    r = by[(arm, tau, h, 'sham')]
                    cls = cases(r)['cls'][li, :, r['index']]
                    vals.append(bool((((cls == 4).sum(1) >= 2) & (((cls == 0) | (cls == 1)).sum(1) >= 2)).any()))
                    t = np.flatnonzero(((cls == 0) | (cls == 1)).any(1))
                    first['none' if not t.size else ('N' if (cls[t[0]] == 0).any() else 'G')] += 1
            return dict(fraction=frac(vals), first_committed_lineage=first)
        h4 = {}
        for arm in ('sync', 'async', 'wide', 'gain'):
            h4[arm] = []
            for tau in taus_present:
                for h in hist:
                    e = np.array(by[(arm, tau, h, 'sham')]['levels'][li]['end_cls'])
                    h4[arm].append(bool((e == 0).any() and (e == 1).any()))
        def compensation(arm):
            out = {'remove_N2': [], 'remove_G2': []}
            for tau in taus_present:
                for h in hist:
                    sham = by[(arm, tau, h, 'sham')]['levels'][li]
                    if sham['t_op'] is None:
                        continue
                    unc = [i for i, c in zip(sham['op_ids'], sham['op_cls']) if c in (2, 4)]
                    se = dict(zip(sham['end_ids'], sham['end_cls']))
                    for op, target in (('remove_N2', 0), ('remove_G2', 1)):
                        tr = by[(arm, tau, h, op)]['levels'][li]
                        if tr['t_op'] != sham['t_op']:
                            out[op].append(None); continue
                        te = dict(zip(tr['end_ids'], tr['end_cls']))
                        kept = [i for i in unc if i in te]
                        out[op].append(sum(te[i] == target for i in kept) > sum(se[i] == target for i in kept))
            return out

        def comp(v):
            return {**{op: dict(fraction=frac(x), evaluable=sum(y is not None for y in x),
                                mismatched_t_op=sum(y is None for y in x)) for op, x in v.items()},
                    'holds': bool(all(frac(x) >= 0.75 for x in v.values()))}
        lv = np.concatenate(levels6)
        res[f'level{li}'] = dict(
            H1_HB_robust=dict(min_fraction=min(h1), holds=bool(min(h1) >= 0.75)),
            HB_phase_levels_sync_A06=dict(median_N_over_ref=float(np.median(lv[:, 0])),
                                          median_G_over_ref=float(np.median(lv[:, 1])),
                                          quartiles_N=np.percentile(lv[:, 0], [25, 75]).tolist(),
                                          quartiles_G=np.percentile(lv[:, 1], [25, 75]).tolist()),
            H2_ordering=dict(fraction_above=float(np.mean(np.array(h2) > -0.5)), mean_rho=float(np.mean(h2)),
                             holds=bool(np.mean(np.array(h2) > -0.5) >= 0.75)),
            H3_coexistence=dict(wide_fraction=frac(h3w), sync_fraction=frac(h3s),
                                holds=bool(frac(h3w) >= 0.5 and frac(h3s) < 0.10)),
            H3b_modest_async=dict(async_fraction=frac(h3a), holds=bool(frac(h3a) >= 0.5)),
            HB_with_committed_any={a: coexist_any(a) for a in ('sync', 'async', 'wide', 'gain')},
            H4_both_lineages={**{a: frac(v) for a, v in h4.items()}, 'holds': bool(all(frac(v) >= 0.75 for v in h4.values()))},
            H5_compensation=comp(compensation('async')),
            H6_compensation_wide=comp(compensation('wide')))
    return res


def noise_end_agreement(rows, out_dir):
    """Fine vs coarse class fractions at each history's last noisy sample, max over (arm, tau, op) groups;
    and the fraction of operation histories whose t_op differs between levels."""
    cases = Cases(out_dir)
    groups = {}
    for r in rows:
        if r['noise']:
            arm, tau, h, op = r['task']
            groups.setdefault((arm, tau, op), []).append(r)
    worst = 0.
    for rs in groups.values():
        f = [[], []]
        for r in rs:
            c = cases(r)['cls'][:, r['noise_units']-1, r['index']]
            for li in range(2):
                f[li].append(c[li][c[li] >= 0])
        fr = [np.array([(np.concatenate(f[li]) == k).mean() for k in range(5)]) for li in range(2)]
        worst = max(worst, float(np.abs(fr[0]-fr[1]).max()))
    ops = [r for r in rows if r['noise'] and r['task'][0] in OP_ARMS]
    differ = sum(r['levels'][0]['t_op'] != r['levels'][1]['t_op'] for r in ops)/max(1, len(ops))
    return worst, differ


def check_replay(rows, out_dir):
    """Max |treated - sham| over samples before each history's t_op (should be exactly 0)."""
    by = {tuple(r['task']): r for r in rows}
    cases = Cases(out_dir)
    worst = 0.
    for (arm, tau, h, op), r in by.items():
        if op == 'sham':
            continue
        s = by[(arm, tau, h, 'sham')]
        a, b = cases(r)['GN'], cases(s)['GN']
        for li in (0, 1):
            t = r['levels'][li]['t_op'] or r['units']
            if t > 1:
                worst = max(worst, float(np.nanmax(np.abs(a[li, :t-1, r['index']]-b[li, :t-1, s['index']]))))
    return worst


def run_task(task, out_dir):
    resource.setrlimit(resource.RLIMIT_AS, (8*2**30, 8*2**30))
    if task[0] == 'reference':
        return dict(reference=reference(task[1]))
    arm, tau, op, hs, noise = task
    return dict(rows=run_batch(arm, tau, op, hs, out_dir, noise=noise))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--mode', choices=('precheck', 'pilot', 'smoke', 'run'), required=True)
    ap.add_argument('--output')
    ap.add_argument('--workers', type=int, default=4)
    a = ap.parse_args(argv)
    p, l = params(), lig()
    if a.mode == 'precheck':
        return precheck(p, l)
    out = Path(a.output); (out/'cases').mkdir(parents=True, exist_ok=False)
    if a.mode == 'pilot':
        todo = [t for t in tasks([PILOT_HISTORY]) if t[2] == 'sham']
        todo += [t for t in tasks([PILOT_HISTORY], noise=False) if t[2] == 'sham' and t[0] in OP_ARMS]
    elif a.mode == 'smoke':
        todo = [t for t in tasks([0, 1]) if t[1] in (0., 50.)] + [('reference', REFERENCE_CASES[0])]
    else:
        if not PROTOCOL.exists():
            raise SystemExit('not registered')
        todo = tasks(range(HISTORIES)) + [('reference', c) for c in REFERENCE_CASES]
    started = time.time()
    rows, refs, failures = [], [], []
    with ProcessPoolExecutor(max_workers=a.workers, mp_context=get_context('fork')) as ex:
        futs = {ex.submit(run_task, t, str(out)): t for t in todo}
        for f in as_completed(futs):
            try:
                r = f.result()
                if 'reference' in r:
                    refs.append(r['reference'])
                else:
                    rows.extend(r['rows'])
            except Exception as e:  # preserved, not rescued
                failures.append(dict(task=[str(x) for x in futs[f]], error=repr(e)))
    write_json(out/'rows.json', rows); write_json(out/'references.json', refs)
    start = homogeneous_point(p, l, 1.)
    start = {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in start.items()}
    g, values = gates(rows, refs, start)
    g['replay_identity'] = check_replay(rows, out) == 0.
    ne, td = noise_end_agreement(rows, out)
    values['fine_coarse_noise_end_band_fraction'] = ne; values['t_op_level_mismatch_fraction'] = td
    g['fine_coarse_noise_end'] = ne <= LIMITS['fine_coarse_band_fraction']
    g['complete'] = not failures
    result = dict(version='high-both-progenitor-v1', mode=a.mode, gates=g, gate_values=values, failures=failures,
                  tasks=len(todo), wall_seconds=time.time()-started, cpu_seconds=sum(r['seconds'] for r in rows),
                  python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__, platform=platform.platform())
    if a.mode == 'run':
        result['qualified'] = all(g.values())
        result['items'] = items(rows, out)
        result['part_S'] = part_s()
        result['protocol_sha256'] = X.B.digest(PROTOCOL)
    write_json(out/'result.json', result)
    if a.mode == 'smoke':
        try:  # exercise the item and Part S code; values are discarded unseen
            items(rows, out); part_s(); result['items_and_part_s_ran'] = True
        except Exception as e:
            result['items_and_part_s_ran'] = repr(e)
        write_json(out/'result.json', result)
        print(json.dumps(dict(gates=g, items_and_part_s_ran=result['items_and_part_s_ran'], failures=len(failures), wall=round(result['wall_seconds']),
                              cpu=round(result['cpu_seconds'])), default=str))
    return result


def precheck(p, l):
    """Homogeneous pool-coupled branch as the drive fades; classes and stability."""
    refs = lineage_refs(p)
    print('lineage refs N_Nband %.4f G_Gband %.4f' % refs)
    guess = None
    for A in (1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.25, 0.2, 0.15, 0.1, 0.05, 0.02, 0.0):
        hp = homogeneous_point(p, l, A, guess)
        guess = np.r_[hp['state'], hp['F']]
        c = int(classify(p, refs, np.array([hp['state'][0]]), np.array([hp['state'][1]]))[0])
        print(f"A {A:4.2f}: F {hp['F']:.5f} G {hp['state'][0]:.3f} N {hp['state'][1]:.3f} class {CODES[c]:2s} "
              f"res {hp['residual']:.1e} hom {hp['homogeneous_max_real']:+.4f} anti {hp['antisymmetric_max_real']:+.4f}")


if __name__ == '__main__':
    main()
