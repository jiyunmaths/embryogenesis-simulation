"""Graded plasticity from cell heterogeneity and expression noise (heterogeneity-noise-plasticity-v1).

Arm g1_n3_L (Kag2 = 0.55, vsn2 = 3, Kaf = 10.388), published receptor law, 16-cell shared pool, parent
states alternating_plus (8:8) and long_plus (5:11), relaxation 600, challenge from 600, follow-up 600.

Part H (deterministic): per-cell ERK-activation gain g_i (lognormal, mean 1, CV 0.05/0.10/0.20; 16 paired
draws), implemented as a per-cell ERK scale g_i * s. Sustained holds and complete-inhibition pulses.
Single-cell fold u_f in the effective ERK input u = e F/(F + Kd), by continuation.

Part N (stochastic): chemical-Langevin noise on G, N, R (system size omega 1000/300/100), ERK and pool
deterministic; Euler-Maruyama at paired step sizes; one relaxation per (start, omega), every challenge
branched from it with common random numbers.

Uncalibrated model units. Refuses to run until docs/heterogeneity_noise_plasticity_protocol.json exists.
"""
from __future__ import annotations

import argparse
import json
import os
import platform
import resource
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import scipy

from benchmarks.stage_response import receptor_split_plasticity as B
from benchmarks.stage_response import self_activation_plasticity as S
from benchmarks.stage_response import ligand_rescaled_self_activation as L
from benchmarks.stage_response import exposure_threshold as E
from benchmarks.stage_response import dose_duration_clamp as D
from embryo.network_formation import MeanLigandCircuit
from embryo.noise_formation import hill
from embryo.reporting import write_json

PROTOCOL = B.ROOT/'docs/heterogeneity_noise_plasticity_protocol.json'
REQUALIFY = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/dose-duration-requalify-v1')
ARM = E.ARM
STARTS = (D.EIGHT_EIGHT, D.FIVE_ELEVEN)
KW = dict(rtol=1e-12, atol=1e-14, max_step=1.)
RELAX, FOLLOW, SHAM_END = 600., 600., 1300.
U_F_KNOWN, U_F_TOL = 0.027714, 1e-5
# Part H
SEED = 20261121
CVS = (.05, .10, .20)
DRAWS = 16
RADAU_DRAWS = 4
HOLDS = (.5, .7, .8, .85, .9, .95)
HOLD_D = 600
COMPLETE = (.25, .5, .75, 1, 1.5, 2)
AMBIGUOUS = .005
# Part N
OMEGAS = (1000., 300., 100.)
POPULATIONS = 64
DT = .0025
WINDOW = 10.
N_COMPLETE = (.25, .5, .75, 1, 1.5, 2, 5)
PARTIAL_D = 100
PARTIAL = {D.EIGHT_EIGHT: (.80, .90), D.FIVE_ELEVEN: (.57, .67)}  # s_f - 0.05, s_f + 0.05
DETERMINISTIC_MID = {D.EIGHT_EIGHT: .5725, D.FIVE_ELEVEN: .8925}
HORIZON = 700.  # branches run from relaxation end to 1300
BOOTSTRAP_SEED, BOOTSTRAP = 7, 1000
CLIP_FLOOR = .01  # zero-boundary clipping is allowed only for values below this (box cuts are 0.2)


def install():
    D.install()
    B.KW = dict(KW)


def key(task):
    return '-'.join(map(str, task))


# ---------------------------------------------------------------- Part H model
class HeterogeneousPool(MeanLigandCircuit):
    """MeanLigandCircuit with one cell object per cell (per-cell ERK scale); same pool equation."""
    def rhs(self, t, state):
        y = np.asarray(state)
        cells = y[:4*self.n].reshape(self.n, 4)
        return np.r_[np.asarray([c.rhs(x, y[-1]) for c, x in zip(self.cells, cells)]).ravel(),
                     np.mean(self.production(y))-self.ligand['kdf']*y[-1]]

    def jacobian(self, t, state):
        y = np.asarray(state)
        J = np.zeros((self.n_variables, self.n_variables))
        for i, c in enumerate(self.cells):
            x = y[4*i:4*i+4]
            J[4*i:4*i+4, 4*i:4*i+4] = c.jacobian(x, y[-1])
            J[4*i:4*i+4, -1] = c.signal_derivative(x, y[-1])
            J[-1, 4*i+1] = self.production_slope(x[1])/self.n
        J[-1, -1] = -self.ligand['kdf']
        return J


def hetero_model(ref, g, s):
    base = B.shared_model(ARM, ref)
    m = HeterogeneousPool.__new__(HeterogeneousPool)
    m.__dict__.update(base.__dict__)
    m.cells = [L.make_cell(ARM, ref, float(gi)*s) for gi in g]
    return m


def gains(cv, draw):
    if cv == 0:
        return np.ones(B.N)
    z = np.random.default_rng([SEED, draw]).standard_normal(B.N)
    sig = np.sqrt(np.log(1+cv**2))
    return np.exp(sig*z-sig**2/2)


def kd():
    return L.arm_parameters(ARM)['Kd']


def h_tasks():
    tasks = []
    for p in STARTS:
        for cv in CVS:
            for draw in range(DRAWS):
                for m in (B.METHODS if draw < RADAU_DRAWS else ('BDF',)):
                    tasks.append(('H', cv, draw, p, 'sham', 1., 0, m))
                    tasks += [('H', cv, draw, p, 'inhibit', s, HOLD_D, m) for s in HOLDS]
                    tasks += [('H', cv, draw, p, 'inhibit', 0., d, m) for d in COMPLETE]
    return tasks


def zero_tasks():
    return [('H', 0., 0, p, 'sham', 1., 0, 'BDF') for p in STARTS]+[('H', 0., 0, p, 'inhibit', 0., 1, 'BDF') for p in STARTS]


def run_h(task):
    resource.setrlimit(resource.RLIMIT_AS, (6*2**30, 6*2**30))
    _, cv, draw, profile, ch, s, d, method = task
    ref = np.asarray(B.REF)
    started = time.monotonic()
    g = gains(cv, draw)
    y0 = B.parent_state(profile, method)
    base = hetero_model(ref, g, 1.)
    segs = [(0., RELAX, base, 1.)]
    if ch == 'sham':
        segs.append((RELAX, SHAM_END, base, 1.))
    else:
        mid = RELAX+d
        segs += [(RELAX, mid, hetero_model(ref, g, s), s), (mid, mid+FOLLOW, base, 1.)]
    times, states, ys = [], [], y0
    for k, (a, b, model, _) in enumerate(segs):
        t, Y = E.integrate(model, ys, a, b, method)
        times.append(t if k == 0 else t[1:])
        states.append(Y if k == 0 else Y[1:])
        ys = Y[-1]
    T, Y = np.concatenate(times), np.concatenate(states)
    k = 4*B.N
    scale = B.bounds(base, y0[k], 0.)
    phys = Y[:, :k+1]
    slack = max(0., float(np.max(-phys/scale)), float(np.max(phys/scale-1.)))
    bal = B.N*(Y[:, k]-y0[k])-(Y[:, -2]-Y[:, -1])
    budget = float(np.max(np.abs(bal))/max(1., B.N*abs(y0[k])))
    at = lambda t: Y[int(np.argmin(np.abs(T-t)))]
    u = lambda y, e: (g*e*y[k]/(y[k]+kd())).tolist()
    rel = at(RELAX)
    read = {'gains': g.tolist(), 'start': B.cell_summary(y0), 'relaxed': B.cell_summary(rel), 'u_relaxed': u(rel, 1.)}
    if ch != 'sham':
        ce, end = at(RELAX+d), at(RELAX+d+FOLLOW)
        read.update({'challenge_end': B.cell_summary(ce), 'end': B.cell_summary(end), 'u_challenge_end': u(ce, s),
                     'challenge_end_time_sampled': bool(np.min(np.abs(T-(RELAX+d))) < 1e-9)})
        f = segs[1][2].rhs(0., ce[:k+1])
        read['challenge_end_rate'] = float(np.max(np.abs(f)/scale))
    path = Path(B.OUT)/'cases'/f'{key(task)}.npz'
    np.savez_compressed(path, times=T, state=Y)
    return {'task': list(task), 'readouts': read, 'budget_relative_max': budget, 'physical_box_slack': slack,
            'seconds': time.monotonic()-started, 'saved_array_sha256': B.digest(path)}


def single_cell_fold(ref):
    """Fold of the single-cell G-high state in u = e F/(F + Kd), at fixed F = Kd (so e = 2u)."""
    Fc = kd()
    with np.load(REQUALIFY/'cases'/'free-alternating_plus-sham-1.0-0-BDF.npz') as f:
        T, Y = f['times'], f['state']
    y = Y[int(np.argmin(np.abs(T-RELAX)))]
    box = B.boxes(y[:4*B.N:4], y[1:4*B.N:4])
    x0 = y[:4*B.N].reshape(B.N, 4)[box == 1].mean(0)
    u0 = float(y[4*B.N]/(y[4*B.N]+Fc))
    cell = lambda u: L.make_cell(ARM, ref, u*(Fc+Fc)/Fc)
    f = lambda z, u: cell(u).rhs(z, Fc)
    J = lambda z, u: cell(u).jacobian(z, Fc)
    z0 = D.newton(lambda q: f(q, u0), lambda q: J(q, u0), x0)
    if z0 is None:
        return {'error': 'no single-cell G-high state at the relaxed 8:8 input'}
    targets = [round(u0-1e-4*i, 12) for i in range(1, int(u0/1e-4)+1)]
    pts, fold = D.follow(f, J, z0, u0, targets, L.make_cell(ARM, ref).upper_bounds, s_tol=5e-9)
    res = max(float(np.max(np.abs(f(z, u)))) for u, z in pts)
    return {'u0': u0, 'u_f': fold['last_s'] if fold else None, 'fold': fold, 'max_residual': res,
            'state_at_fold': pts[-1][1].tolist(), 'points': len(pts)}


# ---------------------------------------------------------------- Part N model
def arm_noise_parameters(ref):
    """Arm cell parameters and ligand parameters; the installed shared model already carries the rescaled Kaf."""
    lig = dict(B.shared_model(ARM, ref).ligand)
    if abs(lig['Kaf']-B.M.make_model(B.parameters(), 'shared', B.N)[0].ligand['Kaf']*L.kaf_scale(ARM)) > 1e-12:
        raise RuntimeError('ligand Kaf is not the arm value: install() not applied or applied twice')
    return L.arm_parameters(ARM), lig


def arm_terms(p, G, N, R, E_, F, e):
    """Production and loss for G, N, R and the net ERK rate (published receptor law, ERK scale e)."""
    pG = (p['vsg1']*hill(E_, p['Kag1'], p['r'])+p['vsg2']*hill(G, p['Kag2'], p['s']))*(1-hill(N, p['Kig'], p['q']))
    pN = (p['vsn1']*(1-hill(E_, p['Kin1'], p['u']))+p['vsn2']*hill(N, p['Kan'], p['v']))*(1-hill(G, p['Kin2'], p['w']))
    pR = p['vsfr2']*hill(G, p['Kafr'], 1)+p['vsfr1']*(1-hill(N, p['Kifr'], 1))
    act = e*p['va']*R*F/(F+p['Kd'])
    dE = act*(1-E_)/(p['Ka']+1-E_)-p['vin']*E_/(p['Ki']+E_)
    return pG, p['kdg']*G, pN, p['kdn']*N, pR, p['kdfr']*R, dE


class NoisyPool:
    """Arrays (branches, populations, cells, 4) and pool (branches, populations)."""
    def __init__(self, x, F, inv_omega, p, lig):
        self.x, self.F, self.inv_omega, self.p, self.l = x.copy(), F.copy(), inv_omega, p, lig
        self.clips, self.updates = 0, 0
        self.component_clips = np.zeros(4, dtype=np.int64)  # G, N, R below zero; E outside [0, 1]
        self.large_clips = 0  # clips of G, N or R from a value >= CLIP_FLOOR, or any E clip

    def step(self, dt, xi, e):
        x, F = self.x, self.F
        Fc = F[..., None]
        G, N, R, E_ = (x[..., k] for k in range(4))
        terms = arm_terms(self.p, G, N, R, E_, Fc, e[..., None, None] if np.ndim(e) else e)
        new = np.empty_like(x)
        for k in range(3):
            prod, loss = terms[2*k], terms[2*k+1]
            new[..., k] = x[..., k]+(prod-loss)*dt+np.sqrt((prod+loss)*self.inv_omega*dt)*xi[..., k]
        new[..., 3] = E_+terms[6]*dt
        q = self.l['basal']+self.l['vsf']*hill(N, self.l['Kaf'], self.l['z'])
        self.F = F+(q.mean(-1)-self.l['kdf']*F)*dt
        neg = new[..., :3] < 0
        ebad = (new[..., 3] < 0) | (new[..., 3] > 1)
        self.component_clips[:3] += neg.reshape(-1, 3).sum(0)
        self.component_clips[3] += int(ebad.sum())
        self.large_clips += int((neg & (x[..., :3] >= CLIP_FLOOR)).sum()+ebad.sum())
        self.clips += int(neg.sum()+ebad.sum())
        self.updates += new.size
        np.maximum(new, 0., out=new)
        np.minimum(new[..., 3], 1., out=new[..., 3])
        self.x = new


def n_branches(profile):
    out = [('sham', 1., 0.)]+[('inhibit', 0., float(d)) for d in N_COMPLETE]
    out += [('inhibit', float(s), float(PARTIAL_D)) for s in PARTIAL[profile]]
    return out


def n_jobs():
    return [('N', p, w) for p in STARTS for w in OMEGAS]


def run_n(job, populations=None, inv_omega_override=None):
    """One (start, omega): relaxation then all branches with common random numbers, fine and coarse."""
    resource.setrlimit(resource.RLIMIT_AS, (6*2**30, 6*2**30))
    _, profile, omega = job
    started = time.monotonic()
    P = POPULATIONS if populations is None else populations
    ref = np.asarray(B.REF)
    p, lig = arm_noise_parameters(ref)
    inv = 1./omega if inv_omega_override is None else inv_omega_override
    y0 = B.parent_state(profile, 'BDF')
    x0 = np.broadcast_to(y0[:4*B.N].reshape(B.N, 4), (1, P, B.N, 4))
    F0 = np.full((1, P), y0[4*B.N])
    rng = np.random.Generator(np.random.PCG64([SEED, STARTS.index(profile)]))
    pools = {'fine': NoisyPool(x0, F0, inv, p, lig), 'coarse': NoisyPool(x0, F0, inv, p, lig)}
    nr, nh, nw = round(RELAX/DT), round(HORIZON/DT), round(WINDOW/DT)
    if nr % 2 or nh % 2 or nw % 2:
        raise ValueError('segment lengths must be even numbers of fine steps')
    acc = {k: np.zeros((1, P, B.N, 2)) for k in pools}
    held = None
    for i in range(1, nr+1):
        xi = rng.standard_normal((P, B.N, 3))
        pools['fine'].step(DT, xi, 1.)
        if i > nr-nw:
            acc['fine'] += pools['fine'].x[..., :2]
        if i % 2:
            held = xi
        else:
            pools['coarse'].step(2*DT, (held+xi)/np.sqrt(2), 1.)
            if i > nr-nw:
                acc['coarse'] += 2*pools['coarse'].x[..., :2]
    relaxed = {k: acc[k][0]/nw for k in pools}
    br = n_branches(profile)
    nb = len(br)
    s_arr = np.array([b[1] for b in br])
    end_ch = np.array([round(b[2]/DT) for b in br])           # challenge end, steps after relaxation
    end_fu = end_ch+round(FOLLOW/DT)
    for k, pool in pools.items():
        pool.x = np.repeat(pool.x, nb, axis=0)
        pool.F = np.repeat(pool.F, nb, axis=0)
    out = {k: {'relaxed_GN': relaxed[k], 'challenge_end_GN': np.zeros((nb, P, B.N, 2)),
               'end_GN': np.zeros((nb, P, B.N, 2)), 'relaxed_F': pools[k].F[0].copy()} for k in pools}
    acc = {k: np.zeros((nb, P, B.N, 2)) for k in pools}
    for i in range(1, nh+1):
        xi = rng.standard_normal((P, B.N, 3))
        for k, pool in pools.items():
            if k == 'coarse' and i % 2:
                continue
            step, inc = (DT, xi) if k == 'fine' else (2*DT, (held+xi)/np.sqrt(2))
            e = np.where(i-(1 if k == 'fine' else 2) < end_ch, s_arr, 1.)  # ERK scale over this step
            pool.step(step, inc, e)
            w = 1. if k == 'fine' else 2.
            inwin = (i > end_fu-nw) & (i <= end_fu)
            if inwin.any():
                acc[k][inwin] += w*pool.x[inwin][..., :2]
            hit = (end_ch == i)
            if hit.any():
                out[k]['challenge_end_GN'][hit] = pool.x[hit][..., :2]
        if i % 2:
            held = xi
    for k in pools:
        out[k]['end_GN'] = acc[k]/nw
    arrays = {f'{k}_{name}': v for k, d in out.items() for name, v in d.items()}
    path = Path(B.OUT)/'cases'/f'{key(job)}.npz'
    np.savez_compressed(path, **arrays)
    return {'task': list(job), 'branches': [list(b) for b in br], 'populations': P,
            'clips': {k: pools[k].clips for k in pools}, 'updates': {k: pools[k].updates for k in pools},
            'component_clips': {k: pools[k].component_clips.tolist() for k in pools},
            'large_clips': {k: pools[k].large_clips for k in pools},
            'seconds': time.monotonic()-started, 'saved_array_sha256': B.digest(path)}


def deterministic_check(ref, profile):
    """omega -> infinity: noise-free EM relaxation against the BDF sham state at t = 600 (dose-duration-requalify-v1)."""
    p, lig = arm_noise_parameters(ref)
    y0 = B.parent_state(profile, 'BDF')
    pool = NoisyPool(y0[:4*B.N].reshape(1, 1, B.N, 4), np.full((1, 1), y0[4*B.N]), 0., p, lig)
    zero = np.zeros((1, B.N, 3))
    for _ in range(round(RELAX/DT)):
        pool.step(DT, zero, 1.)
    with np.load(REQUALIFY/'cases'/f'free-{profile}-sham-1.0-0-BDF.npz') as f:
        y = f['state'][int(np.argmin(np.abs(f['times']-RELAX)))]
    em = np.r_[pool.x[0, 0].ravel(), pool.F[0, 0]]
    return float(np.max(np.abs(em-y[:4*B.N+1])/S.arm_scale(ARM, ref)))


# ---------------------------------------------------------------- assessment: Part H
def h_masks(idx):
    out = {}
    for t, r in idx.items():
        if t[4] == 'sham' and t[7] == 'BDF':
            s = r['readouts']
            out[t[1:4]] = {'start': np.array(s['start']['box']) == 1,
                           'denominator': (np.array(s['start']['box']) == 1) & (np.array(s['relaxed']['box']) == 1)}
    return out


def h_assess(idx, masks, u_f):
    hold_rows, complete_rows = [], []
    for t, r in idx.items():
        if t[0] != 'H' or t[1] == 0 or t[4] != 'inhibit' or t[7] != 'BDF':
            continue
        (hold_rows if t[6] == HOLD_D else complete_rows).append((t, r))
    # H1
    n, right, excluded, wrong = 0, 0, 0, []
    for t, r in hold_rows:
        m = masks[t[1:4]]['denominator']
        u = np.array(r['readouts']['u_challenge_end'])
        box = np.array(r['readouts']['challenge_end']['box'])
        for i in np.flatnonzero(m):
            if abs(np.log(u[i]/u_f)) < AMBIGUOUS:
                excluded += 1
                continue
            n += 1
            ok = (u[i] > u_f) == (box[i] == 1)
            right += int(ok)
            if not ok and len(wrong) < 20:
                wrong.append({'task': key(t), 'cell': int(i), 'u_ratio': float(u[i]/u_f), 'box': int(box[i])})
    h1 = {'cells': n, 'correct': right, 'excluded_ambiguous': excluded, 'accuracy': right/n if n else None,
          'examples_wrong': wrong, 'holds': bool(n and right/n >= .98)}
    # pooled p by (cv, start, s) for holds
    pooled = {}
    for t, r in hold_rows:
        m = masks[t[1:4]]['denominator']
        end = np.array(r['readouts']['end']['box'])
        k = (t[1], t[3], t[5])
        a, b = pooled.get(k, (0, 0))
        pooled[k] = (a+int(np.count_nonzero(end[m] == -1)), b+int(m.sum()))
    pooled_p = {f'cv{k[0]}-{k[1]}-s{k[2]}': (a/b if b else None) for k, (a, b) in pooled.items()}
    h2 = {}
    for p in STARTS:
        vals = [pooled_p.get(f'cv{.10}-{p}-s{s}') for s in HOLDS]
        h2[p] = {'p_by_s': dict(zip(map(str, HOLDS), vals)), 'intermediate': sum(v is not None and 0 < v < 1 for v in vals)}
    # H3
    rescued, cases = [], 0
    for t, r in hold_rows:
        m = masks[t[1:4]]['denominator']
        F = r['readouts']['relaxed']['F']
        g = np.array(r['readouts']['gains'])
        predicted = int(np.count_nonzero(m & (g*t[5]*F/(F+kd()) <= u_f)))
        actual = int(np.count_nonzero(m & (np.array(r['readouts']['end']['box']) == -1)))
        cases += 1
        if actual < predicted:
            rescued.append({'task': key(t), 'predicted': predicted, 'actual': actual})
    h3 = {'hold_paths': cases, 'paths_with_fewer_conversions_than_predicted': len(rescued),
          'cells_rescued': sum(x['predicted']-x['actual'] for x in rescued), 'examples': rescued[:20], 'holds': bool(rescued)}
    # H4
    partial, ordered = 0, 0
    for t, r in complete_rows:
        m = masks[t[1:4]]['denominator']
        conv = (np.array(r['readouts']['end']['box']) == -1) & m
        k = int(conv.sum())
        if 0 < k < int(m.sum()):
            partial += 1
            g = np.array(r['readouts']['gains'])
            idx_m = np.flatnonzero(m)
            lowest = set(idx_m[np.argsort(g[idx_m], kind='stable')[:k]].tolist())
            ordered += int(lowest == set(np.flatnonzero(conv).tolist()))
    h4 = {'partial_cases': partial, 'lowest_gain_first': ordered, 'fraction': ordered/partial if partial else None,
          'holds': bool(partial and ordered/partial >= .95)}
    # H5
    lost = [{'population': list(map(str, k)), 'cells': int((v['start'] & ~v['denominator']).sum())}
            for k, v in masks.items() if k[0] == CVS[-1] and (v['start'] & ~v['denominator']).any()]
    h5 = {'populations_losing_G_high_in_relaxation': lost, 'holds': bool(lost)}
    # all-or-none (descriptive), conversion by d (complete)
    comp = {}
    for t, r in complete_rows:
        m = masks[t[1:4]]['denominator']
        k = (t[1], t[3], t[6])
        a, b = comp.get(k, (0, 0))
        comp[k] = (a+int(np.count_nonzero((np.array(r['readouts']['end']['box']) == -1)[m])), b+int(m.sum()))
    return {'H1': h1, 'H2': h2, 'H2_holds': all(v['intermediate'] >= 2 for v in h2.values()), 'H3': h3, 'H4': h4,
            'H5': h5, 'pooled_p_holds': pooled_p,
            'pooled_p_complete': {f'cv{k[0]}-{k[1]}-d{k[2]}': (a/b if b else None) for k, (a, b) in comp.items()},
            'denominators': {'-'.join(map(str, k)): int(v['denominator'].sum()) for k, v in masks.items()}}


def h_zero_check(out, ref):
    scale = S.arm_scale(ARM, ref)
    worst, n = 0., 0
    for t in zero_tasks():
        name = f"free-{t[3]}-{'sham-1.0-0' if t[4] == 'sham' else 'inhibit-0.0-1'}-BDF.npz"
        with np.load(out/'cases'/f'{key(t)}.npz') as a, np.load(REQUALIFY/'cases'/name) as b:
            if not np.array_equal(a['times'], b['times']):
                return {'compared': n, 'max_normalized_difference': None, 'note': f'clock mismatch {key(t)}'}
            worst = max(worst, float(np.max(np.abs(a['state'][:, :4*B.N+1]-b['state'][:, :4*B.N+1])/scale)))
        n += 1
    return {'compared': n, 'max_normalized_difference': worst}


# ---------------------------------------------------------------- assessment: Part N
def n_rows(out, row):
    with np.load(out/'cases'/f"{key(row['task'])}.npz") as f:
        return {k: f[k] for k in f.files}


def n_fractions(arr, level):
    """Per-branch converted / denominator per population, from window-averaged boxes."""
    rel = arr[f'{level}_relaxed_GN']
    den = B.boxes(rel[..., 0], rel[..., 1]) == 1                         # (P, cells)
    end = arr[f'{level}_end_GN']
    conv = (B.boxes(end[..., 0], end[..., 1]) == -1) & den[None]          # (branches, P, cells)
    ce = arr[f'{level}_challenge_end_GN']
    cconv = (B.boxes(ce[..., 0], ce[..., 1]) == -1) & den[None]
    return den, conv, cconv


def interp_d(ds, ps, level):
    if any(p is None for p in ps):
        return None
    for (d0, p0), (d1, p1) in zip(zip(ds, ps), zip(ds[1:], ps[1:])):
        if p0 < level <= p1:
            return d0+(level-p0)*(d1-d0)/(p1-p0)
    return None


def n_assess(out, nrows):
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    res, conv_gap, label_agree, label_total = {}, 0., 0, 0
    for row in nrows:
        _, profile, omega = row['task']
        arr = n_rows(out, row)
        br = [tuple(b) for b in row['branches']]
        f_den, f_conv, f_c = n_fractions(arr, 'fine')
        c_den, c_conv, _ = n_fractions(arr, 'coarse')
        P = f_den.shape[0]
        boot = rng.integers(0, P, (BOOTSTRAP, P))
        per = {}
        for j, b in enumerate(br):
            num, den = f_conv[j].sum(1), f_den.sum(1)
            pf = float(num.sum()/den.sum()) if den.sum() else None
            pc = float(c_conv[j].sum()/c_den.sum()) if c_den.sum() else None
            bs = num[boot].sum(1)/np.maximum(den[boot].sum(1), 1)
            fe = B.boxes(arr['fine_end_GN'][j][..., 0], arr['fine_end_GN'][j][..., 1])
            ce = B.boxes(arr['coarse_end_GN'][j][..., 0], arr['coarse_end_GN'][j][..., 1])
            label_agree += int((fe == ce).sum())
            label_total += fe.size
            if pf is not None and pc is not None:
                conv_gap = max(conv_gap, abs(pf-pc))
            per['-'.join(map(str, b))] = {'branch': list(b), 'p': pf, 'p_coarse': pc,
                                          'c': float(f_c[j].sum()/den.sum()) if den.sum() else None,
                                          'ci95': [float(np.quantile(bs, .025)), float(np.quantile(bs, .975))],
                                          'populations_partial': int(((num > 0) & (num < den)).sum())}
        res[f'{profile}-{omega:g}'] = {'profile': profile, 'omega': omega, 'denominator': int(f_den.sum()),
                                       'denominator_coarse': int(c_den.sum()), 'branches': per}
    return res, {'max_fine_coarse_p_gap': conv_gap, 'end_label_agreement': label_agree/label_total if label_total else None}


def n_interpret(res):
    get = lambda p, w, b: res[f'{p}-{w:g}']['branches'][b]['p']
    sham = 'sham-1.0-0.0'
    n1 = {p: [get(p, w, sham) for w in OMEGAS] for p in STARTS}
    n1_holds = all(v[0] == 0 and all(a <= b for a, b in zip(v, v[1:])) for v in n1.values())
    above = {p: f'inhibit-{PARTIAL[p][1]}-{float(PARTIAL_D)}' for p in STARTS}
    n2 = {p: get(p, 100., above[p]) for p in STARTS}
    comp = lambda p, w: [get(p, w, f'inhibit-0.0-{float(d)}') for d in N_COMPLETE]
    n3 = {p: comp(p, 300.) for p in STARTS}
    widths = {}
    for p in STARTS:
        widths[p] = {}
        for w in OMEGAS:
            ps = comp(p, w)
            d10, d90 = interp_d(list(N_COMPLETE), ps, .1), interp_d(list(N_COMPLETE), ps, .9)
            widths[p][f'{w:g}'] = None if d10 is None or d90 is None else d90-d10
    n4 = all(all(v is not None for v in widths[p].values()) and
             widths[p]['1000'] <= widths[p]['300'] <= widths[p]['100'] for p in STARTS)
    d50 = {p: interp_d(list(N_COMPLETE), comp(p, 300.), .5) for p in STARTS}
    n5 = all(d50[p] is not None and d50[p] < DETERMINISTIC_MID[p] for p in STARTS)
    partial = {p: {f'{w:g}': {b: get(p, w, b) for b in (f'inhibit-{PARTIAL[p][0]}-{float(PARTIAL_D)}', above[p])}
                   for w in OMEGAS} for p in STARTS}
    return {'N1_sham_by_omega': n1, 'N1_holds': n1_holds, 'N2_above_fold_omega100': n2,
            'N2_holds': any(v is not None and v > 0 for v in n2.values()),
            'N3_complete_omega300': n3,
            'N3_holds': all(any(v is not None and 0 < v < 1 for v in n3[p]) for p in STARTS),
            'N4_widths': widths, 'N4_holds': bool(n4), 'N5_d50_omega300': d50, 'N5_holds': bool(n5),
            'partial_holds_p': partial}


# ---------------------------------------------------------------- main
def main():
    global RELAX, FOLLOW, SHAM_END, CVS, DRAWS, RADAU_DRAWS, HOLDS, HOLD_D, COMPLETE
    global OMEGAS, POPULATIONS, N_COMPLETE, PARTIAL_D, HORIZON
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', required=True)
    ap.add_argument('--workers', type=int, default=2, choices=(1, 2))
    ap.add_argument('--smoke', action='store_true', help='code-path check only: short clocks, small grids')
    args = ap.parse_args()
    install()
    if args.smoke:
        RELAX, FOLLOW, SHAM_END = 10., 10., 20.
        CVS, DRAWS, RADAU_DRAWS, HOLDS, HOLD_D, COMPLETE = (.10, .20), 2, 1, (.8,), 20, (.5,)
        POPULATIONS, N_COMPLETE, PARTIAL_D, HORIZON = 4, (.5, 5), 4, 20.
    elif not PROTOCOL.exists():
        raise SystemExit('register docs/heterogeneity_noise_plasticity_protocol.json before running')
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=False)
    (out/'cases').mkdir()
    ref, _, _ = B.reference_state()
    write_json(out/'registration.json', {
        'protocol': json.loads(PROTOCOL.read_text()) if PROTOCOL.exists() else None, 'smoke': args.smoke,
        'integrator_tolerances': B.KW, 'clocks': {'relax': RELAX, 'follow': FOLLOW, 'sham_end': SHAM_END},
        'part_H': {'cvs': list(CVS), 'draws': DRAWS, 'radau_draws': RADAU_DRAWS, 'holds': list(HOLDS), 'hold_d': HOLD_D,
                   'complete': list(COMPLETE), 'seed': SEED},
        'part_N': {'omegas': list(OMEGAS), 'populations': POPULATIONS, 'dt': DT, 'window': WINDOW,
                   'complete': list(N_COMPLETE), 'partial': PARTIAL, 'partial_d': PARTIAL_D, 'horizon': HORIZON},
        'runtime': {'python': sys.version, 'numpy': np.__version__, 'scipy': scipy.__version__,
                    'platform': platform.platform(), 'nice': os.nice(0),
                    'threads': {k: os.environ.get(k) for k in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS')}}})
    idx, nrows, failures = {}, [], []
    with ProcessPoolExecutor(args.workers, initializer=B._init, initargs=(str(out), ref.tolist())) as ex:
        pend = {ex.submit(run_n, j): j for j in n_jobs()}
        pend.update({ex.submit(run_h, t): t for t in h_tasks()+zero_tasks()})
        for f in as_completed(pend):
            t = pend[f]
            try:
                row = f.result()
                if t[0] == 'N':
                    nrows.append(row)
                else:
                    idx[tuple(row['task'])] = row
                write_json(out/'cases'/f"{key(row['task'])}.json", row)
            except Exception as exc:
                failures.append({'task': list(map(str, t)), 'part': t[0], 'error': repr(exc)})
            write_json(out/'progress.json', {'H': len(idx), 'N': len(nrows), 'failed': len(failures), 'failures': failures})
    write_json(out/'cases.json', sorted(idx.values(), key=lambda r: list(map(str, r['task']))))
    write_json(out/'n_jobs.json', sorted(nrows, key=lambda r: list(map(str, r['task']))))
    bad = {f['part'] for f in failures}
    report = {'failures': failures}
    # Part H
    gh = {'complete': 'H' not in bad and all(t in idx for t in h_tasks()+zero_tasks())}
    fold = single_cell_fold(ref)
    report['single_cell_fold'] = fold
    gh['continuation'] = bool('error' not in fold and fold['u_f'] is not None and fold['max_residual'] <= 1e-10
                              and abs(fold['u_f']-U_F_KNOWN) <= U_F_TOL)
    if idx:
        sm = D.solver_metrics(idx, out, ref, lambda t: True)
        report['solver_H'] = sm
        report['max_budget_H'] = max(r['budget_relative_max'] for r in idx.values())
        report['max_slack_H'] = max(r['physical_box_slack'] for r in idx.values())
        gh.update({'solver_path_error': sm['max_normalized_solver_path_error'] <= 1e-6,
                   'endpoint_label_agreement': sm['solver_label_disagreements'] == 0,
                   'ligand_budget': report['max_budget_H'] <= 1e-9, 'physical_box': report['max_slack_H'] <= 1e-9,
                   'challenge_end_sampled': all(r['readouts'].get('challenge_end_time_sampled', True) for r in idx.values())})
    if gh['complete']:
        if args.smoke:
            report['zero_heterogeneity'] = {'note': 'skipped in smoke (clocks differ)'}
            gh['zero_heterogeneity'] = True
        else:
            z = h_zero_check(out, ref)
            report['zero_heterogeneity'] = z
            gh['zero_heterogeneity'] = bool(z['max_normalized_difference'] is not None and z['compared'] == 4
                                            and z['max_normalized_difference'] <= 1e-8)
        if gh['continuation']:
            report['part_H'] = h_assess(idx, h_masks(idx), fold['u_f'])
    # Part N
    gn = {'complete': 'N' not in bad and len(nrows) == len(n_jobs())}
    det = {p: deterministic_check(ref, p) for p in STARTS} if not args.smoke else {}
    report['deterministic_check'] = det
    gn['deterministic_limit'] = True if args.smoke else all(v <= 1e-3 for v in det.values())
    if nrows:
        clips = sum(r['clips'][k] for r in nrows for k in r['clips'])
        updates = sum(r['updates'][k] for r in nrows for k in r['updates'])
        large = sum(r['large_clips'][k] for r in nrows for k in r['large_clips'])
        comp = np.sum([r['component_clips'][k] for r in nrows for k in r['component_clips']], axis=0).tolist()
        report['clipping'] = {'clips': clips, 'updates': updates, 'fraction': clips/updates,
                              'by_component_G_N_R_E': comp, 'large_clips': large, 'floor': CLIP_FLOOR}
        gn['clipping_near_zero_only'] = large == 0
    if gn['complete']:
        res, conv = n_assess(out, nrows)
        report['part_N'] = res
        report['n_convergence'] = conv
        gn['step_convergence'] = bool(conv['max_fine_coarse_p_gap'] <= .05 and conv['end_label_agreement'] >= .99)
        report['interpretation_N'] = n_interpret(res)
    report['gates'] = {'H': gh, 'N': gn}
    report['qualified_H'] = bool(all(gh.values()) and 'H' not in bad)
    report['qualified_N'] = bool(all(gn.values()) and 'N' not in bad)
    report['qualified'] = report['qualified_H'] and report['qualified_N']
    write_json(out/'result.json', report)
    if args.smoke:  # gate values only
        print('failed', len(failures), 'gates', report['gates'], 'seconds_N', [round(r['seconds']) for r in nrows])
    else:
        print('H paths', len(idx), 'N jobs', len(nrows), 'failed', len(failures),
              'qualified_H', report['qualified_H'], 'qualified_N', report['qualified_N'])


if __name__ == '__main__':
    main()
