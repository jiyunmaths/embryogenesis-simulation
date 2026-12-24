"""Per-cell replay of the frozen late-stage fate circuit with variant commitment-memory laws.

Mirrors benchmarks/late_fgf4_commitment_replay.py (Codex; not edited) for the ODE, the daughter inheritance draw and the
memory update, but takes the memory law as an argument.  Inputs are the archived 21.5 -> 27 frames of the late-dose study
(raw FGF4, addresses, classes).  Geometry is held fixed at the archived frames; after t = 27 (128 cells, no further
division) the last frame is held to t = 34.  Usage: python -m reviews... see main() below.
"""
import json, sys, time
from concurrent.futures import ProcessPoolExecutor
from unittest.mock import patch
import numpy as np
from scipy.integrate import solve_ivp
from benchmarks import mouse_blastocyst_erk_exposure as exposure, mouse_blastocyst_mechanics as mechanics
from benchmarks.late_fgf4_commitment_replay import divided_markers
from embryo import lens_hydraulics as lens, live_cavity as lc
from embryo.regulation import RegulatoryNetwork

RUNS = '/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/late-fgf4-half-dose-v1/runs'
HIST = ('1501', '1502', '1503', '1504', '1505')
# frozen lead values (printed from late.native.build(1501) on 18 Dec): commit_time .5, spread 1.5, strength 3, threshold 1,
# dilution 0, gene_time_scale 1, clock 3.0, clock_z .4, part .05
FROZEN = dict(strength=3., ceiling=1., fade=0.)          # fade: time constant of a memory-independent leak (0: none)
COMMIT_TIME, SPREAD, THRESHOLD, CLOCK, WIDTH, PART = .5, 1.5, 1., 3., .4, .05
DT = .0625


def load(h, arm):
    r = json.load(open(f'{RUNS}/{h}/{arm}.json'))
    return r['rows']


def extend(rows, t_end):
    out = list(rows)
    last = rows[-1]
    t = last['t']
    while t < t_end - 1e-9:
        t = round(t + DT, 6)
        out.append(dict(last, t=t, raw_fgf4=[0.] * len(last['addresses'])))
    return out


def replay(rows, seed, law, gain):
    """rows: archived frames (first has the state).  gain: 1.15 (native input) or 0 (MEK block).  law: strength/ceiling/fade."""
    markers = np.asarray(rows[0]['ng']).T * mechanics.UNIFORM_MARKERS[:, None]
    memory = np.asarray(rows[0]['commitment'], float)
    addrs = {a for r in rows for a in r['addresses']}
    mtime = {a: COMMIT_TIME * np.exp(SPREAD * lens.seed_deviate(f'commit|{seed}', (a, ''))) for a in addrs}
    kin, out = {}, [dict(t=rows[0]['t'], labels=exposure.classify(markers).tolist(), memory=memory.tolist())]
    with patch.object(mechanics, 'MATURATION_IMBALANCE', WIDTH):
        for left, right in zip(rows[:-1], rows[1:]):
            t0, t1 = left['t'], right['t']; dt = t1 - t0
            old, new = left['addresses'], right['addresses']; n = len(new)
            parent = exposure.parent_indices(old, new)
            inherited = memory[parent]
            start = divided_markers(markers, old, new, parent, seed, PART, .5, {})
            before = np.asarray(left['raw_fgf4'])[parent]; after = np.asarray(right['raw_fgf4'])
            slope = (after - before) / dt
            offset = law['strength'] * inherited
            if n not in kin:
                kin[n] = RegulatoryNetwork(np.eye(n), alpha=lc.CFG['alpha'], K=lc.CFG['K'], tau_g=lc.CFG['tau_g'], tau_f=lc.CFG['tau_f'])
            ones = np.ones(n)

            def rhs(t, flat):
                raw = before + (t - t0) * slope
                v = kin[n].rhs(np.r_[flat, gain * raw + offset])[:2 * n]
                speed, _, _ = mechanics.maturation_clock(flat, ones, CLOCK)
                return v * np.tile(speed, 2)

            res = solve_ivp(rhs, (t0, t1), start.ravel(), t_eval=[t1], method='DOP853', rtol=1e-9, atol=1e-11)
            if not res.success or not np.all(np.isfinite(res.y)):
                raise ValueError(f'replay failed {seed} {t0}')
            markers = np.maximum(res.y[:, -1].reshape(2, n), 0.)
            drive = markers[1] ** 4
            target = law['ceiling'] * drive / (THRESHOLD ** 4 + drive)
            times = np.array([mtime[a] for a in new])
            memory = inherited + (-np.expm1(-dt / times)) * (target - inherited)
            if law['fade']:
                memory = memory * np.exp(-dt / law['fade'])
            out.append(dict(t=t1, labels=exposure.classify(markers).tolist(), memory=memory.tolist()))
    return out


def summarise(traj, rows, label_by_t):
    """Family and share outcomes at each requested time against the archived 21.5 classes."""
    r0 = rows[0]
    roots = {k: tuple(a for a, l, c in zip(r0['addresses'], r0['labels'], r0['cls']) if l == lab and c == 'I')
             for k, lab in (('G', -1), ('N', 1), ('U', 0))}
    res = {'roots': {k: len(v) for k, v in roots.items()}}
    by_t = {round(x['t'], 4): (x, r) for x, r in zip(traj, rows)}
    for t in label_by_t:
        x, r = by_t[round(t, 4)]
        lab = np.array(x['labels']); icm = np.array([c == 'I' for c in r['cls']]); addr = r['addresses']
        d = {}
        for k, rs in roots.items():
            fam = [[i for i, a in enumerate(addr) if a.startswith(root)] for root in rs]
            want = {'G': -1, 'N': 1, 'U': None}[k]
            if want is not None:
                d[f'{k}_lost'] = int(sum(any(lab[i] != want for i in f) for f in fam))
        d['G_cells_icm'] = int(((lab == -1) & icm).sum()); d['icm'] = int(icm.sum())
        d['N_cells_icm'] = int(((lab == 1) & icm).sum())
        res[str(t)] = d
    return res


def one(args):
    h, name, law, arm, gain, t_end = args
    rows = load(h, arm)
    if t_end > rows[-1]['t']:
        rows = extend(rows, t_end)
    rows = [r for r in rows if r['t'] <= t_end + 1e-9]
    traj = replay(rows, int(h), law, gain)
    times = [27.0] + ([34.0] if t_end >= 34 else [])
    return h, name, arm, gain, summarise(traj, rows, times), traj[-1]['labels']
