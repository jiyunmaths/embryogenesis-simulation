"""calibrated-formation-check-v1: do ICM cells in two movies enter at the circuit's coexpressing level, and do they move further than it?

Circuit and movie cells are put on one scale (0 and 1 are resolved cells' levels) and scored by the same rule. Saved files only; no
integration. Protocol: docs/calibrated_formation_check_protocol.json (design: docs/calibrated_formation_protocol_DRAFT.md).
Independent of benchmarks/stage_response/calibrated_formation.py, which another session wrote from the same design and ran on 24 November 2026.

Modes:
  smoke   real lineages, SURROGATE movie values in every scoring step; prints checks and timing only, writes nothing
  values  prints what registration must freeze (calibration and circuit side only: no founder is placed on the scale)
  run     refuses without the protocol or with changed inputs

Arrays are (hour, cell, marker) with markers (NANOG, GATA6). Hours are 0..16 after entry.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import platform
import re
import sys
import time
from pathlib import Path

import numpy as np

from benchmarks.stage_response.raw_division import topology, verify_split
from embryo.reporting import write_json

REPO = Path(__file__).resolve().parents[2]
PROTOCOL = REPO/'docs/calibrated_formation_check_protocol.json'
OUTROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
SAIZ = OUTROOT/'saiz2016-stage-response'
OBS = SAIZ/'raw-division-v1'
UPSTREAM = SAIZ/'live-reporter-python-reader-v1/extraction-v2/plain'
AUTHOR = SAIZ/'live-reporter-qualification-v1/source/data/load_dataset.m'
CONFIG = REPO/'benchmarks/stage_response/raw_division_config.json'
CIRCUIT = OUTROOT/'double-positive-formation-v1/hourly.npz'
MOVIES = ('NG-2', 'NG-5', 'NG-7')               # opened; NG-2 calibrates
TEST = ('NG-5', 'NG-7')
LANDMARK, MIN_FRAMES_PER_HOUR = 32, 4
HOURS = 17
ENTRY, END = slice(0, 3), slice(14, 17)
MIN_READINGS = 2                                # of the three entry and three end readings
LINE = 0.5                                      # |d| at which a cell counts as resolved
LO2, HI2 = 0.4, 0.6                             # reported two-channel rule
MIN_UNRESOLVED = 3.                             # founder weight per embryo below which exits are unavailable
MODEL_LOW, MODEL_HIGH = np.array([.1042, .0037]), np.array([1.8436, 1.9252])
FLOOR = 120.5
GAINS = (0.8, 1.0, 1.25)
AGES, HALF = (10, 50), (2.3, 0.5, 6.0)          # HALF order matches the saved array
DRAWS, SEED = 4000, 5
LIMIT_RULE = dict(sum0=('low', 'F1'), move=('high', 'F2'), exit=('high', 'F3'), exitG=('high', 'F4'))
NAMES = ('sum0', 'd0', 'unresolved', 'exitN', 'exitG', 'exit', 'move', 'spread', 'move_demeaned')


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# ---------------------------------------------------------------- movies
def load_movie(unit):
    cfg = json.loads(CONFIG.read_text()); verify_split(cfg)
    spec = cfg['recordings'][unit]
    if spec['role'] != 'development' or unit not in MOVIES:
        raise ValueError(f'{unit} is not an open recording')
    with np.load(OBS/f'{unit}-observations.npz') as z:
        names, flags, saved = z['Name'], z['quality'], z['frame']
        frames, parents, children = topology(names, z['edge_index'])
        markers = np.stack((z['Nanog'], z['Gata6']), -1)
    if not np.array_equal(frames, saved):
        raise ValueError('broken movie clock')
    markers = markers.copy(); markers[flags] = np.nan
    first = int(np.flatnonzero(np.bincount(frames) >= LANDMARK)[0]); s = spec['stride']
    m = dict(unit=unit, spec=spec, names=names, frames=frames, parents=parents, children=children, markers=markers, flags=flags,
             entry=first+(-first) % s)
    m['ids'], m['labels'] = annotation(spec['file'], need_labels=unit == 'NG-2')
    lookup = {n: i for i, n in enumerate(names)}
    m['terminal'] = np.array([lookup[n] for n in m['ids']])
    if np.any(frames[m['terminal']] != frames.max()) or len(set(m['ids'])) != len(m['ids']):
        raise ValueError('invalid terminal annotation')
    icm = np.zeros(len(names), bool); icm[m['terminal']] = True
    for i in np.argsort(frames)[::-1]:
        if children[i]:
            icm[i] = all(icm[c] for c in children[i])
    m['icm'] = icm
    m['usable'] = (frames == m['entry']) & ~flags & np.isfinite(markers).all(axis=1)
    return m


def annotation(filename, need_labels=False):
    parts = AUTHOR.read_text().split("Tree = load('"+Path(filename).with_suffix('.mat').name+"');")
    if len(parts) != 2:
        raise ValueError('ambiguous author annotation')
    chunk = parts[1].split('Tree = load(')[0]
    def field(key):
        g = re.search(r'Tree\.'+key+r'\s*=\s*\{(.*?)\};', chunk, re.S)
        return re.findall(r"'([^']+)'", g.group(1)) if g else []
    ids, labels = field('final_ICM_names'), field('final_ICM_fates') if need_labels else []
    if not ids or (need_labels and len(ids) != len(labels)):
        raise ValueError('missing author annotation')
    return ids, labels


def branches(m, founders):
    """Forward walk. Hourly raw readings along every branch to hour 16, founder weight split equally at divisions."""
    horizon = MIN_FRAMES_PER_HOUR*(HOURS-1)
    X, w, owner, lost = [], [], [], {int(f): 0. for f in founders}
    for f in founders:
        live = [(int(f), 1., [m['markers'][f]])]
        for step in range(1, horizon+1):
            nxt = []
            for node, wt, r in live:
                kids = m['children'][node]
                if not kids:
                    lost[int(f)] += wt
                for k in kids:
                    nxt.append((k, wt/len(kids), r+[m['markers'][k]] if step % MIN_FRAMES_PER_HOUR == 0 else r))
            live = nxt
        for node, wt, r in live:
            X.append(r); w.append(wt); owner.append(int(f))
    X = np.array(X, float).reshape(len(w), HOURS, 2).transpose(1, 0, 2)
    return dict(X=X, w=np.array(w), owner=np.array(owner, int), lost=lost, founders=[int(f) for f in founders])


def recount(m, founders):
    """Independent: upstream raw table, own edge parsing, backward from hour 16."""
    with np.load(UPSTREAM/m['spec']['file']) as z:
        nm = [str(v) for v in z['Name']]; N, G, edges = z['Nanog_raw'], z['Gata6_raw'], z['edge_index']
    fr = [int(v.split('_')[0]) for v in nm]; up, kids = {}, {}
    for a, b in edges.tolist():
        a, b = (a, b) if fr[a] < fr[b] else (b, a)
        up[b] = a; kids[a] = kids.get(a, 0)+1
    flagged = lambda i: any(lo <= fr[i] <= hi for lo, hi in m['spec']['quality_intervals'])
    target = m['entry']+MIN_FRAMES_PER_HOUR*(HOURS-1); want = {str(m['names'][f]) for f in founders}
    out = {}
    for leaf in (i for i in range(len(nm)) if fr[i] == target):
        path, i, wt = [leaf], leaf, 1.
        while fr[i] > m['entry'] and i in up:
            i = up[i]; wt /= kids[i]; path.append(i)
        if fr[i] != m['entry'] or nm[i] not in want:
            continue
        path = path[::-1]
        vals = [(math.nan, math.nan) if flagged(path[4*h]) else (float(N[path[4*h]]), float(G[path[4*h]])) for h in range(HOURS)]
        out[nm[leaf]] = (nm[i], wt, vals)
    return out


def recount_matches(m, b):
    r = recount(m, b['founders'])
    a = sorted((str(m['names'][o]), w, x) for o, w, x in zip(b['owner'], b['w'], [tuple(v.ravel()) for v in b['X'].transpose(1, 0, 2)]))
    c = sorted((f, w, tuple(q for v in vals for q in v)) for f, w, vals in r.values())
    return len(a) == len(c) and all(p[0] == q[0] and abs(p[1]-q[1]) < 1e-12 and np.allclose(p[2], q[2], rtol=0, atol=1e-9, equal_nan=True)
                                    for p, q in zip(a, c))


def coverage(b):
    """Founder weight with enough entry and end readings, and the weight-accounting error."""
    ok = scorable(b['X']); per = {f: 0. for f in b['founders']}
    for o, w in zip(b['owner'], b['w']):
        per[o] += w
    err = max(abs(per[f]+b['lost'][f]-1.) for f in b['founders'])
    return float(b['w'][ok].sum()/len(b['founders'])), err


# ---------------------------------------------------------------- scale
def label_anchors(m):
    """NG-2 author labels: (low NANOG, low GATA6), (high NANOG, high GATA6) as class medians; plus in-sample calls."""
    x = m['markers'][m['terminal']]; l = np.array(['E' if v.startswith('EPI') else v for v in m['labels']])
    e, p = np.median(x[l == 'E'], axis=0), np.median(x[l == 'PE'], axis=0)
    low, high = np.array([p[0], e[1]]), np.array([e[0], p[1]])
    d = np.subtract(*(((x-low)/(high-low)).T))
    return dict(low=low, high=high, epi=int((l == 'E').sum()), pe=int((l == 'PE').sum()),
                epi_called=int((d[l == 'E'] >= LINE).sum()), pe_called=int((d[l == 'PE'] <= -LINE).sum()),
                epi_wrong=int((d[l == 'E'] <= -LINE).sum()), pe_wrong=int((d[l == 'PE'] >= LINE).sum()))


def jitter(m):
    """Reading SD per marker from second differences of consecutive hourly readings inside undivided ICM tracks."""
    d = [[], []]; s = MIN_FRAMES_PER_HOUR
    for i in np.flatnonzero(m['icm'] & (m['frames'] % s == 0)):
        p = [int(i)]
        while len(m['children'][p[-1]]) == 1 and len(p) < 2*s+1:
            p.append(m['children'][p[-1]][0])
        x = m['markers'][[p[0], p[s], p[2*s]]] if len(p) == 2*s+1 and not m['flags'][p].any() else np.full((3, 2), np.nan)
        if np.isfinite(x).all():
            for j in (0, 1):
                d[j].append((x[2, j]-2*x[1, j]+x[0, j])/math.sqrt(6))
    return np.array([1.4826*np.median(np.abs(v)) for v in d])


def position(x, low, high, gain=(1., 1.)):
    return (FLOOR+np.array(gain)*(x-FLOOR)-low)/(high-low)


def circuit_positions():
    with np.load(CIRCUIT) as z:
        a, err = z['markers'], float(z['errors'].max())
        if list(z['ages']) != list(AGES) or list(z['half_lives']) != list(HALF):
            raise ValueError('circuit axes changed')
    return (a-MODEL_LOW)/(MODEL_HIGH-MODEL_LOW), err


# ---------------------------------------------------------------- one scoring rule
def scorable(p):
    ok = np.isfinite(p).all(axis=-1)
    return (ok[ENTRY].sum(0) >= MIN_READINGS) & (ok[END].sum(0) >= MIN_READINGS)


def joint(p):
    """A reading with either marker missing is dropped as a pair."""
    ok = np.isfinite(p).all(axis=-1)
    return p if ok.all() else np.where(ok[..., None], p, np.nan)


def summary(p, w=None):
    """Weighted statistics over branches; positions p are (17, branches, 2)."""
    keep = scorable(p); p = joint(p)[:, keep]; w = np.ones(p.shape[1]) if w is None else w[keep]
    W = w.sum()
    if W == 0:
        return {k: math.nan for k in NAMES}
    if np.isfinite(p).all():
        a, b = p[ENTRY].mean(0), p[END].mean(0)
    else:
        a, b = np.nanmean(p[ENTRY], axis=0), np.nanmean(p[END], axis=0)
    d0, d1 = a[:, 0]-a[:, 1], b[:, 0]-b[:, 1]; un = np.abs(d0) < LINE; nu = w[un].sum()
    frac = lambda c: float(w[un & c].sum()/nu) if nu > 0 else 0.
    ch = d1-d0; mean = lambda v: float((w*v).sum()/W)
    n, g = frac(d1 >= LINE), frac(d1 <= -LINE)
    return dict(sum0=mean(a.sum(1)), d0=mean(d0), unresolved=float(nu), exitN=n, exitG=g, exit=n+g, move=mean(np.abs(ch)),
                spread=math.sqrt(max(mean((d1-mean(d1))**2), 0.)), move_demeaned=mean(np.abs(ch-mean(ch))))


def loop_summary(p, w=None):
    """Second implementation in plain Python for the checks."""
    rows = []
    for k in range(p.shape[1]):
        e = [tuple(p[h, k]) for h in (0, 1, 2) if all(math.isfinite(v) for v in p[h, k])]
        f = [tuple(p[h, k]) for h in (14, 15, 16) if all(math.isfinite(v) for v in p[h, k])]
        if len(e) < 2 or len(f) < 2:
            continue
        m = lambda q, j: math.fsum(x[j] for x in q)/len(q)
        rows.append((1. if w is None else float(w[k]), m(e, 0), m(e, 1), m(f, 0), m(f, 1)))
    W = math.fsum(r[0] for r in rows)
    if not rows:
        return {k: math.nan for k in NAMES}
    tot = {k: 0. for k in ('un', 'n', 'g', 's', 'd', 'm')}
    for q, n0, g0, n1, g1 in rows:
        a, b = n0-g0, n1-g1; tot['s'] += q*(n0+g0); tot['d'] += q*a; tot['m'] += q*abs(b-a)
        if abs(a) < LINE:
            tot['un'] += q
            if b >= LINE: tot['n'] += q
            elif b <= -LINE: tot['g'] += q
    den = tot['un'] if tot['un'] > 0 else 1.
    mu1 = math.fsum(q*(n1-g1) for q, _, _, n1, g1 in rows)/W; mc = math.fsum(q*((n1-g1)-(n0-g0)) for q, n0, g0, n1, g1 in rows)/W
    return dict(sum0=tot['s']/W, d0=tot['d']/W, unresolved=tot['un'], exitN=tot['n']/den, exitG=tot['g']/den, exit=(tot['n']+tot['g'])/den,
                move=tot['m']/W, spread=math.sqrt(math.fsum(q*((n1-g1)-mu1)**2 for q, _, _, n1, g1 in rows)/W),
                move_demeaned=math.fsum(q*abs((n1-g1)-(n0-g0)-mc) for q, n0, g0, n1, g1 in rows)/W)


def same(a, b):
    return all((math.isnan(a[k]) and math.isnan(b[k])) or abs(a[k]-b[k]) < 1e-9 for k in NAMES)


def two_channel(p, w):
    """Reported: 0.4/0.6 rule on the mean readings; exits among cells not single-positive at entry."""
    keep = scorable(p); p, w = joint(p)[:, keep], w[keep]; a, b = np.nanmean(p[ENTRY], axis=0), np.nanmean(p[END], axis=0)
    cls = lambda v: np.where((v[:, 0] >= HI2) & (v[:, 1] <= LO2), 1, np.where((v[:, 1] >= HI2) & (v[:, 0] <= LO2), 2, 0))
    c0, c1 = cls(a), cls(b); un = c0 == 0; nu = w[un].sum()
    return dict(unresolved=float(nu), exitN=float(w[un & (c1 == 1)].sum()/nu) if nu else None, exitG=float(w[un & (c1 == 2)].sum()/nu) if nu else None)


# ---------------------------------------------------------------- circuit reference
def reference(pos, sds, founders, age, half, level=0, draws=DRAWS, seed=SEED, self_anchor=False):
    """Two preparations, matched founder numbers, reading noise per test embryo (SD in position units); rows are (draw, statistic)."""
    ai, hi = AGES.index(age), HALF.index(half); rng = np.random.default_rng([seed, age, hi]); out = []
    for _ in range(draws):
        r = []
        for j, sd, m in zip(rng.choice(pos.shape[4], len(sds), replace=False), sds, founders):
            p = pos[level, ai, hi][:, j]+rng.normal(size=(HOURS, pos.shape[5], 2))*sd
            if self_anchor:
                lo, hh = np.quantile(p[-1], [.1, .9], axis=0); p = (p-lo)/(hh-lo)
            s = summary(p[:, rng.choice(pos.shape[5], m, replace=False)]); r.append([s[k] for k in NAMES])
        out.append(np.mean(r, axis=0))
    return np.array(out)


def interval(o):
    return {k: [float(v) for v in np.quantile(o[:, i], [.025, .5, .975])] for i, k in enumerate(NAMES)}


def limits(tables):
    """Stricter of the two ages. tables: {age: interval}."""
    return {k: (min(t[k][0] for t in tables.values()) if side == 'low' else max(t[k][2] for t in tables.values()))
            for k, (side, _) in LIMIT_RULE.items()}


def combos():
    return [(a, b) for a in GAINS for b in GAINS]


def noise_sd(jit, anchors, gain=(1., 1.)):
    gap = anchors['high']-anchors['low']
    return [np.array(gain)*jit[u]/gap for u in TEST]


def gain_key(g):
    return f'N{g[0]:g}_G{g[1]:g}'


def all_limits(pos, jit, anchors, founders, draws=DRAWS, seed=SEED, level=0, gains=None):
    out = {}
    for g in gains or combos():
        sd = noise_sd(jit, anchors, g)
        out[gain_key(g)] = limits({a: interval(reference(pos, sd, founders, a, 2.3, level, draws, seed)) for a in AGES})
    return out


# ---------------------------------------------------------------- items
def items_for(per, lim):
    """per: {unit: summary} for the test embryos."""
    mean = {k: float(np.mean([per[u][k] for u in TEST])) for k in NAMES}
    ok = all(per[u]['unresolved'] >= MIN_UNRESOLVED for u in TEST)
    it = dict(F1=mean['sum0'] < lim['sum0'], F2=mean['move'] > lim['move'], F3=ok and mean['exit'] > lim['exit'],
              F4=ok and mean['exitG'] > lim['exitG'], F5=ok and all(per[u]['exitN'] > 0 and per[u]['exitG'] > 0 for u in TEST))
    return {k: bool(v) for k, v in it.items()}, mean, bool(ok)


def score_movies(tracks, anchors, lim):
    """Every gain combination; F5 is nominal only."""
    grid = {}
    for g in combos():
        per = {u: summary(position(tracks[u]['X'], anchors['low'], anchors['high'], g), tracks[u]['w']) for u in TEST}
        it, mean, ok = items_for(per, lim[gain_key(g)])
        grid[gain_key(g)] = dict(items=it, mean=mean, embryos=per, exits_available=ok)
    nominal = grid[gain_key((1., 1.))]['items']
    items = {f'{k}_nominal': nominal[k] for k in nominal}
    items.update({f'{k}_robust': all(v['items'][k] for v in grid.values()) for k in ('F1', 'F2', 'F3', 'F4')})
    return items, grid


def planted_recovery(lim, sds):
    """Known positions through the same rule: every planted exit is found, and a stationary coexpressing population stays inside the limits."""
    ramp = np.linspace(0, 1, HOURS)[:, None]
    end = np.array([[1., 0.]]*5+[[0., 1.]]*3+[[.8, .5]]*4); start = np.tile([.8, .5], (12, 1))
    p = np.stack([start]*3+[start+(end-start)*r for r in ramp[3:14]]+[end]*3)
    s = summary(p, np.ones(12)); found = abs(s['exitN']-5/12) < 1e-12 and abs(s['exitG']-3/12) < 1e-12 and s['unresolved'] == 12
    rng = np.random.default_rng(77); hits = {k: 0 for k in ('sum0', 'move', 'exit', 'exitG')}; n = 400
    for _ in range(n):
        r = [summary(np.tile([.8, .5], (HOURS, m, 1))+rng.normal(size=(HOURS, m, 2))*sd) for m, sd in zip((11, 9), sds)]
        q = {k: np.mean([v[k] for v in r]) for k in hits}
        hits['sum0'] += q['sum0'] < lim['sum0']
        for k in ('move', 'exit', 'exitG'):
            hits[k] += q[k] > lim[k]
    return bool(found and max(hits.values())/n <= 0.05), {k: v/n for k, v in hits.items()}


# ---------------------------------------------------------------- assembly
def prepare():
    """Calibration, lineages and raw readings. Nothing here places a founder on the scale."""
    movies = {u: load_movie(u) for u in MOVIES}
    founders = {u: np.flatnonzero(m['usable'] & m['icm']) for u, m in movies.items()}
    tracks = {u: branches(movies[u], founders[u]) for u in MOVIES}
    everyone = {u: branches(movies[u], np.flatnonzero(movies[u]['usable'])) for u in MOVIES}
    anchors = label_anchors(movies['NG-2']); jit = {u: jitter(movies[u]) for u in TEST}
    return movies, founders, tracks, everyone, anchors, jit


def data_checks(movies, founders, tracks, everyone):
    cov = {u: coverage(tracks[u]) for u in MOVIES}; wall = {u: coverage(everyone[u]) for u in MOVIES}
    return dict(founder_counts=[len(founders[u]) for u in MOVIES] == [8, 11, 9],
                coverage=all(cov[u][0] >= .9 for u in TEST),
                weights=all(v[1] < 1e-12 for v in list(cov.values())+list(wall.values())),
                recount=all(recount_matches(movies[u], t) for u in MOVIES for t in (tracks[u], everyone[u])),
                development_only=sorted(movies) == sorted(MOVIES))


def reference_checks(pos, err, jit, anchors, lim_nom):
    nom = [(1., 1.)]; f = [11, 9]
    coarse = all_limits(pos, jit, anchors, f, level=1, gains=nom)[gain_key((1., 1.))]
    second = all_limits(pos, jit, anchors, f, seed=SEED+1, gains=nom)[gain_key((1., 1.))]
    gap = lambda a: max(abs(a[k]-lim_nom[k]) for k in lim_nom)
    return dict(replay=err <= 1e-8, timestep=gap(coarse) <= .02, monte_carlo=gap(second) <= .02), dict(coarse=coarse, second=second)


def surrogate(tracks, seed):
    """Same lineages and missing readings, invented values: smoke never scores real movie readings."""
    rng = np.random.default_rng(seed); out = {}
    for u, t in tracks.items():
        x = rng.normal((150., 140.), (18., 9.), t['X'].shape); x[~np.isfinite(t['X'])] = np.nan
        out[u] = dict(t, X=x)
    return out


def input_paths():
    cfg = json.loads(CONFIG.read_text())['recordings']
    return [CONFIG, AUTHOR, CIRCUIT]+[OBS/f'{u}-observations.npz' for u in MOVIES]+[UPSTREAM/cfg[u]['file'] for u in MOVIES]


def registration_values(draws=DRAWS):
    movies, founders, tracks, everyone, anchors, jit = prepare(); pos, err = circuit_positions()
    f = [len(founders[u]) for u in TEST]
    return dict(input_sha256={str(q): sha(q) for q in input_paths()},
                anchors={k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in anchors.items()},
                jitter={u: v.tolist() for u, v in jit.items()}, limits=all_limits(pos, jit, anchors, f, draws))


def finite(v):
    if isinstance(v, dict):
        return {str(k): finite(x) for k, x in v.items()}
    if isinstance(v, (list, tuple, np.ndarray)):
        return [finite(x) for x in v]
    if isinstance(v, np.generic):
        v = v.item()
    return None if isinstance(v, float) and not math.isfinite(v) else v


def self_anchored(movies, tracks):
    """Reported only. A: terminal ICM 10th-90th percentile. B: terminal non-ICM median to terminal ICM 90th percentile."""
    out = {}
    for u in MOVIES:
        m = movies[u]; t = m['terminal']; x = m['markers']; last = (m['frames'] == m['frames'].max()) & np.isfinite(x).all(1)
        ic = x[t][np.isfinite(x[t]).all(1)]; non = x[np.setdiff1d(np.flatnonzero(last), t)]
        q10, q90 = np.quantile(ic, [.1, .9], axis=0)
        out[u] = {k: summary((tracks[u]['X']-lo)/(q90-lo), tracks[u]['w']) for k, lo in (('A', q10), ('B', np.median(non, axis=0)))}
    return out


def reported(movies, tracks, everyone, anchors, jit, pos, founders, draws=DRAWS):
    lo, hi = anchors['low'], anchors['high']; P = {u: position(tracks[u]['X'], lo, hi) for u in MOVIES}
    f = [len(founders[u]) for u in TEST]; sd = noise_sd(jit, anchors)
    def course(p, w):                           # weighted means by hour of d and s
        ok = np.isfinite(p).all(-1); q = ok*w
        val = lambda v: [float((q[h]*np.nan_to_num(v[h])).sum()/q[h].sum()) if q[h].sum() else None for h in range(HOURS)]
        return dict(d=val(p[..., 0]-p[..., 1]), s=val(p.sum(-1)))
    return dict(
        embryos={u: dict(summary(P[u], tracks[u]['w']), two_channel=two_channel(P[u], tracks[u]['w']), course=course(P[u], tracks[u]['w']))
                 for u in MOVIES},
        all_usable_nuclei={u: summary(position(everyone[u]['X'], lo, hi), everyone[u]['w']) for u in MOVIES},
        self_anchored_movies=self_anchored(movies, tracks),
        circuit={f'age{a}_half{h:g}': interval(reference(pos, sd, f, a, h, draws=draws)) for a in AGES for h in HALF},
        circuit_self_anchored={f'age{a}': interval(reference(pos, sd, f, a, 2.3, draws=draws, self_anchor=True)) for a in AGES})


def branch_table(movies, tracks, anchors):
    rows = []
    for u in MOVIES:
        t = tracks[u]; p = position(t['X'], anchors['low'], anchors['high'])
        rows += [dict(unit=u, founder=str(movies[u]['names'][o]), weight=w, raw=t['X'][:, k], position=p[:, k])
                 for k, (o, w) in enumerate(zip(t['owner'], t['w']))]
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--mode', choices=('smoke', 'values', 'run'), required=True)
    ap.add_argument('--output')
    a = ap.parse_args(argv); started = time.time()
    if a.mode == 'values':
        print(json.dumps(finite(registration_values()), indent=1)); return None
    proto = None
    if a.mode == 'run':
        if not PROTOCOL.exists():
            raise SystemExit('not registered')
        proto = json.loads(PROTOCOL.read_text())
        if set(proto['input_sha256']) != {str(q) for q in input_paths()} or any(sha(k) != v for k, v in proto['input_sha256'].items()):
            raise SystemExit('inputs differ from registration')
        out = Path(a.output); out.mkdir(parents=True, exist_ok=False)
    movies, founders, tracks, everyone, anchors, jit = prepare(); pos, err = circuit_positions()
    checks = data_checks(movies, founders, tracks, everyone); f = [len(founders[u]) for u in TEST]
    if a.mode == 'smoke':                      # real lineages and circuit; invented movie values from here on
        draws = 100; fake = surrogate(tracks, 1); fall = surrogate(everyone, 2)
        lim = all_limits(pos, jit, anchors, f, draws)
        items, grid = score_movies(fake, anchors, lim)
        rep = reported(movies, fake, fall, anchors, jit, pos, founders, draws)
        P = {u: position(fake[u]['X'], anchors['low'], anchors['high']) for u in MOVIES}
        checks['two_implementations'] = all(same(summary(P[u], fake[u]['w']), loop_summary(P[u], fake[u]['w'])) for u in MOVIES)
        checks['serializable'] = bool(json.dumps(finite(dict(i=items, g=grid, r=rep, b=branch_table(movies, fake, anchors)))))
        checks['planted_recovery'] = planted_recovery(all_limits(pos, jit, anchors, f, 500, gains=[(1., 1.)])['N1_G1'], noise_sd(jit, anchors))[0]
        checks['label_calls'] = (anchors['epi_called'], anchors['pe_called'], anchors['epi_wrong'], anchors['pe_wrong']) == (11, 6, 0, 0)
        checks['replay'] = err <= 1e-8
        print(json.dumps(dict(checks=checks, seconds=round(time.time()-started, 1)))); return None
    values = proto['registered_values']
    lim = all_limits(pos, jit, anchors, f)
    close = lambda x, y, t: bool(np.max(np.abs(np.array(x)-np.array(y))) <= t)
    checks.update(
        anchors=close(anchors['low'], values['anchors']['low'], 1e-9) and close(anchors['high'], values['anchors']['high'], 1e-9),
        label_calls=all(anchors[k] == values['anchors'][k] for k in ('epi', 'pe', 'epi_called', 'pe_called', 'epi_wrong', 'pe_wrong')),
        jitter=all(close(jit[u], values['jitter'][u], 1e-9) for u in TEST),
        limits=set(lim) == set(values['limits']) and all(close([lim[g][k] for k in LIMIT_RULE], [values['limits'][g][k] for k in LIMIT_RULE], 1e-9) for g in lim))
    rc, detail = reference_checks(pos, err, jit, anchors, lim[gain_key((1., 1.))]); checks.update(rc)
    checks['planted_recovery'], false_pos = planted_recovery(lim[gain_key((1., 1.))], noise_sd(jit, anchors))
    items, grid = score_movies(tracks, anchors, lim)
    P = {u: position(tracks[u]['X'], anchors['low'], anchors['high']) for u in MOVIES}
    checks['two_implementations'] = all(same(summary(P[u], tracks[u]['w']), loop_summary(P[u], tracks[u]['w'])) for u in MOVIES)
    result = dict(version='calibrated-formation-check-v1', checks=checks, qualified=all(checks.values()), items=items, grid=grid, limits=lim,
                  anchors=anchors, jitter=jit, stationary_false_positive=false_pos, reference_detail=detail,
                  coverage={u: coverage(tracks[u])[0] for u in MOVIES},
                  reported=reported(movies, tracks, everyone, anchors, jit, pos, founders), seconds=time.time()-started,
                  python=sys.version.split()[0], numpy=np.__version__, platform=platform.platform(), protocol_sha256=sha(PROTOCOL))
    write_json(out/'result.json', finite(result)); write_json(out/'branches.json', finite(branch_table(movies, tracks, anchors)))
    return result


if __name__ == '__main__':
    main()
