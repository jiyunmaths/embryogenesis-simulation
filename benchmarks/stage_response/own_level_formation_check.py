"""own-level-formation-check-v1: do three movies contain their own resolved marker levels, and which markers change in each cell over 16 h?

Part A: label-free test that an embryo's last two hours hold both resolved classes (NG-4, NG-5, NG-7; NG-2 is the labelled control).
Part B: own-entry fold change of each marker, scored as co-rise, loss of one marker or GATA6-only rise, against the circuit replay (NG-5, NG-7).
Part C: entry positions on an embryo's own levels, only where A passes. Saved files only; no integration.
Protocol: docs/own_level_formation_check_protocol.json (design: docs/own_level_formation_protocol_DRAFT.md).

Modes:
  smoke   real lineages, SURROGATE movie values in every scoring step; prints checks and timing only, writes nothing
  values  prints what registration must freeze (inputs, floors, jitter, entry means, limits, the NG-2 control)
  run     refuses without the protocol or with changed inputs

Arrays are (hour, branch, marker) with markers (NANOG, GATA6). x = raw - floor, so a constant gain cancels in every statistic.
"""
from __future__ import annotations

import argparse
import json
import math
import platform
import re
import sys
import time
from pathlib import Path

import numpy as np

from benchmarks.stage_response import calibrated_formation_check as C
from benchmarks.stage_response.raw_division import topology, verify_split
from embryo.reporting import write_json

PROTOCOL = C.REPO/'docs/own_level_formation_check_protocol.json'
CONTROL, TEST, LEVELS = 'NG-2', ('NG-5', 'NG-7'), ('NG-2', 'NG-4', 'NG-5', 'NG-7')
MOVIES = (CONTROL,)+TEST                        # with usable entry frames
LAST_FRAMES = 8                                 # two hours
MIN_GROUP, MAX_RATIO, MIN_GAP = 3, .5, 3.       # Part A rule
FLOOR_Q, SHIFTS, FACTORS = .05, (-4., 0., 4.), (1.5, 2.)
NOMINAL = (0., 1.5)
ELIGIBLE_SE = 3.
MIN_ELIGIBLE = 3.                               # founder weight per embryo below which Part B is unavailable
DECLARED = .25                                  # co-rise and GATA6-only line
CLASSES = ('corise', 'lossG', 'lossN', 'riseG')
ITEM = dict(corise='B1', lossG='B2', lossN='B3', riseG='B4')
COEXPRESSING, HALF_WEIGHT = .25, .5             # Part C
DRAWS, SEED, N_EXPECT = 4000, 9, dict(founders=(8, 11, 9), others=(21, 24), coverage=.9)


def setting_key(s, f):
    return f'floor{s:+g}_f{f:g}'


def settings():
    return [(s, f) for s in SHIFTS for f in FACTORS]


# ---------------------------------------------------------------- movies
def terminal_movie(unit):
    """Terminal annotated ICM cells and their last-two-hour readings; no entry frame is needed."""
    cfg = json.loads(C.CONFIG.read_text()); verify_split(cfg); spec = cfg['recordings'][unit]
    if spec['role'] != 'development' or unit not in LEVELS:
        raise ValueError(f'{unit} is not an open recording')
    with np.load(C.OBS/f'{unit}-observations.npz') as z:
        names, flags = z['Name'], z['quality']
        frames, parents, children = topology(names, z['edge_index'])
        x = np.stack((z['Nanog'], z['Gata6']), -1).copy()
    x[flags] = np.nan
    ids, labels = C.annotation(spec['file'], need_labels=unit == CONTROL)
    look = {n: i for i, n in enumerate(names)}; terminal = np.array([look[n] for n in ids])
    if np.any(frames[terminal] != frames.max()) or len(set(ids)) != len(ids):
        raise ValueError('invalid terminal annotation')
    icm = np.zeros(len(names), bool); icm[terminal] = True
    for i in np.argsort(frames)[::-1]:
        if children[i]:
            icm[i] = all(icm[c] for c in children[i])
    return dict(unit=unit, spec=spec, names=names, frames=frames, parents=parents, children=children, markers=x, flags=flags, ids=ids,
                labels=labels, terminal=terminal, icm=icm)


def floors(m):
    ok = np.isfinite(m['markers']).all(1)
    return np.quantile(m['markers'][ok], FLOOR_Q, axis=0)


def terminal_readings(m):
    """Mean joint reading of each terminal cell over the last two hours of its undivided track, and how many readings it used."""
    out, n = [], []
    for t in m['terminal']:
        rows, i = [], int(t)
        while m['frames'][i] > m['frames'].max()-LAST_FRAMES:
            if np.isfinite(m['markers'][i]).all():
                rows.append(m['markers'][i])
            p = int(m['parents'][i])
            if p < 0 or len(m['children'][p]) != 1:
                break
            i = p
        out.append(np.mean(rows, 0) if rows else np.full(2, np.nan)); n.append(len(rows))
    return np.array(out), np.array(n)


def walk(m, founders, hours):
    """Forward walk to a chosen hour with weights split at divisions (the last frame of a movie allows more than 16 h)."""
    s = C.MIN_FRAMES_PER_HOUR; X, w = [], []
    for f in founders:
        live = [(int(f), 1., [m['markers'][f]])]
        for step in range(1, s*hours+1):
            nxt = []
            for node, wt, r in live:
                for k in m['children'][node]:
                    nxt.append((k, wt/len(m['children'][node]), r+[m['markers'][k]] if step % s == 0 else r))
            live = nxt
        for _, wt, r in live:
            X.append(r); w.append(wt)
    return np.array(X, float).reshape(len(w), hours+1, 2).transpose(1, 0, 2), np.array(w)


def prepare():
    movies = {u: C.load_movie(u) for u in MOVIES}; term = {u: terminal_movie(u) for u in LEVELS}
    icm = {u: np.flatnonzero(m['usable'] & m['icm']) for u, m in movies.items()}
    rest = {u: np.flatnonzero(movies[u]['usable'] & ~movies[u]['icm']) for u in TEST}
    return dict(movies=movies, term=term, icm=icm, rest=rest, tracks={u: C.branches(movies[u], icm[u]) for u in MOVIES},
                others={u: C.branches(movies[u], rest[u]) for u in TEST}, floor={u: floors(term[u]) for u in LEVELS},
                jitter={u: C.jitter(term[u]) for u in LEVELS})


# ---------------------------------------------------------------- Part A
def split(x):
    """Two groups by one-dimensional 2-means on standardised log contrast; True is the NANOG side."""
    z = np.log(x); s = z.std(0)
    if not np.all(s > 0):
        return np.zeros(len(x), bool)
    z = (z-z.mean(0))/s; c = z[:, 0]-z[:, 1]; order = np.sort(c)
    cost = [order[:k].var()*k+order[k:].var()*(len(c)-k) for k in range(1, len(c))]
    return c >= order[1+int(np.argmin(cost))]


def levels(x, se):
    """Own levels from cells (above floor); the rule holds in one floor setting. Values are clipped at one SE."""
    x = np.maximum(x, se); n = split(x); k = (int(n.sum()), int((~n).sum()))
    out = dict(n_nanog_side=k[0], n_gata_side=k[1], passes=False, side=n)
    if min(k) < MIN_GROUP:
        return out
    a, b = np.median(x[n], 0), np.median(x[~n], 0)
    out.update(low=np.array([b[0], a[1]]), high=np.array([a[0], b[1]]), ratio=np.array([b[0]/a[0], a[1]/b[1]]),
               gap=np.array([(a[0]-b[0])/se[0], (b[1]-a[1])/se[1]]))
    out['passes'] = bool((out['ratio'] <= MAX_RATIO).all() and (out['gap'] >= MIN_GAP).all())
    return out


def loop_levels(x, se):
    """Second implementation in plain Python."""
    x = [[max(float(v[j]), float(se[j])) for j in (0, 1)] for v in x]; n = len(x)
    lg = [[math.log(v[j]) for j in (0, 1)] for v in x]
    mu = [math.fsum(v[j] for v in lg)/n for j in (0, 1)]; sd = [math.sqrt(math.fsum((v[j]-mu[j])**2 for v in lg)/n) for j in (0, 1)]
    if min(sd) == 0:
        return False, [False]*n
    c = [(v[0]-mu[0])/sd[0]-(v[1]-mu[1])/sd[1] for v in lg]; q = sorted(c); best = None
    def sse(v):
        m = math.fsum(v)/len(v); return math.fsum((u-m)**2 for u in v)
    for k in range(1, n):
        cost = sse(q[:k])+sse(q[k:])
        if best is None or cost < best[0]-1e-12:
            best = (cost, q[k])
    side = [v >= best[1] for v in c]
    med = lambda sel, j: float(np.median([v[j] for v, s in zip(x, side) if s == sel]))
    if min(sum(side), n-sum(side)) < MIN_GROUP:
        return False, side
    aN, aG, bN, bG = med(True, 0), med(True, 1), med(False, 0), med(False, 1)
    return bool(bN/aN <= MAX_RATIO and aG/bG <= MAX_RATIO and (aN-bN)/se[0] >= MIN_GAP and (bG-aG)/se[1] >= MIN_GAP), side


def part_a(term, floor, jitter):
    """All floors for one embryo. term: terminal_readings output."""
    X, n = term; keep = n > 0; se = jitter/math.sqrt(np.median(n[keep]))
    out = {}
    for s in SHIFTS:
        x = X[keep]-floor-s; r = levels(x, se); lp, ls = loop_levels(x, se)
        out[f'{s:+g}'] = dict(r, agree=lp == r['passes'] and ls == r['side'].tolist())
    return dict(floors=out, passes=all(v['passes'] for v in out.values()), agree=all(v['agree'] for v in out.values()),
                n=int(keep.sum()), readings=float(np.median(n[keep])), keep=keep, se=se)


# ---------------------------------------------------------------- Part B
def mean_window(X, window):
    ok = np.isfinite(X[window]).all(-1); c = ok.sum(0); v = np.where(ok[..., None], X[window], 0.).sum(0)
    with np.errstate(invalid='ignore', divide='ignore'):
        return v/c[:, None], c


def fold_classes(a, na, b, nb, jitter, f):
    """a, b: entry and end means above floor; returns eligibility and the class masks. SE follows the readings used."""
    sa, sb = jitter/np.sqrt(na)[:, None], jitter/np.sqrt(nb)[:, None]
    e = (a >= ELIGIBLE_SE*sa).all(1); r = np.maximum(b, sb)/np.maximum(a, 1e-12); up, dn = r >= f, r <= 1/f
    return e, dict(corise=up.all(1), lossG=dn[:, 1] & ~dn[:, 0], lossN=dn[:, 0] & ~dn[:, 1], riseG=up[:, 1] & ~up[:, 0])


def fold_summary(X, w, floor, jitter, f, end=C.END):
    """Class weights among eligible branch weight. X is raw."""
    a, na = mean_window(X, C.ENTRY); b, nb = mean_window(X, end)
    ok = (na >= C.MIN_READINGS) & (nb >= C.MIN_READINGS)
    a, b, w, na, nb = a[ok]-floor, b[ok]-floor, w[ok], na[ok], nb[ok]
    if not len(a):
        return dict({k: 0. for k in CLASSES}, eligible=0., weight=0.)
    e, c = fold_classes(a, na, b, nb, jitter, f); q = w[e].sum()
    return dict({k: float((w*(e & c[k])).sum()/q) if q > 0 else 0. for k in CLASSES}, eligible=float(q), weight=float(w.sum()))


def loop_fold_summary(X, w, floor, jitter, f, end=(14, 15, 16)):
    tot = dict.fromkeys(CLASSES, 0.); q = total = 0.
    for k in range(X.shape[1]):
        u = [tuple(X[h, k]) for h in (0, 1, 2) if all(math.isfinite(v) for v in X[h, k])]
        v = [tuple(X[h, k]) for h in end if all(math.isfinite(t) for t in X[h, k])]
        if len(u) < 2 or len(v) < 2:
            continue
        total += float(w[k]); a = [math.fsum(p[j] for p in u)/len(u)-floor[j] for j in (0, 1)]; b = [math.fsum(p[j] for p in v)/len(v)-floor[j] for j in (0, 1)]
        if any(a[j] < ELIGIBLE_SE*jitter[j]/math.sqrt(len(u)) for j in (0, 1)):
            continue
        q += float(w[k]); r = [max(b[j], jitter[j]/math.sqrt(len(v)))/a[j] for j in (0, 1)]
        up = [t >= f for t in r]; dn = [t <= 1/f for t in r]
        for name, hit in (('corise', up[0] and up[1]), ('lossG', dn[1] and not dn[0]), ('lossN', dn[0] and not dn[1]), ('riseG', up[1] and not up[0])):
            tot[name] += float(w[k])*hit
    return dict({k: tot[k]/q if q > 0 else 0. for k in CLASSES}, eligible=q, weight=total)


def entry_mean(X, w, floor):
    a, n = mean_window(X, C.ENTRY); ok = n >= C.MIN_READINGS
    return (w[ok, None]*(a[ok]-floor)).sum(0)/w[ok].sum()


def reference(circ, rel, founders, f, draws, seed):
    """circ: (hour, preparation, cell, marker). Noise SD per reading is rel x the drawn cells' mean entry level. Rows are (draw, class)."""
    rng = np.random.default_rng(seed); out = []
    for _ in range(draws):
        r = []
        for k, sd, m in zip(rng.choice(circ.shape[1], len(rel), replace=False), rel, founders):
            p = circ[:, k][:, rng.choice(circ.shape[2], m, replace=False)]; s = sd*p[C.ENTRY].mean((0, 1))
            v = fold_summary(p+rng.normal(size=p.shape)*s, np.ones(m), np.zeros(2), s, f); r.append([v[c] for c in CLASSES])
        out.append(np.mean(r, 0))
    return np.array(out)


def load_circuit():
    with np.load(C.CIRCUIT) as z:
        if list(z['ages']) != list(C.AGES) or list(z['half_lives']) != list(C.HALF):
            raise ValueError('circuit axes changed')
        return z['markers'], float(z['errors'].max())


def relative_noise(d, shift):
    return [np.array(d['jitter'][u])/(entry_mean(d['tracks'][u]['X'], d['tracks'][u]['w'], d['floor'][u]+shift)) for u in TEST]


def all_limits(circ, d, draws=DRAWS, seed=SEED, level=0, half=2.3):
    out, hi = {}, C.HALF.index(half); f_n = [len(d['icm'][u]) for u in TEST]
    for s, f in settings():
        rel = relative_noise(d, s); top = []
        for ai, age in enumerate(C.AGES):
            o = reference(circ[level, ai, hi], rel, f_n, f, draws, [seed, age, hi]); top.append(np.quantile(o, .975, axis=0))
        out[setting_key(s, f)] = dict(zip(CLASSES, np.max(top, 0).tolist()))
    return out


def lines(limit):
    """The lines a class weight must exceed."""
    return dict(corise=max(limit['corise'], DECLARED), lossG=limit['lossG'], lossN=limit['lossN'], riseG=max(limit['riseG'], DECLARED))


def part_b(d, limits, tracks=None):
    tracks = d['tracks'] if tracks is None else tracks; grid = {}
    for s, f in settings():
        per = {u: fold_summary(tracks[u]['X'], tracks[u]['w'], d['floor'][u]+s, d['jitter'][u], f) for u in TEST}
        ok = all(per[u]['eligible'] >= MIN_ELIGIBLE for u in TEST); mean = {k: float(np.mean([per[u][k] for u in TEST])) for k in CLASSES}
        ln = lines(limits[setting_key(s, f)])
        grid[setting_key(s, f)] = dict(embryos=per, mean=mean, lines=ln, available=bool(ok),
                                       items={ITEM[k]: bool(ok and mean[k] > ln[k]) for k in CLASSES})
    nom = grid[setting_key(*NOMINAL)]['items']; items = {}
    for k in ('B1', 'B2', 'B3', 'B4'):
        items[f'{k}_nominal'], items[f'{k}_robust'] = nom[k], all(v['items'][k] for v in grid.values())
    return items, grid


def part_b5(d, tracks, others):
    """Both test embryos: ICM co-rise weight exceeds that of the other founders, at the nominal setting."""
    s, f = NOMINAL; out = {}
    for u in TEST:
        a = fold_summary(tracks[u]['X'], tracks[u]['w'], d['floor'][u]+s, d['jitter'][u], f)
        b = fold_summary(others[u]['X'], others[u]['w'], d['floor'][u]+s, d['jitter'][u], f)
        out[u] = dict(icm=a, other=b, holds=bool(min(a['eligible'], b['eligible']) >= MIN_ELIGIBLE and a['corise'] > b['corise']))
    return out, all(v['holds'] for v in out.values())


# ---------------------------------------------------------------- Part C
def coexpressing_weight(X, w, floor, lo, hi):
    a, n = mean_window(X, C.ENTRY); ok = n >= C.MIN_READINGS; p = (a[ok]-floor-lo)/(hi-lo)
    return float(w[ok][(p >= COEXPRESSING).all(1)].sum()/w[ok].sum()), p


def part_c(d, a, tracks=None):
    tracks = d['tracks'] if tracks is None else tracks; out = {}
    for u in TEST:
        if a[u]['passes']:
            v = a[u]['floors']['+0']
            out[u], _ = coexpressing_weight(tracks[u]['X'], tracks[u]['w'], d['floor'][u], v['low'], v['high'])
    return out, (all(x < HALF_WEIGHT for x in out.values()) if out else None)


# ---------------------------------------------------------------- checks
def data_checks(d):
    cov = {u: C.coverage(d['tracks'][u]) for u in MOVIES}; oth = {u: C.coverage(d['others'][u]) for u in TEST}
    same_walk = True
    for u in MOVIES:
        X, w = walk(d['movies'][u], d['icm'][u], C.HOURS-1); t = d['tracks'][u]
        same_walk &= bool(np.array_equal(w, t['w']) and np.allclose(X, t['X'], rtol=0, atol=0, equal_nan=True))
    return dict(founder_counts=tuple(len(d['icm'][u]) for u in MOVIES) == N_EXPECT['founders'],
                other_counts=tuple(len(d['rest'][u]) for u in TEST) == N_EXPECT['others'],
                coverage=all(cov[u][0] >= N_EXPECT['coverage'] for u in TEST) and all(v[0] >= N_EXPECT['coverage'] for v in oth.values()),
                weights=all(v[1] < 1e-12 for v in list(cov.values())+list(oth.values())),
                recount=all(C.recount_matches(d['movies'][u], d['tracks'][u]) for u in MOVIES) and
                all(C.recount_matches(d['movies'][u], d['others'][u]) for u in TEST),
                second_walk=bool(same_walk), development_only=set(d['movies']) | set(d['term']) == set(LEVELS))


def control_passes(d):
    """NG-2: the label-free rule agrees with its labels at every floor."""
    m = d['term'][CONTROL]; a = part_a(terminal_readings(m), d['floor'][CONTROL], d['jitter'][CONTROL])
    lab = np.array(['E' if v.startswith('EPI') else v for v in m['labels']])[a['keep']]; n = dict(E=(lab == 'E').sum(), P=(lab == 'PE').sum())
    right = [((v['side'] & (lab == 'E')).sum() == n['E'] and ((~v['side']) & (lab == 'PE')).sum() == n['P']) for v in a['floors'].values()]
    return bool(a['passes'] and a['agree'] and all(right) and (n['E'], n['P']) == (12, 6)), a


def noisy(v, rel, rng):
    s = rel*v.mean(0); return v+rng.normal(size=v.shape)*s, s


def synthetic_checks(d, limits, term_mean, reps=400, seed=41):
    """Planted classes at each embryo's own noise; uniform coexpression; a stationary population against every Part B line."""
    rng = np.random.default_rng(seed); out = {}
    for u in LEVELS:
        x, n = term_mean[u]; rel = d['jitter'][u]/math.sqrt(n)/x; ncell = len(d['term'][u]['terminal']); hit, false, off = 0, 0, []
        for _ in range(reps):
            k = ncell//2; v = np.ones((ncell, 2)); v[:k, 1] = .25; v[k:, 0] = .25
            y, s = noisy(v*np.exp(rng.normal(size=v.shape)*.2), rel, rng); r = levels(y, s); hit += r['passes']
            if r['passes']:
                off.append(np.abs(np.concatenate((r['low']/.25, r['high']))-1).max())
            y, s = noisy(np.exp(rng.normal(size=v.shape)*.3), rel, rng); false += levels(y, s)['passes']
        out[u] = dict(planted=hit/reps, uniform_false=false/reps, level_error=float(np.median(off)) if off else math.inf)
    worst = 0.
    for s, f in settings():
        rel = relative_noise(d, s); ln = lines(limits[setting_key(s, f)]); hits = dict.fromkeys(CLASSES, 0)
        for _ in range(reps):
            v = []
            for m, sd in zip((len(d['icm'][u]) for u in TEST), rel):
                X = np.ones((C.HOURS, m, 2))+rng.normal(size=(C.HOURS, m, 2))*sd
                v.append([fold_summary(X, np.ones(m), np.zeros(2), sd, f)[k] for k in CLASSES])
            q = np.mean(v, 0); hits = {k: hits[k]+(q[i] > ln[k]) for i, k in enumerate(CLASSES)}
        worst = max([worst]+[h/reps for h in hits.values()])
    out['stationary_exceeds'] = worst
    ok = dict(planted_recovery=all(out[u]['planted'] >= .95 and out[u]['level_error'] <= .25 for u in LEVELS),
              uniform_false_pass=all(out[u]['uniform_false'] <= .02 for u in LEVELS), stationary=worst <= .05)
    return ok, out


def limit_gap(a, b):
    return max(abs(a[g][k]-b[g][k]) for g in a for k in CLASSES)


def reference_checks(circ, err, d, lim):
    """Verdict-level stability: a limit may move by at most 0.02 for one class under the coarse step and a second seed, over all settings."""
    coarse = all_limits(circ, d, level=1); second = all_limits(circ, d, seed=SEED+1)
    gap = dict(coarse=limit_gap(lim, coarse), second_seed=limit_gap(lim, second))
    return dict(replay=err <= 1e-8, timestep=gap['coarse'] <= .02, monte_carlo=gap['second_seed'] <= .02), gap


def two_implementations(d, a, tracks, others):
    same = lambda p, q: all(abs(p[k]-q[k]) < 1e-9 for k in p)
    ok = all(v['agree'] for v in a.values())
    for s, f in settings():
        for src in (tracks, others):
            for u in src:
                ok &= same(fold_summary(src[u]['X'], src[u]['w'], d['floor'][u]+s, d['jitter'][u], f),
                           loop_fold_summary(src[u]['X'], src[u]['w'], d['floor'][u]+s, d['jitter'][u], f))
    return bool(ok)


# ---------------------------------------------------------------- assembly
def surrogate(d, seed=1):
    """Same lineages and gaps, invented values. Smoke never scores a real movie reading."""
    rng = np.random.default_rng(seed)
    def fake(X):
        Y = rng.normal((160., 142.), (20., 8.), X.shape); Y[~np.isfinite(X)] = np.nan; return Y
    out = dict(d); out['floor'] = {u: np.array([121., 121.]) for u in LEVELS}; out['jitter'] = {u: np.array([5., 3.]) for u in LEVELS}
    out['tracks'] = {u: dict(t, X=fake(t['X'])) for u, t in d['tracks'].items()}; out['others'] = {u: dict(t, X=fake(t['X'])) for u, t in d['others'].items()}
    return out


def surrogate_terminal(d, seed=2):
    rng = np.random.default_rng(seed); return {u: (rng.normal((170., 145.), (20., 8.), (len(d['term'][u]['terminal']), 2)), np.full(len(d['term'][u]['terminal']), 2)) for u in LEVELS}


def epi1(unit):
    """Author EPI-1 names of one embryo, for the reported NG-4 look."""
    part = C.AUTHOR.read_text().split("Tree = load('"+Path(json.loads(C.CONFIG.read_text())['recordings'][unit]['file']).with_suffix('.mat').name+"');")
    g = re.search(r'final_EPI1_names\s*=\s*\{(.*?)\};', part[1].split('Tree = load(')[0], re.S)
    return re.findall(r"'([^']+)'", g.group(1)) if g else []


def input_paths():
    cfg = json.loads(C.CONFIG.read_text())['recordings']
    return [C.CONFIG, C.AUTHOR, C.CIRCUIT]+[C.OBS/f'{u}-observations.npz' for u in LEVELS]+[C.UPSTREAM/cfg[u]['file'] for u in MOVIES]


def terminal_stats(term, d):
    """Mean level above floor and readings per cell, for the noise scale in the synthetic checks."""
    out = {}
    for u in LEVELS:
        X, n = term[u]; keep = n > 0; out[u] = ((X[keep]-d['floor'][u]).mean(0), float(np.median(n[keep])))
    return out


def registration_values(draws=DRAWS):
    d = prepare(); circ, _ = load_circuit(); ok, _ = control_passes(d)
    return dict(input_sha256={str(q): C.sha(q) for q in input_paths()}, floor={u: d['floor'][u].tolist() for u in LEVELS},
                jitter={u: d['jitter'][u].tolist() for u in LEVELS},
                entry_mean={u: entry_mean(d['tracks'][u]['X'], d['tracks'][u]['w'], d['floor'][u]).tolist() for u in TEST},
                limits=all_limits(circ, d, draws), control_passes=ok)


def long_tracks(d):
    """Entry to the movie's last frame, per embryo: (hours, readings, weights)."""
    out = {}
    for u in MOVIES:
        m = d['movies'][u]; hours = int((m['frames'].max()-m['entry'])//C.MIN_FRAMES_PER_HOUR); out[u] = (hours,)+walk(m, d['icm'][u], hours)
    return out


def reported(d, tracks, long, circ, draws):
    """Unscored detail: per-embryo classes for NG-2, the movies' last frame, other clocks, and the circuit's own Part A rate."""
    out = dict(ng2={}, last_frame={}, circuit={}, circuit_part_a={})
    for s, f in settings():
        out['ng2'][setting_key(s, f)] = fold_summary(tracks[CONTROL]['X'], tracks[CONTROL]['w'], d['floor'][CONTROL]+s, d['jitter'][CONTROL], f)
    for u, (hours, X, w) in long.items():
        out['last_frame'][u] = dict(hours=hours, **{setting_key(0., f): fold_summary(X, w, d['floor'][u], d['jitter'][u], f, slice(hours-2, hours+1))
                                                    for f in FACTORS})
    for half in C.HALF:
        out['circuit'][f'half{half:g}'] = all_limits(circ, d, draws, half=half)[setting_key(*NOMINAL)]
    rng = np.random.default_rng(55); rel = relative_noise(d, 0.)
    for ai, age in enumerate(C.AGES):
        n = 0; tot = 0
        for k in range(circ.shape[4]):
            e = circ[0, ai, 0, C.END, k].mean(0)
            for r in rel:
                for _ in range(5):
                    y, s = noisy(e, r/math.sqrt(2), rng); n += levels(y, s)['passes']; tot += 1
        out['circuit_part_a'][f'age{age}'] = n/tot
    return out


def jsonable_a(a):
    return {u: dict(passes=v['passes'], n=v['n'], readings=v['readings'], se=v['se'].tolist(),
                    floors={k: dict({q: (x.tolist() if isinstance(x, np.ndarray) else x) for q, x in r.items() if q != 'side'},
                                    side=r['side'].tolist()) for k, r in v['floors'].items()}) for u, v in a.items()}


def score(d, tracks, others, term, limits):
    a = {u: part_a(term[u], d['floor'][u], d['jitter'][u]) for u in LEVELS if u != CONTROL}
    items = dict(A1=a['NG-5']['passes'], A2=a['NG-7']['passes'], A3=a['NG-4']['passes'])
    b, grid = part_b(d, limits, tracks); items.update(b); b5, hold = part_b5(d, tracks, others); items['B5'] = bool(hold)
    weights, c1 = part_c(d, a, tracks); items['C1'] = c1
    return items, dict(a=a, grid=grid, b5=b5, c_weights=weights)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--mode', choices=('smoke', 'values', 'run'), required=True)
    ap.add_argument('--output')
    arg = ap.parse_args(argv); started = time.time()
    if arg.mode == 'values':
        print(json.dumps(C.finite(registration_values()), indent=1)); return None
    proto = None
    if arg.mode == 'run':
        if not PROTOCOL.exists():
            raise SystemExit('not registered')
        proto = json.loads(PROTOCOL.read_text())
        if set(proto['input_sha256']) != {str(q) for q in input_paths()} or any(C.sha(k) != v for k, v in proto['input_sha256'].items()):
            raise SystemExit('inputs differ from registration')
        out = Path(arg.output); out.mkdir(parents=True, exist_ok=False)
    real = prepare(); circ, err = load_circuit(); checks = data_checks(real); checks['ng2_control'], _ = control_passes(real)
    if arg.mode == 'smoke':
        draws = 60; d = surrogate(real); term = surrogate_terminal(real)
        lim = all_limits(circ, d, draws); items, det = score(d, d['tracks'], d['others'], term, lim)
        syn, _ = synthetic_checks(d, lim, terminal_stats(term, d), reps=20)
        checks['two_implementations'] = two_implementations(d, det['a'], d['tracks'], d['others']); checks['replay'] = err <= 1e-8
        rng = np.random.default_rng(3); long = {u: (h, rng.normal((160., 142.), (20., 8.), X.shape), w) for u, (h, X, w) in long_tracks(real).items()}
        rep = reported(d, d['tracks'], long, circ, draws)
        checks['serializable'] = bool(json.dumps(C.finite(dict(i=items, g=det['grid'], b5=det['b5'], r=rep, a=jsonable_a(det['a'])))))
        print(json.dumps(dict(checks=checks, synthetic_ran=sorted(syn), seconds=round(time.time()-started, 1)))); return None
    val = proto['registered_values']; lim = all_limits(circ, real)
    close = lambda x, y, t=1e-9: bool(np.max(np.abs(np.array(x, float)-np.array(y, float))) <= t)
    checks.update(floors=all(close(real['floor'][u], val['floor'][u]) for u in LEVELS), jitter=all(close(real['jitter'][u], val['jitter'][u]) for u in LEVELS),
                  entry_means=all(close(entry_mean(real['tracks'][u]['X'], real['tracks'][u]['w'], real['floor'][u]), val['entry_mean'][u]) for u in TEST),
                  limits=set(lim) == set(val['limits']) and all(close([lim[g][k] for k in CLASSES], [val['limits'][g][k] for k in CLASSES]) for g in lim))
    rc, gap = reference_checks(circ, err, real, lim); checks.update(rc)
    term = {u: terminal_readings(real['term'][u]) for u in LEVELS}
    sc, syn = synthetic_checks(real, lim, terminal_stats(term, real)); checks.update(sc)
    items, det = score(real, real['tracks'], real['others'], term, lim)
    checks['two_implementations'] = two_implementations(real, det['a'], real['tracks'], real['others'])
    m4 = real['term']['NG-4']; a4 = det['a']['NG-4']; names = [n for n, k in zip(m4['ids'], a4['keep']) if k]
    e1 = {n: bool(a4['floors']['+0']['side'][names.index(n)]) for n in epi1('NG-4') if n in names}
    result = dict(version='own-level-formation-check-v1', checks=checks, qualified=all(checks.values()), items=items, grid=det['grid'], b5=det['b5'],
                  part_a=jsonable_a(det['a']), c_weights=det['c_weights'], limits=lim, synthetic=syn, limit_gaps=gap, ng4_epi1_on_nanog_side=e1,
                  floor=real['floor'], jitter=real['jitter'], reported=reported(real, real['tracks'], long_tracks(real), circ, DRAWS),
                  coverage={u: C.coverage(real['tracks'][u])[0] for u in MOVIES}, seconds=time.time()-started, python=sys.version.split()[0],
                  numpy=np.__version__, platform=platform.platform(), protocol_sha256=C.sha(PROTOCOL))
    write_json(out/'result.json', C.finite(result))
    rows = [dict(unit=u, founder=str(real['movies'][u]['names'][o]), weight=w, raw=t['X'][:, k]) for u in MOVIES for t in [real['tracks'][u]]
            for k, (o, w) in enumerate(zip(t['owner'], t['w']))]
    write_json(out/'branches.json', C.finite(rows))
    return result


if __name__ == '__main__':
    main()
