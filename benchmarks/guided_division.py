"""Guided-division study: does one rule -- cleavage tilted towards the cell's apical (exposed) surface, with the apical
patch split between the daughters -- give both exposed low-YAP cells at 16 cells and an inner group at 32 cells?

Protocol: docs/guided_division_protocol.md.  Two findings meet here.  oriented-division-v1: the model's long-axis
cleavage leaves both daughters on the surface (2-4 inner cells at 32 cells); an imposed radial axis gives 10-13.
te-icm-guided-cleavage-v1 (Codex, 11 Dec): the long-axis plane splits a modelled apical patch almost evenly, so no
exposed daughter has low nuclear YAP at 16 cells (Hirate et al. 2015 see such cells); tilting the 8->16 axis halfway
or fully towards the apical axis gives them in 30/40 and 34/40 sister pairs.  Here the same rule acts at the 8->16 and
16->32 rounds and the embryo runs on to 64 cells with the cavity.

The rule (Codex's guided cleavage, re-implemented here; geometry functions copied from
benchmarks/te_icm_explicit_apical_patch.py with credit): for an exposed mother in a guided round, the apical axis is
the area-weighted outward normal of her exterior faces; the model's cleavage axis is rotated halfway (strength 0.5)
or all the way (1) towards it; daughters are placed at the model's distance along the new axis with the half-cell
volume split (clipped to 0.485-0.515, as the model); the apical patch (outermost half of the exterior area along the
apical axis) is cut by the new plane and each daughter's polarity is min(1, 2 x patch share x mother's polarity).
Everything else is the frozen reference (no unequal surface-share inheritance, no apolar tension).

    arm           strength   guided rounds          seal (sealed-outer-layer-v1 rule)   clock
    g_half        0.5        8->16 and 16->32       no                                  early
    g_full        1          8->16 and 16->32       no                                  early
    g_half8       0.5        8->16 only             no                                  early
    g_half_seal   0.5        8->16 and 16->32       yes                                 early

Comparison (pinned, not rerun): oriented-division-v1 none-early (model axis) and radial-early (imposed radial axis).
YAP/CDX2 marker scores are computed after the run with the te-icm-readout-v1 equations (exposure and polarity at each
move, polarity held over the step), at the run's step 0.125, so brief low spells can be missed.  No model file is
edited.  64 cells, GPU energy gradient (declared).  Commands: check, register, run, score.
"""
import argparse, json, math, os, time, traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.spatial import ConvexHull, HalfspaceIntersection

from benchmarks import one_clock as oc
from benchmarks import control_split as cs
from benchmarks import pump_capacity as pc
from benchmarks import inner_cells as ic
from benchmarks import polar_inheritance as pi
from benchmarks import oriented_division as od
from benchmarks import sealed_outer_layer as sol
from benchmarks import blastocyst_dividing_zygote_cavitation as ref
from embryo import reference_model as rm
from embryo import live_cavity as lc

base, ROOT, BENCH = oc.base, oc.ROOT, oc.BENCH
STUDY = 'guided-division-v1'
OUT, OLD = BENCH / STUDY, BENCH / 'oriented-division-v1'
PROTOCOL = ROOT / 'docs/guided_division_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-11-claude-guided-division-verify.py'
TEST = ROOT / 'tests/test_guided_division_study.py'
SEEDS, DT, END = oc.SEEDS, oc.DT, oc.END
CLOCKS = pc.VARIANTS
ARMS = dict(g_half=dict(strength=.5, rounds=(3, 4), seal=False), g_full=dict(strength=1., rounds=(3, 4), seal=False),
            g_half8=dict(strength=.5, rounds=(3,), seal=False), g_half_seal=dict(strength=.5, rounds=(3, 4), seal=True))
PAIRS = [(a, 'early') for a in ARMS]
T32, T44, T64, MID = pi.T32, pi.T44, pi.T64, pi.MID
MARKS = pi.MARKS
MASS = 8
TAU_YAP, TAU_CDX2, COMPACTION, CUT = .5, 1.5, 4.5, .5        # te-icm-readout-v1
FORECASTS = dict(G1=.15, G2=.65, G3=.30, G4=.15, G5=.60, G6=.65, G7=.45, G8=.40, G9=.80, G10=.35, G11=.60, G12=.10)


# ----------------------------------------------------------------------------- apical geometry (after Codex)
def area(polygon):
    if len(polygon) < 3:
        return 0.
    rel = polygon - polygon[0]
    return float(.5 * np.linalg.norm(np.cross(rel[1:-1], rel[2:]).sum(axis=0)))


def clip(polygon, normal, offset):
    """Intersect a planar convex polygon with normal @ x <= offset."""
    if not len(polygon):
        return polygon
    distances = polygon @ normal - offset
    vertices = []
    for i, vertex in enumerate(polygon):
        j = i - 1
        a, b = distances[j], distances[i]
        if (a < 0 < b) or (b < 0 < a):
            vertices.append((a * vertex - b * polygon[j]) / (a - b))
        if b <= 0:
            vertices.append(vertex)
    return np.asarray(vertices).reshape(-1, 3)


def exterior_surface(i, sites, fit, normals, offsets):
    """The exterior (embryo-surface) facets of cell i and their area-weighted outward unit normal."""
    others = np.arange(len(sites)) != i
    difference = sites[others] - sites[i]
    side_normals = 2. * difference
    side_offsets = (np.einsum('ij,ij->i', difference, sites[others] + sites[i]) - fit['weights'][others] + fit['weights'][i])
    planes = np.c_[np.vstack((side_normals, normals)), -np.r_[side_offsets, offsets]]
    vertices = HalfspaceIntersection(planes, fit['hints'][i]).intersections
    hull = ConvexHull(vertices)
    boundary = hull.equations[:, :-1] @ normals.T > 1. - 1e-9
    dist = np.abs(hull.equations[:, -1, None] + offsets)
    mask = np.any(boundary & (dist < 1e-8), axis=1)
    facets = vertices[hull.simplices[mask]]
    values = np.array([area(t) for t in facets])
    if not math.isclose(float(values.sum()), float(fit['walls'][i]), abs_tol=1e-8, rel_tol=1e-8):
        raise ValueError('reconstructed exterior area differs from the model wall area')
    axis = values @ hull.equations[mask, :-1]
    return facets, axis / np.linalg.norm(axis)


def patch_shares(facets, axis, plane, offset, coverage=.5):
    """Shares of the apical patch (the outermost `coverage` of the exterior area along `axis`) on either side of a plane."""
    height = facets @ axis
    whole = sum(map(area, facets))
    h = brentq(lambda h: sum(area(clip(t, -axis, -h)) for t in facets) - coverage * whole, float(height.min()), float(height.max()), xtol=1e-13)
    patch = [clip(t, -axis, -h) for t in facets]
    total = sum(map(area, patch))
    a = sum(area(clip(t, plane, offset)) for t in patch)
    b = sum(area(clip(t, -plane, -offset)) for t in patch)
    if not (math.isclose(total, coverage * whole, abs_tol=1e-9) and math.isclose(a + b, total, abs_tol=1e-9)):
        raise ValueError('apical patch area not conserved')
    return [a / total, b / total]


def rotate(native, apical, strength):
    """The cleavage axis rotated from the model's towards the apical axis (the smaller rotation)."""
    aligned = apical if native @ apical >= 0. else -apical
    if strength == 1.:
        return aligned
    mid = native + aligned
    return mid / np.linalg.norm(mid)


class GuidedCavity(sol.SealedCavity):
    """The frozen reference with guided cleavage and apical-patch inheritance in the chosen rounds (optionally sealed)."""

    def __init__(self, params, strength=.5, rounds=(3, 4), seal=False):
        super().__init__(params, beta=0., c=0., seal=seal)
        self.inherit, self.k = False, 0.                     # no surface-share inheritance, no apolar tension
        self.strength, self.guided_rounds = float(strength), tuple(rounds)
        self.guided, self.exposure = [], []

    def move(self, sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume):
        self.exposure.append(np.asarray(fit['walls'][:len(sites)]) > 1e-7)
        return super().move(sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume)

    def divide(self, plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids):
        if not any(len(a) in self.guided_rounds for a in batch):
            return super().divide(plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids)
        if self.nb:
            raise ValueError('guided divisions expect a cavity-free embryo')
        new, positions, volume, _, grown, new_pol = lc.split(plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, self.p.cue)
        n = len(addresses)
        transfer = np.zeros((len(new), n))
        transfer[:n] = np.eye(n)
        events = []
        for mother in batch:
            i = addresses.index(mother)
            left, right = new.index(mother + '0'), new.index(mother + '1')
            delta, centre = .5 * (positions[right] - positions[left]), .5 * (positions[left] + positions[right])
            distance = float(np.linalg.norm(delta))
            native = delta / distance
            fraction = volume[left] / vols[i]
            if len(mother) in self.guided_rounds and fit['walls'][i] > 1e-7:
                facets, apical = exterior_surface(i, sites, fit, normals, offsets)
                direction = rotate(native, apical, self.strength)
                whole = ref.fast_power_cell(i, sites, fit['weights'], normals, offsets, interior_hint=fit['hints'][i])['vol']
                v = ref.half_polyhedron_volume(i, sites, fit['weights'], normals, offsets, centre, direction)
                if v is None:
                    raise ValueError('guided plane misses the mother')
                fraction = float(np.clip(v / whole, .485, .515))
                positions[left], positions[right] = centre - distance * direction, centre + distance * direction
                volume[left], volume[right] = fraction * vols[i], (1. - fraction) * vols[i]
                shares = patch_shares(facets, apical, direction, float(centre @ direction))
                new_pol[[left, right]] = np.minimum(1., 2. * pol[i] * np.array(shares))
                events.append(dict(mother=mother, daughters=[mother + '0', mother + '1'], birth=self.snapshots[-1]['t'] if self.snapshots else 0.,
                                   tilt=float(np.degrees(np.arccos(np.clip(native @ direction, -1., 1.)))), shares=shares,
                                   maternal=float(pol[i]), born=new_pol[[left, right]].tolist()))
            transfer[left, i], transfer[right, i] = fraction, 1. - fraction
        current = np.column_stack([lc.transfer_amount(a, transfer) for a in amounts.T])
        np.testing.assert_allclose(current.sum(axis=0), amounts.sum(axis=0), rtol=1e-12, atol=1e-12)
        np.testing.assert_allclose(volume.sum(), vols.sum(), rtol=1e-12, atol=1e-12)
        post = lc.solve_geometry(positions, volume, normals, offsets)
        for e in events:
            e['birth_outside'] = [bool(post['walls'][new.index(a)] > 1e-7) for a in e['daughters']]
        self.guided += events
        self.addr = list(new)
        for a in batch:                                       # the division log of the polarity subclass
            j, k = new.index(a + '0'), new.index(a + '1')
            w = np.array([post['walls'][j], post['walls'][k]], float)
            share = w / w.sum() if w.sum() > 1e-7 else np.array([.5, .5])
            self.division_log.append(dict(mother=a, cells=len(new), polarity=float(pol[addresses.index(a)]), share=float(share.min())))
        return new, positions, volume, current, grown, new_pol, post


# ----------------------------------------------------------------------------- marker readout
def advance(y, c, p, d):
    ey, ec = np.exp(-d / TAU_YAP), np.exp(-d / TAU_CDX2)
    return p + (y - p) * ey, p + (c - p) * ec + (y - p) * TAU_YAP / (TAU_CDX2 - TAU_YAP) * (ec - ey)


def readout(snapshots, pols, exposure):
    """YAP and CDX2 scores per snapshot: polarity at each move held over its step; scores pass to both daughters."""
    state, start, rows = {'': (1., 0.)}, 0., []
    for s, p, out in zip(snapshots, pols, exposure):
        addresses, t = s['addresses'], s['t']
        held = np.array([state[a] if a in state else state[a[:-1]] for a in addresses])
        y, c = advance(held[:, 0], held[:, 1], np.asarray(p, float), max(0., t - max(start, COMPACTION)))
        state = dict(zip(addresses, zip(y.tolist(), c.tolist())))
        rows.append(dict(t=t, addresses=addresses, outside=np.asarray(out, bool).tolist(), yap=y.tolist(), cdx2=c.tolist()))
        start = t
    return rows


def yap_pairs16(rows, guided):
    """Sister pairs from guided 8->16 divisions with, at a 16-cell sample, one daughter exposed since birth and YAP-low
    while her sister is exposed and YAP-high.  Returns the pairs and the lowest YAP of a guided daughter exposed at 16."""
    pairs, lowest = [], None
    for e in guided:
        if len(e['mother']) != 3:
            continue
        for low, high in (e['daughters'], e['daughters'][::-1]):
            since, found = True, False
            for r in rows:
                if r['t'] <= e['birth'] + 1e-9 or low not in r['addresses']:
                    continue
                i, j = r['addresses'].index(low), r['addresses'].index(high) if high in r['addresses'] else None
                since = since and r['outside'][i]
                if len(r['addresses']) != 16 or not since:
                    continue
                lowest = r['yap'][i] if lowest is None else min(lowest, r['yap'][i])
                if not found and r['yap'][i] < CUT and j is not None and r['outside'][j] and r['yap'][j] >= CUT:
                    pairs.append(dict(low=low, high=high, t=r['t']))
                    found = True
    return pairs, lowest


# ----------------------------------------------------------------------------- runs
def jobs():
    return [dict(arm=a, clock=c, seed=k) for a, c in PAIRS for k in SEEDS]


key, name = ic.key, ic.name


def simulate(job, dt=DT):
    import torch
    torch.set_num_threads(1)
    settings = dict(CLOCKS[job['clock']])
    if dt != DT and 'activate' in settings:
        settings['activate'] = round(settings['activate'] / dt) * dt
    dev = cs.device()
    model = GuidedCavity(rm.params(job['seed'], dt=dt, end=END, gradient_device=dev, **settings), **ARMS[job['arm']])
    try:
        return model.run(), model, None, dev
    except Exception as error:                               # the partial history is kept
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:], dev


def summarize(job, result, model, error, dev, marks=MARKS):
    out = sol.summarize(job, result, model, error, dev, marks=marks)
    snaps = result['snapshots'] if result else model.snapshots
    m = len(snaps)
    pols, expo = model.pol_trace[-m:], model.exposure[-m:]
    aligned = len(pols) == m == len(expo)
    pairs, lowest = yap_pairs16(readout(snaps, pols, expo), model.guided) if aligned else (None, None)
    trace = [dict(t=s['t'], addresses=s['addresses'], polarity=np.asarray(p, float).tolist(), outside=np.asarray(o, bool).tolist())
             for s, p, o in zip(snaps, pols, expo) if s['t'] <= T32 + 1e-9] if aligned else None     # readout inputs, for the verifier
    out.update(guided=model.guided, yap_pairs16=pairs, yap_min16=lowest, marker_trace=trace)
    return out


def task(job):
    begin = time.monotonic()
    out = summarize(job, *simulate(job))
    out['wall'] = time.monotonic() - begin
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), round(out['wall']), out.get('error', '')[:200]


# ----------------------------------------------------------------------------- measurements
inner, high, at, one_sided = ic.inner, ic.high, ic.at, pi.one_sided


def old_runs():
    return {a: {k: json.loads((OLD / 'runs' / f'{a}-early-{k}.json').read_text()) for k in SEEDS} for a in ('none', 'radial')}


def score(table, old=None):
    old = old or old_runs()
    out, stats = dict.fromkeys(FORECASTS), {}
    ok = lambda r: oc.finished(r) and oc.clean(r)
    done = {p: all(oc.finished(table.get((*p, k))) for k in SEEDS) for p in PAIRS}
    stats.update(total=len(jobs()), finished=sum(oc.finished(r) for r in table.values()),
                 unfinished=sorted(name(j) for j in jobs() if not oc.finished(table.get(key(j)))),
                 unclean=sorted(name(j) for j in jobs() if oc.finished(table.get(key(j))) and not oc.clean(table[key(j)])),
                 comparison={a: dict(inner_32=[inner(old[a][k], T32) for k in SEEDS], inner_end=[inner(old[a][k]) for k in SEEDS],
                                     high_end=[high(old[a][k]) for k in SEEDS]) for a in old})
    out['G1'] = all(ok(table.get(key(j))) for j in jobs())
    for p, full in done.items():
        if not full:
            continue
        runs = [table[(*p, k)] for k in SEEDS]
        stats['-'.join(p)] = dict(
            **{f'inner_{n}': [inner(r, t) for r in runs] for n, t in (('32', T32), ('44', T44), ('64', T64), ('mid', MID), ('end', END))},
            yap_pairs=[None if r['yap_pairs16'] is None else len(r['yap_pairs16']) for r in runs], yap_min16=[r['yap_min16'] for r in runs],
            guided=[len(r['guided']) for r in runs], tilt=[[round(e['tilt'], 1) for e in r['guided']] for r in runs],
            smaller_share=[[round(min(e['shares']), 3) for e in r['guided']] for r in runs],
            born_outside=[sum(all(e['birth_outside']) for e in r['guided']) for r in runs],
            high_end=[high(r) for r in runs], water_end=[oc.water(r, END) for r in runs], one_sided=[one_sided(r) for r in runs],
            depth_end=[ic.placed(r).get('depth') for r in runs], side_cos_end=[ic.placed(r).get('inner_side_cos') for r in runs],
            lining_end=[sol.lining(r) for r in runs], rejected_steps=[r.get('rejected_steps') for r in runs],
            seal_steps=[r.get('seal_steps') for r in runs])
    S = lambda a: stats[f'{a}-early']
    n_of = lambda flags: sum(bool(x) for x in flags)
    many = lambda xs, n: n_of(x is not None and x >= n for x in xs) >= 4
    has_pair = lambda a: [x is not None and x >= 1 for x in S(a)['yap_pairs']]
    if done['g_full', 'early']:
        s = S('g_full')
        out['G2'] = many(s['inner_32'], MASS)
        out['G6'] = n_of(has_pair('g_full')) >= 4
        out['G7'] = n_of(n >= MASS and y for n, y in zip(s['inner_32'], has_pair('g_full'))) >= 4
        out['G8'] = n_of(abs(a - b) <= 2 for a, b in zip(s['inner_32'], stats['comparison']['radial']['inner_32'])) >= 4
        out['G9'] = n_of(x <= 2 for x in s['inner_end']) >= 4
        out['G11'] = n_of(abs(a - b) <= 3 for a, b in zip(s['high_end'], stats['comparison']['none']['high_end'])) >= 4
    if done['g_half', 'early']:
        out['G3'] = many(S('g_half')['inner_32'], MASS)
        out['G5'] = n_of(has_pair('g_half')) >= 4
    if done['g_half8', 'early']:
        out['G4'] = many(S('g_half8')['inner_32'], MASS)
    if done['g_half_seal', 'early']:
        out['G10'] = many(S('g_half_seal')['inner_end'], 15)
        out['G12'] = n_of(S('g_half_seal')['one_sided']) >= 4
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


def pins():
    files = [Path(__file__), Path(oc.__file__), Path(cs.__file__), Path(pc.__file__), Path(ic.__file__), Path(pi.__file__), Path(od.__file__),
             Path(sol.__file__), Path(rm.__file__), Path(ref.__file__), ROOT / 'embryo/live_cavity.py', ROOT / 'embryo/lens_hydraulics.py',
             ROOT / 'embryo/pocket_body.py', ROOT / 'embryo/power_cell_batch.py', PROTOCOL, VERIFIER, TEST,
             *[OLD / 'runs' / f'{a}-early-{k}.json' for a in ('none', 'radial') for k in SEEDS]]
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if OUT.exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py', 'embryo/reference_model.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, clocks=CLOCKS, arms=ARMS, pairs=PAIRS,
        readout=dict(tau_yap=TAU_YAP, tau_cdx2=TAU_CDX2, compaction=COMPACTION, cut=CUT), reference=rm.SETTINGS, jobs=len(jobs()), pins=pins()), indent=1))
    print('registered', STUDY)


def load_table():
    return {key(j): json.loads(p.read_text()) for j in jobs() for p in [OUT / 'runs' / f'{name(j)}.json'] if p.exists()}


def cmd_score():
    summary = score(load_table())
    (OUT / 'summary.json').write_text(json.dumps(summary, indent=1))
    return summary


def cmd_run(workers):
    if json.loads((OUT / 'registration.json').read_text())['pins'] != pins():
        raise ValueError('pinned files changed since registration')
    if (OUT / 'runs').exists():
        raise FileExistsError('this study has already been run')
    os.nice(19)
    with ProcessPoolExecutor(workers) as pool:
        for future in as_completed([pool.submit(task, j) for j in jobs()]):
            print('finished', *future.result(), flush=True)
    print(json.dumps(cmd_score()['outcomes'], indent=1))


CHECK_MARKS = pi.CHECK_MARKS


def check_one(job):
    return key(job), json.loads(json.dumps(summarize(job, *simulate(job, dt=.5), marks=CHECK_MARKS)))


def cmd_check():
    """History 1316 at step 0.5, every arm in full, on the GPU, through summary and scoring.  No outcome printed."""
    begin = time.monotonic()
    os.nice(19)
    with ProcessPoolExecutor(4) as pool:
        made = dict(pool.map(check_one, [dict(arm=a, clock=c, seed=1316) for a, c in PAIRS]))
    for (a, c, _), out in made.items():
        print(a, c, 'finished on ' + out['device'] if 'error' not in out else 'FAILED at t = %s: %s' % (out['reached'], out['error'][:300]))
    assert all('error' not in v and v['polarity_aligned'] and v['yap_pairs16'] is not None for v in made.values())
    assert all(len(v['guided']) >= 8 for v in made.values()), 'the guided rule did not act'
    assert all(all(len(e['mother']) in ARMS[a]['rounds'] for e in v['guided']) for (a, c, _), v in made.items()), 'rounds'
    assert all((v['seal_steps'] > 0) == ARMS[a]['seal'] for (a, c, _), v in made.items()), 'seal'
    table = {}
    for j in jobs():
        run = json.loads(json.dumps(made[j['arm'], j['clock'], 1316]))
        for rows in (run['cells'], run['history']):
            for c in list(rows):
                for coarse, fine in zip(CHECK_MARKS, MARKS):
                    if abs(c['t'] - coarse) < 1e-9 and coarse != fine:
                        rows.append(dict(c, t=fine))
        table[key(j)] = run
    old = {a: {k: table['g_half', 'early', k] for k in SEEDS} for a in ('none', 'radial')}
    result = score(table, old=old)
    assert all(v is not None for v in result['outcomes'].values()), 'a forecast could not be scored'
    print(f'check completed in {time.monotonic() - begin:.1f} s (no model outcome printed)')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest='cmd', required=True)
    for cmd in ('check', 'register', 'score'):
        sub.add_parser(cmd)
    r = sub.add_parser('run'); r.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    cmd_run(args.workers) if args.cmd == 'run' else dict(check=cmd_check, register=cmd_register, score=cmd_score)[args.cmd]()
