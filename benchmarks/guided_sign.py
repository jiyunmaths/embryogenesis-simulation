"""Guided division with the embryo's surface-tension sign: does halfway guidance give an inner group once an apolar
surface costs more than a polarised one?

Protocol: docs/guided_sign_protocol.md.  guided-division-v1 ran guided cleavage on the reference sign: halfway guidance
gave 3-5 inner cells at 32 cells, full guidance 11-13.  polarity-sign-swap-v1 then showed, for Codex's sister pairs,
that with the embryo's sign an apolar daughter placed inward goes inside in 64/78 pairs (41/78 on the reference sign),
while a polarised one rarely does.  Here every arm is a guided-division-v1 arm without the seal, with one change: from
the first guided (8->16) birth on, every cell's surface-face tension is (1 + 0.15 p)(1 + k (1 - p)) instead of
1 + 0.15 p.  Before that birth all cells carry the same polarity, so the sign could only rescale every surface together;
the run is guided-division-v1's until then.

    arm             strength   guided rounds          k        comparison (guided-division-v1, reference sign)
    gs_half         0.5        8->16 and 16->32       0.725    g_half
    gs_full         1          8->16 and 16->32       0.725    g_full
    gs_half8        0.5        8->16 only             0.725    g_half8
    gs_half_strong  0.5        8->16 and 16->32       1.5      g_half

k = 0.725 gives the measured 1.5 ratio of apolar to polarised surface tension (Maitre et al. 2016); 1.5 gives 2.17.
The sign is handed to the model's move as a "felt" polarity, as in polar-inheritance-v1; polarity's other uses keep
the true value.  No model file is edited.  64 cells, early clock, GPU energy gradient (declared).
Commands: check, register, run, score.
"""
import argparse, json, os, time, traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

from benchmarks import one_clock as oc
from benchmarks import control_split as cs
from benchmarks import pump_capacity as pc
from benchmarks import inner_cells as ic
from benchmarks import polar_inheritance as pi
from benchmarks import oriented_division as od
from benchmarks import inner_cluster as icl
from benchmarks import sealed_outer_layer as sol
from benchmarks import guided_division as gd
from benchmarks import blastocyst_dividing_zygote_cavitation as ref
from embryo import reference_model as rm

base, ROOT, BENCH = oc.base, oc.ROOT, oc.BENCH
STUDY = 'guided-sign-v1'
OUT, OLD = BENCH / STUDY, BENCH / 'guided-division-v1'
PROTOCOL = ROOT / 'docs/guided_sign_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-11-claude-guided-sign-verify.py'
TEST = ROOT / 'tests/test_guided_sign_study.py'
SEEDS, DT, END = oc.SEEDS, oc.DT, oc.END
CLOCKS = pc.VARIANTS
K, K_STRONG = pi.K, 1.5
ARMS = dict(gs_half=dict(strength=.5, rounds=(3, 4), k=K), gs_full=dict(strength=1., rounds=(3, 4), k=K),
            gs_half8=dict(strength=.5, rounds=(3,), k=K), gs_half_strong=dict(strength=.5, rounds=(3, 4), k=K_STRONG))
COMPARE = ('g_half', 'g_full', 'g_half8')
PAIRS = [(a, 'early') for a in ARMS]
T32, T44, T64, MID = gd.T32, gd.T44, gd.T64, gd.MID
MARKS = gd.MARKS
MASS = 8
FORECASTS = dict(H1=.35, H2=.75, H3=.30, H4=.55, H5=.75, H6=.45, H7=.55, H8=.15, H9=.50, H10=.80, H11=.75)


def felt(pol, k):
    """The polarity handed to the model's move: its surface-face tension 1 + 0.15 x becomes (1 + 0.15 p)(1 + k (1 - p))."""
    pol = np.asarray(pol, float)
    return ((1. + .15 * pol) * (1. + k * (1. - pol)) - 1.) / .15


class SignedGuided(gd.GuidedCavity):
    """guided-division-v1's guided cleavage (no seal), with the embryo's surface-tension sign from the first guided birth."""

    def __init__(self, params, strength=.5, rounds=(3, 4), k=K):
        super().__init__(params, strength=strength, rounds=rounds, seal=False)
        self.k_sign, self.switch_time, self.felt_steps = float(k), None, 0     # self.k (used by the move) stays 0 until then

    def move(self, sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume):
        if self.switch_time is None and self.guided:
            self.k, self.switch_time = self.k_sign, float(self.guided[0]['birth'])
        self.felt_steps += self.k != 0.
        return super().move(sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume)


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
    model = SignedGuided(rm.params(job['seed'], dt=dt, end=END, gradient_device=dev, **settings), **ARMS[job['arm']])
    try:
        return model.run(), model, None, dev
    except Exception as error:                               # the partial history is kept
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:], dev


def summarize(job, result, model, error, dev, marks=MARKS):
    out = gd.summarize(job, result, model, error, dev, marks=marks)
    out.update(k=model.k_sign, switch_time=model.switch_time, felt_steps=model.felt_steps)
    return out


def task(job):
    begin = time.monotonic()
    out = summarize(job, *simulate(job))
    out['wall'] = time.monotonic() - begin
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), round(out['wall']), out.get('error', '')[:200]


# ----------------------------------------------------------------------------- measurements
inner, high = ic.inner, ic.high


def inner16(r):
    """Inner cells at the last 16-cell sample."""
    rows = [h for h in r['history'] if h['cells'] == 16]
    return rows[-1]['inner'] if rows else None


def lineage32(r):
    """Inner cells at 32 cells by origin: the lower- or higher-polarity daughter of their 8->16 division (ties: first)."""
    snap = [c for c in r['cells'] if abs(c['t'] - T32) < 1e-9]
    if not snap:
        return None
    side = {}
    for e in r['guided']:
        if len(e['mother']) == 3:
            lo = 0 if e['born'][0] <= e['born'][1] else 1
            side[e['daughters'][lo]], side[e['daughters'][1 - lo]] = 'low', 'high'
    out = dict(low=0, high=0, other=0)
    for a, inside in zip(snap[0]['addresses'], snap[0]['inner']):
        if inside:
            out[side.get(a[:4], 'other')] += 1
    return out


def inner_polarity32(r):
    """The highest polarity of an inner cell at 32 cells (None without inner cells or polarity)."""
    c = ic.at(r, T32)
    if c.get('polarity') is None:
        return None
    values = [p for p, inside in zip(c['polarity'], c['inner']) if inside]
    return max(values) if values else None


def describe(r):
    return dict(inner_16=inner16(r), **{f'inner_{n}': inner(r, t) for n, t in (('32', T32), ('44', T44), ('64', T64), ('mid', MID), ('end', END))},
                high_end=high(r))


def old_runs():
    return {a: {k: json.loads((OLD / 'runs' / f'{a}-early-{k}.json').read_text()) for k in SEEDS} for a in COMPARE}


def score(table, old=None):
    old = old or old_runs()
    out, stats = dict.fromkeys(FORECASTS), {}
    ok = lambda r: oc.finished(r) and oc.clean(r)
    done = {p: all(oc.finished(table.get((*p, k))) for k in SEEDS) for p in PAIRS}
    stats.update(total=len(jobs()), finished=sum(oc.finished(r) for r in table.values()),
                 unfinished=sorted(name(j) for j in jobs() if not oc.finished(table.get(key(j)))),
                 unclean=sorted(name(j) for j in jobs() if oc.finished(table.get(key(j))) and not oc.clean(table[key(j)])),
                 comparison={a: {f: [describe(old[a][k])[f] for k in SEEDS] for f in describe(old[a][SEEDS[0]])} for a in old})
    out['H1'] = all(ok(table.get(key(j))) for j in jobs())
    for p, full in done.items():
        if not full:
            continue
        runs = [table[(*p, k)] for k in SEEDS]
        rows = [describe(r) for r in runs]
        stats['-'.join(p)] = dict(
            **{f: [x[f] for x in rows] for f in rows[0]},
            lineage_32=[lineage32(r) for r in runs], inner_polarity_max_32=[inner_polarity32(r) for r in runs],
            switch_time=[r['switch_time'] for r in runs], felt_steps=[r['felt_steps'] for r in runs],
            yap_pairs=[None if r['yap_pairs16'] is None else len(r['yap_pairs16']) for r in runs],
            born_outside=[sum(all(e['birth_outside']) for e in r['guided']) for r in runs], guided=[len(r['guided']) for r in runs],
            water_end=[oc.water(r, END) for r in runs], one_sided=[pi.one_sided(r) for r in runs],
            depth_end=[ic.placed(r).get('depth') for r in runs], side_cos_end=[ic.placed(r).get('inner_side_cos') for r in runs],
            lining_end=[sol.lining(r) for r in runs], rejected_steps=[r.get('rejected_steps') for r in runs])
    S = lambda a: stats[f'{a}-early']
    C = lambda a: stats['comparison'][a]
    four = lambda flags: sum(bool(x) for x in flags) >= 4
    above = lambda xs, ys: four(x > y for x, y in zip(xs, ys))
    if done['gs_half', 'early']:
        s, c = S('gs_half'), C('g_half')
        out['H2'] = above(s['inner_32'], c['inner_32'])
        out['H3'] = four(x >= MASS for x in s['inner_32'])
        out['H4'] = four(x >= MASS for x in s['inner_44'])
        out['H9'] = above(s['inner_64'], c['inner_64'])
        out['H10'] = four(x <= 2 for x in s['inner_end'])
        out['H11'] = four(abs(x - y) <= 3 for x, y in zip(s['high_end'], c['high_end']))
    if done['gs_half8', 'early']:
        out['H5'] = above(S('gs_half8')['inner_32'], C('g_half8')['inner_32'])
    if done['gs_half_strong', 'early']:
        out['H6'] = four(x >= MASS for x in S('gs_half_strong')['inner_32'])
    if done['gs_full', 'early']:
        s = S('gs_full')
        out['H7'] = four(x >= y for x, y in zip(s['inner_32'], C('g_full')['inner_32']))
        out['H8'] = four(x is not None and x >= 2 for x in s['inner_16'])
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


def pins():
    files = [Path(__file__), Path(gd.__file__), Path(oc.__file__), Path(cs.__file__), Path(pc.__file__), Path(ic.__file__), Path(pi.__file__),
             Path(od.__file__), Path(icl.__file__), Path(sol.__file__), Path(rm.__file__), Path(ref.__file__), ROOT / 'embryo/live_cavity.py',
             ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py', ROOT / 'embryo/power_cell_batch.py', PROTOCOL, VERIFIER, TEST,
             *[OLD / 'runs' / f'{a}-early-{k}.json' for a in COMPARE for k in SEEDS]]
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if OUT.exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py', 'embryo/reference_model.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, clocks=CLOCKS, arms=ARMS, pairs=PAIRS,
        compare=COMPARE, mass=MASS, reference=rm.SETTINGS, jobs=len(jobs()), pins=pins()), indent=1))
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


def cmd_check(workers=2):
    """History 1316 at step 0.5, every arm in full, on the GPU, through summary and scoring.  No outcome printed."""
    begin = time.monotonic()
    os.nice(19)
    with ProcessPoolExecutor(workers) as pool:
        made = dict(pool.map(check_one, [dict(arm=a, clock=c, seed=1316) for a, c in PAIRS]))
    for (a, c, _), out in made.items():
        print(a, c, 'finished on ' + out['device'] if 'error' not in out else 'FAILED at t = %s: %s' % (out['reached'], out['error'][:300]))
    assert all('error' not in v and v['polarity_aligned'] and v['yap_pairs16'] is not None for v in made.values())
    assert all(len(v['guided']) >= 8 for v in made.values()), 'the guided rule did not act'
    assert all(all(len(e['mother']) in ARMS[a]['rounds'] for e in v['guided']) for (a, c, _), v in made.items()), 'rounds'
    assert all(v['k'] == ARMS[a]['k'] and v['felt_steps'] > 0 and v['switch_time'] == min(e['birth'] for e in v['guided'])
               for (a, c, _), v in made.items()), 'the sign did not start at the first guided birth'
    assert all(v['seal_steps'] == 0 for v in made.values()), 'seal'
    table = {}
    for j in jobs():
        run = json.loads(json.dumps(made[j['arm'], j['clock'], 1316]))
        for rows in (run['cells'], run['history']):
            for c in list(rows):
                for coarse, fine in zip(CHECK_MARKS, MARKS):
                    if abs(c['t'] - coarse) < 1e-9 and coarse != fine:
                        rows.append(dict(c, t=fine))
        table[key(j)] = run
    old = {a: {k: table['gs_half', 'early', k] for k in SEEDS} for a in COMPARE}
    result = score(table, old=old)
    assert all(v is not None for v in result['outcomes'].values()), 'a forecast could not be scored'
    assert all(x is not None for x in result['stats']['gs_full-early']['inner_16']), 'no 16-cell sample'
    print(f'check completed in {time.monotonic() - begin:.1f} s (no model outcome printed)')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest='cmd', required=True)
    for cmd in ('register', 'score'):
        sub.add_parser(cmd)
    c = sub.add_parser('check'); c.add_argument('--workers', type=int, default=2)
    r = sub.add_parser('run'); r.add_argument('--workers', type=int, default=2)
    args = parser.parse_args()
    if args.cmd == 'run':
        cmd_run(args.workers)
    elif args.cmd == 'check':
        cmd_check(args.workers)
    else:
        dict(register=cmd_register, score=cmd_score)[args.cmd]()
