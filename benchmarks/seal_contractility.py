"""Seal-and-contractility study: with the outer layer sealed, do inner cells that are contractile on the cavity
gather on one side and leave the cavity off-centre?

Protocol: docs/seal_contractility_protocol.md.  sealed-outer-layer-v1: the seal keeps every inner cell (18-25 of 64),
but every inner cell lines the cavity as a second layer; the cavity sits only slightly off-centre (depth 0.04-0.13)
and grows to half the volume or less because the inner cells lining it do not pump.  inner-cluster-v1: making apolar
cells' cavity faces costly pushed them to the surface, which the seal now forbids.  Dumortier et al. 2019 position the
lumen by the contractility difference between inner and outer cells.

Every arm: radial divisions (8->16, 16->32), unequal polarity inheritance, apolar surface tension k = 0.725, and the
seal of sealed-outer-layer-v1.  New: once a cavity body exists, the tension of a cell's cavity faces is multiplied by
(1 + m a), a = 1 - polarity (the inner-cluster rule).

    arm     m      ratio (apolar : polar cavity face)   clock
    sc15    0.5    1.5   (Maitre et al. 2016 order)       early
    sc2     1      2                                      early and supply
    sc3     2      3                                      early

Comparison (pinned, not rerun): sealed-outer-layer-v1 seal-early and seal-supply (m = 0).  No model file is edited.
64 cells, controls only, GPU energy gradient (declared).  Commands: check, register, run, score.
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
from benchmarks import blastocyst_dividing_zygote_cavitation as ref
from embryo import reference_model as rm

base, ROOT, BENCH = oc.base, oc.ROOT, oc.BENCH
STUDY = 'seal-contractility-v1'
OUT, OLD = BENCH / STUDY, BENCH / 'sealed-outer-layer-v1'
PROTOCOL = ROOT / 'docs/seal_contractility_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-11-claude-seal-contractility-verify.py'
TEST = ROOT / 'tests/test_seal_contractility_study.py'
SEEDS, DT, END = oc.SEEDS, oc.DT, oc.END
CLOCKS = pc.VARIANTS
ARMS = dict(sc15=dict(m=.5), sc2=dict(m=1.), sc3=dict(m=2.))
PAIRS = [('sc15', 'early'), ('sc2', 'early'), ('sc3', 'early'), ('sc2', 'supply')]
T32, T44, T64, MID = pi.T32, pi.T44, pi.T64, pi.MID
MARKS = pi.MARKS
MASS = 8
FORECASTS = dict(C1=.15, C2=.85, C3=.40, C4=.30, C5=.25, C6=.30, C7=.15, C8=.35, C9=.45, C10=.60, C11=.65, C12=.60, C13=.45)


class ContractileSealedCavity(sol.SealedCavity):
    """The sealed arm of sealed-outer-layer-v1 with apolar cells contractile on the cavity."""

    def __init__(self, params, m=0.):
        super().__init__(params, beta=od.RADIAL, c=0., seal=True)
        self.m, self.contract_steps = float(m), 0

    def relax(self, model_relax, pol, sites, geom, shares, normals, offsets, tensions, wall, n_cells, step_dt, enclosed=True):
        if self.m:
            self.contract_steps += 1
            tensions = icl.state_tensions(tensions, pol, n_cells, self.m, 0.)
        return super().relax(model_relax, pol, sites, geom, shares, normals, offsets, tensions, wall, n_cells, step_dt, enclosed)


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
    model = ContractileSealedCavity(rm.params(job['seed'], dt=dt, end=END, gradient_device=dev, **settings), **ARMS[job['arm']])
    try:
        return model.run(), model, None, dev
    except Exception as error:                               # the partial history is kept
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:], dev


def summarize(job, result, model, error, dev, marks=MARKS):
    out = sol.summarize(job, result, model, error, dev, marks=marks)
    bodies = model.body_trace[-1]['bodies'] if model.body_trace else []
    big = max(bodies, key=lambda b: b['water']) if bodies else None
    out.update(contract_steps=model.contract_steps, inner_area_fraction_end=big and big.get('inner_area_fraction'))
    return out


def task(job):
    begin = time.monotonic()
    out = summarize(job, *simulate(job))
    out['wall'] = time.monotonic() - begin
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), round(out['wall']), out.get('error', '')[:200]


# ----------------------------------------------------------------------------- measurements
inner, high, at, one_sided, inner_high = ic.inner, ic.high, ic.at, pi.one_sided, od.inner_high
lining, mixed = sol.lining, sol.mixed


def face_share(r):
    """Share of the largest cavity's faces that belong to inner cells at the end (by count)."""
    c = ic.placed(r)
    i, o = c.get('inner_cells') or 0, c.get('outer_cells') or 0
    return i / (i + o) if i + o else None


def old_runs():
    return {c: {k: json.loads((OLD / 'runs' / f'seal-{c}-{k}.json').read_text()) for k in SEEDS} for c in CLOCKS}


def score(table, old=None):
    old = old or old_runs()
    out, stats = dict.fromkeys(FORECASTS), {}
    ok = lambda r: oc.finished(r) and oc.clean(r)
    done = {p: all(oc.finished(table.get((*p, k))) for k in SEEDS) for p in PAIRS}
    measure = lambda runs: dict(
        **{f'inner_{n}': [inner(r, t) for r in runs] for n, t in (('32', T32), ('44', T44), ('64', T64), ('mid', MID), ('end', END))},
        lining_end=[lining(r) for r in runs], face_share_end=[face_share(r) for r in runs], high_end=[high(r) for r in runs],
        inner_high_end=[inner_high(r) for r in runs], mixed_end=[mixed(r) for r in runs], water_end=[oc.water(r, END) for r in runs],
        one_sided=[one_sided(r) for r in runs], depth_end=[ic.placed(r).get('depth') for r in runs],
        side_cos_end=[ic.placed(r).get('inner_side_cos') for r in runs], near_um=[ic.placed(r).get('near_um') for r in runs],
        far_um=[ic.placed(r).get('far_um') for r in runs], bodies_end=[ic.placed(r)['bodies'] for r in runs],
        rejected_steps=[r.get('rejected_steps') for r in runs],
        **{f: [r.get(f) for r in runs] for f in ('seal_steps', 'seal_nudges', 'seal_rejects', 'breach_steps', 'breach_max', 'sealed_end',
                                                 'contract_steps', 'inner_area_fraction_end')})
    stats.update(total=len(jobs()), finished=sum(oc.finished(r) for r in table.values()),
                 unfinished=sorted(name(j) for j in jobs() if not oc.finished(table.get(key(j)))),
                 unclean=sorted(name(j) for j in jobs() if oc.finished(table.get(key(j))) and not oc.clean(table[key(j)])),
                 comparison={c: measure([old[c][k] for k in SEEDS]) for c in old})
    out['C1'] = all(ok(table.get(key(j))) for j in jobs())
    for p, full in done.items():
        if full:
            stats['-'.join(p)] = measure([table[(*p, k)] for k in SEEDS])
    S = lambda a, c='early': stats[f'{a}-{c}']
    C = stats['comparison']
    n_of = lambda flags: sum(bool(x) for x in flags)
    many = lambda xs, n: n_of(x is not None and x >= n for x in xs) >= 4
    sided = lambda a, c='early': n_of(S(a, c)['one_sided']) >= 4
    if done['sc2', 'early']:
        s = S('sc2')
        out['C2'] = many(s['inner_end'], 15)
        out['C3'] = n_of(n - (l or 0) >= 3 for n, l in zip(s['inner_end'], s['lining_end'])) >= 4
        out['C4'] = many(s['depth_end'], .15)
        out['C5'] = sided('sc2')
        out['C10'] = n_of(a > b for a, b in zip(s['water_end'], C['early']['water_end'])) >= 4
        out['C11'] = n_of(a is not None and b is not None and a < b for a, b in zip(s['face_share_end'], C['early']['face_share_end'])) >= 4
        out['C12'] = n_of(abs(a - b) <= 3 for a, b in zip(s['high_end'], C['early']['high_end'])) >= 4
    if done['sc3', 'early']:
        out['C6'] = sided('sc3')
    if done['sc15', 'early']:
        out['C7'] = sided('sc15')
    if done['sc2', 'supply']:
        out['C8'] = sided('sc2', 'supply')
    if done['sc15', 'early'] and done['sc2', 'early'] and done['sc3', 'early']:
        med = [float(np.median(x)) for x in (C['early']['depth_end'], S('sc15')['depth_end'], S('sc2')['depth_end'], S('sc3')['depth_end'])]
        out['C9'] = all(a < b for a, b in zip(med, med[1:]))
    if all(done.values()):
        out['C13'] = any(n_of(stats['-'.join(p)]['one_sided']) >= 4 for p in PAIRS)
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


def pins():
    files = [Path(__file__), Path(oc.__file__), Path(cs.__file__), Path(pc.__file__), Path(ic.__file__), Path(pi.__file__), Path(od.__file__),
             Path(icl.__file__), Path(sol.__file__), Path(rm.__file__), Path(ref.__file__), ROOT / 'embryo/live_cavity.py',
             ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py', ROOT / 'embryo/power_cell_batch.py', PROTOCOL, VERIFIER, TEST,
             *[OLD / 'runs' / f'seal-{c}-{k}.json' for c in CLOCKS for k in SEEDS]]
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if OUT.exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py', 'embryo/reference_model.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, clocks=CLOCKS, arms=ARMS, pairs=PAIRS,
        radial=od.RADIAL, inherit=True, k=pi.K, seal=True, rounds=od.ROUNDS, reference=rm.SETTINGS, jobs=len(jobs()), pins=pins()), indent=1))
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
    """History 1316 at step 0.5, every arm-clock pair in full, on the GPU, through summary and scoring.  No outcome printed."""
    begin = time.monotonic()
    os.nice(19)
    with ProcessPoolExecutor(4) as pool:
        made = dict(pool.map(check_one, [dict(arm=a, clock=c, seed=1316) for a, c in PAIRS]))
    for (a, c, _), out in made.items():
        print(a, c, 'finished on ' + out['device'] if 'error' not in out else 'FAILED at t = %s: %s' % (out['reached'], out['error'][:300]))
    assert all('error' not in v and v['polarity_aligned'] for v in made.values())
    assert all(len(v['axes']) == 24 for v in made.values()), 'radial divisions'
    assert all(v['seal_steps'] > 0 and v['contract_steps'] > 0 for v in made.values()), 'the seal or the contractility never acted'
    table = {}
    for j in jobs():
        run = json.loads(json.dumps(made[j['arm'], j['clock'], 1316]))
        for rows in (run['cells'], run['history']):
            for c in list(rows):
                for coarse, fine in zip(CHECK_MARKS, MARKS):
                    if abs(c['t'] - coarse) < 1e-9 and coarse != fine:
                        rows.append(dict(c, t=fine))
        table[key(j)] = run
    old = {c: {k: table['sc2', c, k] for k in SEEDS} for c in CLOCKS}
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
