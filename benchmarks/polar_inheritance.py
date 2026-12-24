"""Polarity-inheritance study: are inner cells made at division when polarity is inherited unequally and apolar cells
pull harder on their free surface?

Protocol: docs/polar_inheritance_protocol.md.  inner-cells-v1 found that a tension difference keeps inner cells but
makes none.  Here the difference is carried by the cell.  Two changes, made in a subclass of the model in this file
(no model file is edited; both off reproduces the model exactly):

    inherit    at division the two daughters share the mother's polarity in proportion to their faces on the embryo
               surface (pol_d = min(1, 2 pol_mother w_d / (w_0 + w_1)); an inner mother's daughters keep hers)
    tension    surface-face tension of a cell is multiplied by 1 + k (1 - pol): an apolar cell pulls 1.5 times
               harder than a polarised one at k = 0.725 (Maitre et al. 2016), 2.17 times at k = 1.5

    arm       inherit   k        clock
    none      no        0        early      (must equal the pump-capacity-v1 early controls)
    inherit   yes       0        early
    tension   no        0.725    early
    both      yes       0.725    early and supply
    strong    yes       1.5      early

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
from embryo import reference_model as rm
from embryo import pocket_body as pb

base, ROOT, BENCH = oc.base, oc.ROOT, oc.BENCH
STUDY = 'polar-inheritance-v1'
OUT, OLD = BENCH / STUDY, BENCH / 'pump-capacity-v1'
PROTOCOL = ROOT / 'docs/polar_inheritance_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-10-claude-polar-inheritance-verify.py'
TEST = ROOT / 'tests/test_polar_inheritance_study.py'
SEEDS, DT, END = oc.SEEDS, oc.DT, oc.END
CLOCKS = pc.VARIANTS
RATIO = 1.5                                                   # apolar over polarised surface tension (Maitre et al. 2016)
K = RATIO * 1.15 - 1.                                         # 0.725: the model's polarised face already costs 1.15
ARMS = dict(none=dict(inherit=False, k=0.), inherit=dict(inherit=True, k=0.), tension=dict(inherit=False, k=K),
            both=dict(inherit=True, k=K), strong=dict(inherit=True, k=1.5))
PAIRS = [(a, 'early') for a in ARMS] + [('both', 'supply')]
T32, T44, T64, MID = 9.125, 12.125, 18.625, 28.125            # 32 cells (pump start on the early clock), 44, 64, late
MARKS = (T32, T44, T64, MID, END)
MASS = 8
FORECASTS = dict(Q1=.50, Q2=.85, Q3=.60, Q4=.20, Q5=.35, Q6=.45, Q7=.25, Q8=.35, Q9=.60, Q10=.75, Q11=.55, Q12=.35)


class PolarCavity(pb.BodyCavity):
    """The live model with unequal polarity inheritance and polarity-dependent surface tension."""

    def __init__(self, params, inherit=False, k=0.):
        super().__init__(params)
        self.inherit, self.k = inherit, float(k)
        self.pol_trace, self.division_log = [], []

    def divide(self, plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids):
        out = super().divide(plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids)
        new_addresses, new_pol, new_fit = out[0], np.array(out[5], float), out[6]
        for a in batch:
            i, j = new_addresses.index(a + '0'), new_addresses.index(a + '1')
            w = np.array([new_fit['walls'][i], new_fit['walls'][j]], float)
            mother = float(new_pol[i])
            share = w / w.sum() if w.sum() > 1e-7 else np.array([.5, .5])
            self.division_log.append(dict(mother=a, cells=len(new_addresses), polarity=mother, share=float(share.min())))
            if self.inherit:
                new_pol[[i, j]] = np.minimum(1., 2. * share * mother)
        return (*out[:5], new_pol, new_fit)

    def move(self, sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume):
        self.pol_trace.append(np.array(pol, float))
        # the model sets the surface-face tension to 1 + 0.15 pol; feed it the value that gives (1 + 0.15 pol)(1 + k (1 - pol))
        felt = pol if self.k == 0. else ((1. + .15 * pol) * (1. + self.k * (1. - pol)) - 1.) / .15
        return super().move(sites, volume, fit, current_affine, strain, contact, fluid, rho, felt, dt, dry_volume)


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
    model = PolarCavity(rm.params(job['seed'], dt=dt, end=END, gradient_device=dev, **settings), **ARMS[job['arm']])
    try:
        return model.run(), model, None, dev
    except Exception as error:                               # the partial history is kept
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:], dev


def summarize(job, result, model, error, dev, marks=MARKS):
    snapshots = result['snapshots'] if result else model.snapshots
    hit = lambda t: any(abs(t - m) < 1e-9 for m in marks)
    unit = model.p.water_pl() if callable(model.p.water_pl) else model.p.water_pl
    pols = model.pol_trace[-len(snapshots):] if snapshots else []     # one move and one snapshot per step
    aligned = len(pols) == len(snapshots) and all(len(p) == len(s['labels']) for p, s in zip(pols, snapshots))
    row = lambda s, p: dict(t=s['t'], counts=[s['labels'].count(x) for x in (1, -1, 0)], inner=int(sum(s['inner'])), cells=len(s['labels']),
                            water_pl=s['water'] * unit, share=s['share'], seal=s.get('seal'),
                            apolar=int(np.sum(p < .5)) if aligned else None,
                            apolar_outer=int(np.sum((p < .5) & ~np.array(s['inner'], bool))) if aligned else None)
    out = dict(job=job, device=dev, reached=snapshots[-1]['t'] if snapshots else None, planned_end=END, polarity_aligned=bool(aligned),
               cells=[dict(t=s['t'], addresses=s['addresses'], labels=s['labels'], inner=s['inner'], polarity=p.tolist() if aligned else None)
                      for s, p in zip(snapshots, pols if aligned else [None] * len(snapshots)) if hit(s['t'])],
               history=[row(s, p) for s, p in zip(snapshots, pols if aligned else [None] * len(snapshots))],
               cavity=[dict(t=r['t'], bodies=len(r['bodies']), **(ic.largest(r) or {})) for r in model.body_trace],
               divisions=model.division_log, body_log=model.body_log, rejected_steps=getattr(model, 'rejected_steps', None))
    if error:
        out['error'] = error
        return out
    events = result['lens_events']
    out.update(opened=[e['t'] for e in events if e['event'] == 'open'], ledger=result['lens_ledger_pl'], status=result['lens_status'],
               envelope_vol_error=result['envelope_vol_error'], surface_area_max=result.get('body_surface_area_max', 0.))
    return out


def task(job):
    begin = time.monotonic()
    out = summarize(job, *simulate(job))
    out['wall'] = time.monotonic() - begin
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), round(out['wall']), out.get('error', '')[:200]


# ----------------------------------------------------------------------------- measurements
inner, high, at = ic.inner, ic.high, ic.at


def same_as(r, o):
    """End labels and end inner flags equal an archived run's, cell for cell."""
    a, b = at(r, END), at(o, END)
    return a['addresses'] == b['addresses'] and a['labels'] == b['labels'] and a['inner'] == b['inner']


def one_sided(r):
    c = ic.placed(r)
    return bool(inner(r) >= MASS and c.get('inner_side_cos') is not None and c['inner_side_cos'] <= -.5 and c.get('depth', 0.) >= .15)


def score(table, old=None):
    old = old or ic.old_base()
    out, stats = dict.fromkeys(FORECASTS), {}
    ok = lambda r: oc.finished(r) and oc.clean(r)
    done = {p: all(oc.finished(table.get((*p, k))) for k in SEEDS) for p in PAIRS}
    stats.update(total=len(jobs()), finished=sum(oc.finished(r) for r in table.values()),
                 unfinished=sorted(name(j) for j in jobs() if not oc.finished(table.get(key(j)))),
                 unclean=sorted(name(j) for j in jobs() if oc.finished(table.get(key(j))) and not oc.clean(table[key(j)])),
                 base={c: dict(inner_44=[inner(old[c, k], T44) for k in SEEDS], inner_64=[inner(old[c, k], T64) for k in SEEDS],
                               inner_end=[inner(old[c, k]) for k in SEEDS], high_end=[high(old[c, k]) for k in SEEDS]) for c in CLOCKS})
    out['Q1'] = all(ok(table.get(key(j))) for j in jobs())
    for p, full in done.items():
        if not full:
            continue
        runs = [table[(*p, k)] for k in SEEDS]
        hist = lambda r, t, f: next(h[f] for h in r['history'] if abs(h['t'] - t) < 1e-9)
        stats['-'.join(p)] = dict(
            cells_32=[hist(r, T32, 'cells') for r in runs], **{f'inner_{n}': [inner(r, t) for r in runs] for n, t in (('32', T32), ('44', T44), ('64', T64), ('mid', MID), ('end', END))},
            inner_peak=[max(h['inner'] for h in r['history']) for r in runs], apolar_32=[hist(r, T32, 'apolar') for r in runs],
            apolar_outer_64=[hist(r, T64, 'apolar_outer') for r in runs], apolar_outer_end=[hist(r, END, 'apolar_outer') for r in runs],
            unequal_divisions=[sum(d['share'] < .25 and d['polarity'] >= .5 for d in r['divisions']) for r in runs],
            opened=[min(r['opened']) if r['opened'] else None for r in runs], high_end=[high(r) for r in runs],
            water_end=[oc.water(r, END) for r in runs], one_sided=[one_sided(r) for r in runs],
            depth_end=[ic.placed(r).get('depth') for r in runs], side_cos_end=[ic.placed(r).get('inner_side_cos') for r in runs],
            near_um=[ic.placed(r).get('near_um') for r in runs], far_um=[ic.placed(r).get('far_um') for r in runs],
            bodies_end=[ic.placed(r)['bodies'] for r in runs], rejected_steps=[r.get('rejected_steps') for r in runs],
            aligned=[r['polarity_aligned'] for r in runs])
    S = lambda a, c='early': stats[f'{a}-{c}']
    many = lambda xs, n: sum(x >= n for x in xs) >= 4
    if done['none', 'early']:
        out['Q2'] = all(same_as(table['none', 'early', k], old['early', k]) for k in SEEDS)
    if done['none', 'early'] and done['inherit', 'early']:
        out['Q3'] = sum(abs(a - b) <= 2 for a, b in zip(S('inherit')['inner_64'], S('none')['inner_64'])) >= 4
    if done['tension', 'early']:
        out['Q4'] = many(S('tension')['inner_32'], MASS)
    if done['both', 'early']:
        out['Q5'] = many(S('both')['inner_32'], MASS)
        out['Q7'] = many(S('both')['inner_end'], MASS)
        out['Q10'] = all(o is not None and o <= 12. for o in S('both')['opened'])
    if done['strong', 'early']:
        out['Q6'] = many(S('strong')['inner_32'], MASS)
        out['Q8'] = many(S('strong')['inner_end'], MASS)
    if all(done.values()):
        out['Q9'] = not any(sum(stats['-'.join(p)]['one_sided']) >= 4 for p in PAIRS)
    if done['none', 'early'] and done['both', 'early']:
        out['Q11'] = sum(abs(a - b) <= 3 for a, b in zip(S('both')['high_end'], S('none')['high_end'])) >= 4
    if done['both', 'supply']:
        out['Q12'] = many(S('both', 'supply')['inner_end'], 12)
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


def pins():
    files = [Path(__file__), Path(oc.__file__), Path(cs.__file__), Path(pc.__file__), Path(ic.__file__), Path(rm.__file__),
             ROOT / 'embryo/live_cavity.py', ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py',
             ROOT / 'embryo/power_cell_batch.py', PROTOCOL, VERIFIER, TEST,
             *[OLD / 'runs' / f'{c}-control-{k}.json' for c in CLOCKS for k in SEEDS]]
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if OUT.exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py', 'embryo/reference_model.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, clocks=CLOCKS, arms=ARMS, pairs=PAIRS,
        reference=rm.SETTINGS, jobs=len(jobs()), pins=pins()), indent=1))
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


CHECK_MARKS = (9., 12., 18.5, 28., END)


def check_one(job):
    return key(job), json.loads(json.dumps(summarize(job, *simulate(job, dt=.5), marks=CHECK_MARKS)))


def cmd_check():
    """History 1316 at step 0.5, every arm-clock pair in full, on the GPU, through summary and scoring.  No outcome printed."""
    begin = time.monotonic()
    os.nice(19)
    with ProcessPoolExecutor(3) as pool:
        made = dict(pool.map(check_one, [dict(arm=a, clock=c, seed=1316) for a, c in PAIRS]))
    for (a, c, _), out in made.items():
        print(a, c, 'finished on ' + out['device'] if 'error' not in out else 'FAILED at t = %s: %s' % (out['reached'], out['error'][:300]))
    assert all('error' not in v and v['polarity_aligned'] for v in made.values())
    table, old = {}, {}
    for j in jobs():
        run = json.loads(json.dumps(made[j['arm'], j['clock'], 1316]))
        for rows in (run['cells'], run['history']):
            for c in list(rows):
                for coarse, fine in zip(CHECK_MARKS, MARKS):
                    if abs(c['t'] - coarse) < 1e-9 and coarse != fine:
                        rows.append(dict(c, t=fine))
        table[key(j)] = run
        old.setdefault((j['clock'], j['seed']), run)
    old.update({('supply', k): table['both', 'supply', k] for k in SEEDS})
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
