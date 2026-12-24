"""Lumen-sign study: does the frozen reference model give the sign of the lumen perturbations of Ryan et al. 2019
(Dev Cell 51:684)?  In embryos a smaller lumen reduced primitive-endoderm (PrE) specification, FGF4 put into the lumen
sped specification up (both Sox2 and Gata4 rose), and an FGF-receptor inhibitor put into the lumen lowered Gata4.

Protocol: docs/lumen_sign_protocol.md.  Frozen reference (rm.params), early clock (pump on at 32 cells, capacity
4.813 um^3/s), 64 cells, controls only otherwise.  No model file is edited: the arms are a runner subclass and the
model's own options.

    arm             change                                                                  histories
    control         none                                                                    1311-1320
    hold_late       pump capacity x 0 from t = 18.625 (64 cells): the solver then holds the  1311-1320
                    total water constant (the pump just balances the leak) -- growth stopped
    half_late       pump capacity x 0.5 from t = 18.625                                      1311-1315
    fgf_early       ligand added to the cavity at t = 12.125 (44 cells) to 10 x the mean     1311-1315
                    cell-site level, booked as production (the ligand ledger stays closed)
    trap            cavity ligand decay x 50 of the tissue rate (model option), whole run    1311-1315
    control_res     cells secrete into and read the cavity: cavity_secretion = cavity_       1311-1315
                    sensing = 1 (model options, uptake on)
    hold_late_res   control_res with hold_late                                               1311-1315

GPU energy gradient (declared).  Commands: check, register, run, score.
"""
import argparse, json, os, time, traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

from benchmarks import one_clock as oc
from benchmarks import control_split as cs
from benchmarks import pump_capacity as pc
from benchmarks import polar_inheritance as pi
from embryo import reference_model as rm
from embryo import pocket_body as pb

base, ROOT, BENCH = oc.base, oc.ROOT, oc.BENCH
STUDY = 'lumen-sign-v1'
OUT = BENCH / STUDY
PROTOCOL = ROOT / 'docs/lumen_sign_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-11-claude-lumen-sign-verify.py'
TEST = ROOT / 'tests/test_lumen_sign_study.py'
DT, END = oc.DT, oc.END
CLOCK = pc.VARIANTS['early']
T32, T44, T64, MID = pi.T32, pi.T44, pi.T64, pi.MID
MARKS = pi.MARKS
SEEDS = (1311, 1312, 1313, 1314, 1315)
NEW = (1316, 1317, 1318, 1319, 1320)
CHECK_SEED = 1321
RES = dict(cavity_secretion=1., cavity_sensing=1.)
ARMS = dict(control=dict(), hold_late=dict(supply=0., start=T64), half_late=dict(supply=.5, start=T64),
            fgf_early=dict(bolus=10., bolus_t=T44), trap=dict(params=dict(cavity_ligand_decay=50.)),
            control_res=dict(params=RES), hold_late_res=dict(supply=0., start=T64, params=RES))
SEEDS_OF = {a: SEEDS + NEW if a in ('control', 'hold_late') else SEEDS for a in ARMS}
CONTROL_OF = dict(hold_late='control', half_late='control', fgf_early='control', trap='control', control_res='control',
                  hold_late_res='control_res')
FORECASTS = dict(L1=.60, L2=.85, L3=.10, L4=.35, L5=.50, L6=.60, L7=.80, L8=.60, L9=.60, L10=.10, L11=.35, L12=.80, L13=.60,
                 L14=.20, L15=.80)


class LumenCavity(pb.BodyCavity):
    """The reference model with a timed cut in pump capacity and an optional ligand bolus into the cavity."""

    def __init__(self, params, supply=1., start=None, bolus=0., bolus_t=None):
        super().__init__(params)
        self.supply, self.start, self.bolus, self.bolus_t = float(supply), start, float(bolus), bolus_t
        self.fraction, self.bolus_log, self.held_steps = 1., None, 0

    def lens_step(self, t, *args, **kwargs):
        self.fraction = self.supply if self.start is not None and t >= self.start - 1e-9 else 1.
        self.held_steps += self.fraction != 1.
        return super().lens_step(t, *args, **kwargs)

    def pump_capacity(self):
        native = super().pump_capacity()
        if self.fraction == 1.:
            return native
        if native is None:
            raise ValueError('the pump cut needs a finite pump capacity')
        fraction = self.fraction
        return lambda seconds: fraction * native(seconds)

    def grn_step(self, vols, rates, g, capacity, amounts, reaction, t, dt, clock):
        if self.bolus and self.bolus_log is None and self.nb and t >= self.bolus_t - 1e-9:
            room = self.ligand_unit * self.body_water
            tissue = float(np.mean(amounts[:, 2] / capacity))
            add = np.maximum(self.bolus * tissue * room - self.body_ligand, 0.)
            self.body_ligand = self.body_ligand + add
            reaction = np.array(reaction, float)
            reaction[0] += float(add.sum())                     # booked as production: the ligand ledger stays closed
            self.bolus_log = dict(t=float(t), added=float(add.sum()), tissue=tissue,
                                  concentration=(self.body_ligand / np.maximum(room, 1e-300)).tolist())
        return super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)


def jobs():
    return [dict(arm=a, seed=k) for a in ARMS for k in SEEDS_OF[a]]


def key(job):
    return job['arm'], job['seed']


def name(job):
    return f"{job['arm']}-{job['seed']}"


def build(arm, seed, dt=DT, end=END, device=None):
    rule = dict(ARMS[arm])
    settings = dict(CLOCK, **rule.pop('params', {}))
    if dt != DT and 'activate' in settings:
        settings['activate'] = round(settings['activate'] / dt) * dt
    if device:
        settings['gradient_device'] = device
    return LumenCavity(rm.params(seed, dt=dt, end=end, **settings), **rule)


def simulate(job, dt=DT):
    import torch
    torch.set_num_threads(1)
    dev = cs.device()
    model = build(job['arm'], job['seed'], dt=dt, device=dev)
    try:
        return model.run(), model, None, dev
    except Exception as error:                               # the partial history is kept
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:], dev


def summarize(job, result, model, error, dev, marks=MARKS):
    snapshots = result['snapshots'] if result else model.snapshots
    hit = lambda t: any(abs(t - m) < 1e-9 for m in marks)
    unit = model.p.water_pl() if callable(model.p.water_pl) else model.p.water_pl
    out = dict(job=job, device=dev, reached=snapshots[-1]['t'] if snapshots else None, planned_end=END,
               cells=[dict(t=s['t'], addresses=s['addresses'], labels=s['labels'], inner=s['inner'], state=s['state'])
                      for s in snapshots if hit(s['t'])],
               history=[dict(t=s['t'], counts=[s['labels'].count(x) for x in (1, -1, 0)], cells=len(s['labels']), water_pl=s['water'] * unit)
                        for s in snapshots],
               reading=[dict(t=row['t'], mean=float(np.mean(row['read'])), bodies=[b['concentration'] for b in row['bodies']])
                        for row in model.ligand_trace],
               bolus=model.bolus_log, held_steps=model.held_steps, rejected_steps=model.rejected_steps, body_log=model.body_log)
    if error:
        out['error'] = error
        return out
    out.update(opened=[e['t'] for e in result['lens_events'] if e['event'] == 'open'], ledger=result['lens_ledger_pl'],
               status=result['lens_status'], envelope_vol_error=result['envelope_vol_error'],
               surface_area_max=result.get('body_surface_area_max', 0.), ligand_error=result.get('max_ligand_error'))
    return out


def task(job):
    begin = time.monotonic()
    out = summarize(job, *simulate(job))
    out['wall'] = time.monotonic() - begin
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), round(out['wall']), out.get('error', '')[:200]


# ----------------------------------------------------------------------------- measurements
def at(r, t=END):
    return next(c for c in r['cells'] if abs(c['t'] - t) < 1e-9)


def count(r, label, t=END):
    """Cells with this label (1 NANOG-high, -1 GATA6-high, 0 undecided) at time t."""
    return at(r, t)['labels'].count(label)


def level(r, column, t=END):
    """Mean NANOG (column 0) or GATA6 (column 1) concentration over all cells at time t."""
    return float(np.mean([s[column] for s in at(r, t)['state']]))


def water(r, t):
    return next(h['water_pl'] for h in r['history'] if abs(h['t'] - t) < 1e-9)


def reading(r, start=T64, stop=END):
    """Mean over steps ending in (start, stop] of the mean ligand level the cells read."""
    rows = [x['mean'] for x in r['reading'] if start + 1e-9 < x['t'] <= stop + 1e-9]
    return float(np.mean(rows)) if rows else None


def score(table):
    out, stats = dict.fromkeys(FORECASTS), {}
    ok = lambda r: oc.finished(r) and oc.clean(r)
    done = {a: all(oc.finished(table.get((a, k))) for k in SEEDS_OF[a]) for a in ARMS}
    stats.update(total=len(jobs()), finished=sum(oc.finished(r) for r in table.values()),
                 unfinished=sorted(name(j) for j in jobs() if not oc.finished(table.get(key(j)))),
                 unclean=sorted(name(j) for j in jobs() if oc.finished(table.get(key(j))) and not oc.clean(table[key(j)])))
    out['L1'] = all(ok(table.get(key(j))) for j in jobs())
    for a, full in done.items():
        if not full:
            continue
        runs = [table[a, k] for k in SEEDS_OF[a]]
        stats[a] = dict(nanog_high=[count(r, 1) for r in runs], gata6_high=[count(r, -1) for r in runs], undecided=[count(r, 0) for r in runs],
                        undecided_64=[count(r, 0, T64) for r in runs], nanog_level=[level(r, 0) for r in runs],
                        gata6_level=[level(r, 1) for r in runs], water_64=[water(r, T64) for r in runs], water_end=[water(r, END) for r in runs],
                        reading_late=[reading(r) for r in runs], reading_mid=[reading(r, T44, T64) for r in runs],
                        held_steps=[r['held_steps'] for r in runs], bolus=[r['bolus'] for r in runs], rejected_steps=[r['rejected_steps'] for r in runs])
    S = lambda a, f: stats[a][f]
    pair = lambda a, f: list(zip(S(a, f), S(CONTROL_OF[a], f)[:len(SEEDS_OF[a])]))      # paired by history
    n_of = lambda flags: sum(bool(x) for x in flags)
    if done['hold_late']:
        out['L2'] = all(e <= 1.05 * s for e, s in zip(S('hold_late', 'water_end'), S('hold_late', 'water_64')))
    if done['hold_late'] and done['control']:
        out['L3'] = n_of(x < c for x, c in pair('hold_late', 'gata6_high')) >= 6
        out['L4'] = n_of(x > c for x, c in pair('hold_late', 'gata6_high')) >= 6
        out['L5'] = n_of(abs(x - c) <= 1 for x, c in pair('hold_late', 'gata6_high')) >= 6
        out['L6'] = n_of(x > c for x, c in pair('hold_late', 'gata6_level')) >= 8
        out['L7'] = n_of(x is not None and c is not None and x > c for x, c in pair('hold_late', 'reading_late')) >= 8
    if done['half_late'] and done['hold_late'] and done['control']:
        h = S('hold_late', 'gata6_level')[:len(SEEDS)]
        out['L8'] = n_of(min(c, x) <= y <= max(c, x) for (y, c), x in zip(pair('half_late', 'gata6_level'), h)) >= 4
    if done['fgf_early'] and done['control']:
        out['L9'] = n_of(x > c for x, c in pair('fgf_early', 'gata6_high')) >= 4
        out['L10'] = n_of(x > c for x, c in pair('fgf_early', 'nanog_high')) >= 3
        out['L11'] = n_of(x < c for x, c in pair('fgf_early', 'undecided_64')) >= 3
    if done['trap'] and done['control']:
        out['L12'] = n_of(x < c for x, c in pair('trap', 'gata6_high')) >= 4
    if done['control_res'] and done['control']:
        out['L13'] = n_of(abs(x - c) <= 2 for x, c in pair('control_res', 'gata6_high')) >= 4
    if done['hold_late_res'] and done['control_res']:
        out['L14'] = n_of(x < c for x, c in pair('hold_late_res', 'gata6_high')) >= 3
    if all(done.values()):
        half = n_of(x < c for x, c in pair('half_late', 'gata6_high')) >= 3
        out['L15'] = not (out['L3'] or half or out['L14'])
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


def pins():
    files = [Path(__file__), Path(oc.__file__), Path(cs.__file__), Path(pc.__file__), Path(pi.__file__), Path(rm.__file__),
             ROOT / 'embryo/live_cavity.py', ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py', ROOT / 'embryo/power_cell_batch.py',
             PROTOCOL, VERIFIER, TEST]
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if OUT.exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py', 'embryo/reference_model.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, clock=CLOCK, arms=ARMS, seeds_of=SEEDS_OF,
        control_of=CONTROL_OF, reference=rm.SETTINGS, jobs=len(jobs()), pins=pins()), indent=1))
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


def check_one(arm):
    job = dict(arm=arm, seed=CHECK_SEED)
    return arm, json.loads(json.dumps(summarize(job, *simulate(job, dt=.5), marks=CHECK_MARKS)))


def cmd_check():
    """History 1321 at step 0.5, every arm in full, on the GPU, through summary and scoring.  No outcome printed."""
    begin = time.monotonic()
    os.nice(19)
    with ProcessPoolExecutor(4) as pool:
        made = dict(pool.map(check_one, list(ARMS)))
    for a, out in made.items():
        print(a, 'finished on ' + out['device'] if 'error' not in out else 'FAILED at t = %s: %s' % (out['reached'], out['error'][:300]))
    assert all('error' not in v for v in made.values())
    assert all((v['held_steps'] > 0) == ('supply' in ARMS[a]) for a, v in made.items()), 'pump cut'
    assert all((v['bolus'] is not None) == ('bolus' in ARMS[a]) for a, v in made.items()), 'bolus'
    assert all(v['reading'] for v in made.values()), 'no ligand reading recorded'
    table = {}
    for j in jobs():
        run = json.loads(json.dumps(made[j['arm']]))
        for rows in (run['cells'], run['history']):
            for c in list(rows):
                for coarse, fine in zip(CHECK_MARKS, MARKS):
                    if abs(c['t'] - coarse) < 1e-9 and coarse != fine:
                        rows.append(dict(c, t=fine))
        table[key(j)] = run
    result = score(table)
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
