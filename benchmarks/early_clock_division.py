"""Does an inner mass survive a cavity that opens at 32 cells while the embryo keeps dividing? (early-clock-division-v1)

Protocol: docs/early_clock_division_protocol.md.  Radial chassis with the passive stage-1 TE/ICM layer, early clock
(pump on at t = 9.125, 32 cells).  The model class is inner-retention-volume-v1's (pump-capacity factor, shell
records), imported unchanged, with one addition: the rounds whose division axis is radial can include 32 -> 64.

    arm            cells   pump     radial rounds
    early          64      full     8->16, 16->32          (the chassis: oriented-division-v1 radial_polar-early)
    early128       128     full     8->16, 16->32
    half128        128     half     8->16, 16->32
    r5_128         128     full     8->16, 16->32, 32->64  (an upper bound on inner cells made beside the cavity)
    r5_half128     128     half     8->16, 16->32, 32->64

The late-clock comparison at 128 cells is inner-retention-volume-v1's archived `grow128` arm.  No model file is
edited.  GPU energy gradient (declared).  Commands: check, register, run, score.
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
from benchmarks import trophectoderm_layer as tl
from benchmarks import inner_retention_volume as irv
from benchmarks import blastocyst_dividing_zygote_cavitation as ref
from embryo import reference_model as rm

base, ROOT, BENCH = oc.base, oc.ROOT, oc.BENCH
STUDY = 'early-clock-division-v1'
OUT, OLD, LATE = BENCH / STUDY, BENCH / 'oriented-division-v1', BENCH / 'inner-retention-volume-v1'
PROTOCOL = ROOT / 'docs/early_clock_division_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-13-claude-early-clock-division-verify.py'
TEST = ROOT / 'tests/test_early_clock_division_study.py'
SEEDS, DT, END = oc.SEEDS, oc.DT, oc.END
CLOCK = 'early'
SETTINGS = pc.VARIANTS[CLOCK]
CH = tl.CHASSIS['rad']
R5 = (*od.ROUNDS, 5)                                         # mothers of address length 5: the 32 -> 64 round
ARMS = dict(early=dict(), early128=dict(rounds=1), half128=dict(rounds=1, rate=.5), r5_128=dict(rounds=1, radial=R5),
            r5_half128=dict(rounds=1, rate=.5, radial=R5))
MARKS = tl.MARKS
V0, VOLUMES = irv.V0, (150., 270., 400.)                     # pL: the reference state, and the volumes read
MASS, SIDE = 8, -.5
FORECASTS = dict(D1=.65, D2=.88, D3=.40, D4=.12, D5=.55, D6=.85, D7=.50, D8=.70, D9=.35, D10=.55, D11=.45, D12=.40, D13=.65)


# ----------------------------------------------------------------------------- the model
class DivisionCavity(irv.RetentionCavity):
    """inner-retention-volume-v1's chassis with a choice of the rounds whose division axis is radial."""

    def __init__(self, params, beta=0., inherit=False, k=0., rate=1., radial=od.ROUNDS):
        radial = tuple(int(x) for x in radial)
        if not radial or tuple(sorted(set(radial))) != radial or radial[:len(od.ROUNDS)] != tuple(od.ROUNDS):
            raise ValueError('the radial rounds must extend the chassis rounds, in order')
        super().__init__(params, beta=beta, inherit=inherit, k=k, rate=rate)
        self.rounds = radial


# ----------------------------------------------------------------------------- runs
def jobs():
    return [dict(arm=a, clock=CLOCK, seed=k) for a in ARMS for k in SEEDS]


key, name = ic.key, ic.name


def build(job, dt=DT):
    arm = ARMS[job['arm']]
    settings = dict(SETTINGS)
    if dt != DT:
        settings['activate'] = round(settings['activate'] / dt) * dt
    if arm.get('rounds'):
        settings['extra_division_rounds'] = arm['rounds']
    dev = cs.device()
    return DivisionCavity(rm.params(job['seed'], dt=dt, end=END, gradient_device=dev, **settings), beta=CH['beta'],
                          inherit=CH['inherit'], k=CH['k'], rate=arm.get('rate', 1.), radial=arm.get('radial', od.ROUNDS)), dev


def simulate(job, dt=DT):
    import torch
    torch.set_num_threads(1)
    model, dev = build(job, dt=dt)
    try:
        return model.run(), model, None, dev
    except Exception as error:                               # the partial history is kept
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:], dev


def summarize(job, result, model, error, dev, marks=MARKS):
    out = irv.summarize(job, result, model, error, dev, marks=marks)
    out.update(radial=list(model.rounds), activate=model.p.activate)
    return out


def task(job):
    begin = time.monotonic()
    out = summarize(job, *simulate(job))
    out['wall'] = time.monotonic() - begin
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), round(out['wall']), out.get('error', '')[:200]


# ----------------------------------------------------------------------------- measurements
ok_run, at, inner, labels = irv.ok_run, irv.at, irv.inner, irv.labels
time_at_volume, inner_at_volume, kept, kept_at_volume, shell_at = irv.time_at_volume, irv.inner_at_volume, irv.kept, irv.kept_at_volume, irv.shell_at


def time_at_cells(r, n):
    """The first saved time with n cells (None if never)."""
    row = next((h for h in r['history'] if h['cells'] == n), None)
    return None if row is None else row['t']


def icm_class(r, t):
    """ICM-class cells (inner and exposed) at a saved step."""
    row = at(r['layer_history'], t)
    return None if row is None else row['icm_in'] + row['icm_out']


def replay_match(r, old):
    if old is None or not oc.finished(r) or not oc.finished(old):
        return False
    for t in MARKS:
        a, b = at(r['cells'], t), at(old['cells'], t)
        if a is None or b is None or a['addresses'] != b['addresses'] or a['labels'] != b['labels'] or list(a['inner']) != list(b['inner']):
            return False
    return abs(oc.water(r, END) - oc.water(old, END)) <= .01


def old_record(seed):
    p = OLD / 'runs' / f'radial_polar-{CLOCK}-{seed}.json'
    return json.loads(p.read_text()) if p.exists() else None


def late_record(seed):
    p = LATE / 'runs' / f'grow128-supply-{seed}.json'
    return json.loads(p.read_text()) if p.exists() else None


def lineage_changes(r64, r128):
    """Six-digit lineages of the 128-cell run with a daughter whose end label differs from the 64-cell run's cell
    (None if the two runs do not share the 64 lineages)."""
    a, b = labels(r64), labels(r128)
    if any(len(x) != 6 for x in a) or any(len(x) != 7 for x in b) or set(a) != {x[:6] for x in b}:
        return None
    return sum(any(b[y] != a[x] for y in b if y[:6] == x) for x in a)


def depth(r):
    """Depth of the largest cavity body at the end (None without a record)."""
    row = next((c for c in reversed(r['cavity']) if abs(c['t'] - END) < 1e-9), None)
    return None if row is None else row.get('depth')


def state(r, t):
    """What is read at one saved step."""
    if t is None:
        return None
    h, s = at(r['history'], t), shell_at(r, t)
    t0 = time_at_volume(r, V0)
    return dict(t=t, cells=h['cells'], water=h['water_pl'], inner=h['inner'], icm=icm_class(r, t),
                kept=None if t0 is None or t < t0 else kept(r, t0, t)[0], pressure_pa=s['pressure_pa'] if s else None,
                side_cos=s['icm_side_cos'] if s else None, exposed=s['icm_exposed'] if s else None,
                thickness_low_um=s['thickness_low_um'] if s else None)


def score(table, old=None, late=None):
    old = old if old is not None else {k: old_record(k) for k in SEEDS}
    late = late if late is not None else {k: late_record(k) for k in SEEDS}
    out, stats = dict.fromkeys(FORECASTS), {}
    K = lambda a, k: key(dict(arm=a, clock=CLOCK, seed=k))
    done = {a: all(oc.finished(table.get(K(a, k))) for k in SEEDS) for a in ARMS}
    stats.update(total=len(jobs()), finished=sum(oc.finished(r) for r in table.values()),
                 unfinished=sorted(name(j) for j in jobs() if not oc.finished(table.get(key(j)))),
                 unclean=sorted(name(j) for j in jobs() if oc.finished(table.get(key(j))) and not ok_run(table[key(j)])),
                 surface=sorted(name(j) for j in jobs() if oc.finished(table.get(key(j))) and table[key(j)]['surface_area_max'] > 0.))
    out['D1'] = all(ok_run(table.get(key(j))) for j in jobs())
    R = lambda a: [table[K(a, k)] for k in SEEDS]
    four = lambda flags: sum(bool(x) for x in flags) >= 4
    for a in ARMS:
        if not done[a]:
            continue
        runs = R(a)
        stats[a] = dict(end=[state(r, END) for r in runs], at_64=[state(r, time_at_cells(r, 64)) for r in runs],
                        at_128=[state(r, time_at_cells(r, 128)) for r in runs],
                        at_volume={f'{v:g}': [state(r, time_at_volume(r, v)) for r in runs] for v in (V0, *VOLUMES)},
                        census_end=[tl.census(r, END) for r in runs], depth_end=[depth(r) for r in runs],
                        inner_peak=[max(h['inner'] for h in r['history']) for r in runs])
    end = lambda a: [s['inner'] for s in stats[a]['end']]
    n128 = lambda a: [None if s is None else s['inner'] for s in stats[a]['at_128']]
    if done['early']:
        stats['early']['replay'] = [replay_match(r, old.get(k)) for r, k in zip(R('early'), SEEDS)]
        out['D2'] = all(stats['early']['replay'])
    if done['early128']:
        out['D3'] = four(n is not None and n >= MASS for n in n128('early128'))
        out['D4'] = four(n >= MASS for n in end('early128'))
    if done['half128']:
        out['D5'] = four(n >= 12 for n in end('half128'))
        if all(oc.finished(late.get(k)) for k in SEEDS):
            rows = [dict(early=inner_at_volume(r, 270.), late=inner_at_volume(late[k], 270.)) for r, k in zip(R('half128'), SEEDS)]
            stats['half128']['late_clock_270'] = rows
            out['D6'] = four(None not in (x['early'], x['late']) and x['early'] < x['late'] for x in rows)
            out['D7'] = four(None not in (x['early'], x['late']) and 2 * x['early'] >= x['late'] for x in rows)
    if done['early128'] and done['r5_128']:
        out['D8'] = four(None not in (x, y) and y - x >= 5 for x, y in zip(n128('early128'), n128('r5_128')))
    if done['r5_128']:
        out['D9'] = four(n >= MASS for n in end('r5_128'))
    if done['r5_half128']:
        s = stats['r5_half128']
        out['D10'] = four(n >= 16 for n in end('r5_half128'))
        out['D11'] = four(c['icm'] >= 16 and e['side_cos'] is not None and e['side_cos'] <= SIDE for c, e in zip(s['census_end'], s['end']))
        out['D12'] = four(c['icm_nanog'] >= 2 and c['icm_gata6'] >= 2 for c in s['census_end'])
    if done['early'] and done['early128']:
        changed = [lineage_changes(x, y) for x, y in zip(R('early'), R('early128'))]
        stats['early128']['lineage_changes'] = changed
        out['D13'] = four(c is not None and c <= 2 for c in changed)
    return finish(out, stats)


def finish(out, stats):
    out = {k: (bool(v) if v is not None else None) for k, v in out.items()}
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


def pins():
    files = [Path(__file__), Path(irv.__file__), Path(tl.__file__), tl.DESIGN, Path(oc.__file__), Path(cs.__file__), Path(pc.__file__),
             Path(ic.__file__), Path(pi.__file__), Path(od.__file__), Path(rm.__file__), Path(ref.__file__),
             ROOT / 'benchmarks/blastocyst_moving_lumen_icm.py', ROOT / 'benchmarks/blastocyst_power_network.py', ROOT / 'embryo/live_cavity.py',
             ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py', ROOT / 'embryo/power_cell_batch.py',
             ROOT / 'embryo/power_partition.py', ROOT / 'embryo/extracellular_amount.py', ROOT / 'embryo/extracellular.py',
             ROOT / 'embryo/regulation.py', PROTOCOL, VERIFIER, TEST, *[OLD / 'runs' / f'radial_polar-{CLOCK}-{k}.json' for k in SEEDS],
             *[LATE / 'runs' / f'grow128-supply-{k}.json' for k in SEEDS]]
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if OUT.exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py', 'embryo/reference_model.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, clock=SETTINGS, arms=ARMS, chassis=CH,
        reference_volume=V0, volumes=VOLUMES, mass=MASS, side=SIDE, reference=rm.SETTINGS, jobs=len(jobs()), pins=pins()), indent=1))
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
    order = sorted(jobs(), key=lambda j: not ARMS[j['arm']].get('rounds'))        # the slow runs first
    with ProcessPoolExecutor(workers) as pool:
        for future in as_completed([pool.submit(task, j) for j in order]):
            print('finished', *future.result(), flush=True)
    print(json.dumps(cmd_score()['outcomes'], indent=1))


CHECK_MARKS = pi.CHECK_MARKS


def check_one(job):
    return key(job), json.loads(json.dumps(summarize(job, *simulate(job, dt=.5), marks=CHECK_MARKS)))


def check_table(made):
    table = {}
    for j in jobs():
        run = json.loads(json.dumps(made[j['arm'], j['clock'], 1316]))
        for rows in (run['cells'], run['history'], run['layer_cells'], run['layer_history'], run['cavity'], run['shell'], run['layer_steps']):
            for c in list(rows):
                for coarse, fine in zip(CHECK_MARKS, MARKS):
                    if abs(c['t'] - coarse) < 1e-9 and coarse != fine:
                        rows.append(dict(c, t=fine))
        table[key(j)] = run
    return table


def cmd_check(workers=1, save=None):
    """History 1316 at step 0.5, every arm in full, on the GPU, through summary and scoring.  Only the mechanism's
    bookkeeping is asserted (cell number, pump factor, which rounds were made radial); no outcome is printed."""
    begin = time.monotonic()
    os.nice(19)
    with ProcessPoolExecutor(workers) as pool:
        made = dict(pool.map(check_one, [dict(arm=a, clock=CLOCK, seed=1316) for a in ARMS]))
    for (a, c, _), v in made.items():
        print(a, c, 'finished on ' + v['device'] if 'error' not in v else 'FAILED at t = %s: %s' % (v['reached'], v['error'][:300]))
    assert all('error' not in v and v['layer_aligned'] and v['polarity_aligned'] for v in made.values()), 'alignment'
    for (a, c, _), v in made.items():
        arm = ARMS[a]
        assert len(v['shell']) == v['water_steps'] > 0 and any(s['body'] for s in v['shell']), (a, 'shell records')
        assert v['rate'] == arm.get('rate', 1.) and v['hold'] is None and v['rounds'] == arm.get('rounds', 0), (a, 'settings')
        assert tuple(v['radial']) == tuple(arm.get('radial', od.ROUNDS)) and v['activate'] == 9., (a, 'radial rounds and pump start')
        assert at(v['history'], END)['cells'] == (128 if arm.get('rounds') else 64), (a, 'cell number')
        fifth = [x for x in v['axes'] if len(x['mother']) == 5]
        assert all(len(x['mother']) in v['radial'] for x in v['axes']) and bool(fifth) == ('radial' in arm), (a, 'radial axes')
        assert all(x['cos'] > .99 for x in v['axes']), (a, 'axis not radial')
    W = lambda a: at(made[a, CLOCK, 1316]['history'], END)['water_pl']
    assert .4 < W('half128') / W('early128') < .6 and .4 < W('r5_half128') / W('r5_128') < .6, 'half pump rate'
    table = check_table(made)
    if save:
        Path(save).write_text(json.dumps({json.dumps(list(k)): v for k, v in table.items()}))
    result = score(table, old={k: table[key(dict(arm='early', clock=CLOCK, seed=k))] for k in SEEDS})
    missing = [k for k, v in result['outcomes'].items() if v is None]
    assert not missing, ('a forecast could not be scored', missing)
    assert all(old_record(k) is not None and late_record(k) is not None for k in SEEDS), 'archived runs'
    print(f'check completed in {time.monotonic() - begin:.1f} s (no model outcome printed)')
    return made


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest='cmd', required=True)
    for cmd in ('register', 'score'):
        sub.add_parser(cmd)
    c = sub.add_parser('check'); c.add_argument('--workers', type=int, default=1); c.add_argument('--save', default=None)
    r = sub.add_parser('run'); r.add_argument('--workers', type=int, default=5)
    args = parser.parse_args()
    if args.cmd == 'run':
        cmd_run(args.workers)
    elif args.cmd == 'check':
        cmd_check(args.workers, args.save)
    else:
        dict(register=cmd_register, score=cmd_score)[args.cmd]()
