"""Inner-cluster study: do contractile apolar cells, acting during the first cavity expansion, keep the inner cells
as one cluster beside an off-centre cavity?

Protocol: docs/inner_cluster_protocol.md.  inner-mass-retention-v1: radial divisions make 10-13 inner cells at 32
cells, but when the cavity opens then, every inner cell ends up lining it (the inner cells are a layer between cavity
and outer cells, not a cluster), the cavity moves from depth 0.5-0.6 to the centre within about three time units, and
the lining layer is squeezed to the surface.  Position-keyed tensions only slow this.

Here the tensions are keyed on the cell's state.  Every arm has radial divisions at the 8-to-16 and 16-to-32 rounds,
unequal polarity inheritance (inner daughters start apolar), and the apolar surface tension of polar-inheritance-v1.
With a = 1 - polarity (0 polarised, 1 apolar), the new rules act once a cavity body exists (from about t = 9.4):

    cavity faces          tension x (1 + m a)              apolar cells are contractile on the cavity too
    apolar-apolar faces   tension x (1 - c a_i a_j)        apolar cells adhere to each other

    arm         m (surface and cavity)   c      clock
    base        0.725, surface only      0      early    (must equal oriented-division-v1 radial_polar-early)
    free15      0.725                    0      early    (ratio 1.5, Maitre et al. 2016)
    free3       2                        0      early
    free3_coh   2                        0.5    early and supply
    free5_coh   4                        0.5    early

No model file is edited: the rules are applied in a subclass by wrapping pocket_body.relax_enclosed for the step.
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
from benchmarks import blastocyst_dividing_zygote_cavitation as ref
from embryo import reference_model as rm
from embryo import pocket_body as pb

base, ROOT, BENCH = oc.base, oc.ROOT, oc.BENCH
STUDY = 'inner-cluster-v1'
OUT, OLD = BENCH / STUDY, BENCH / 'oriented-division-v1'
PROTOCOL = ROOT / 'docs/inner_cluster_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-11-claude-inner-cluster-verify.py'
TEST = ROOT / 'tests/test_inner_cluster_study.py'
SEEDS, DT, END = oc.SEEDS, oc.DT, oc.END
CLOCKS = pc.VARIANTS
ARMS = dict(base=dict(k=pi.K, m=0., c=0.), free15=dict(k=pi.K, m=pi.K, c=0.), free3=dict(k=2., m=2., c=0.),
            free3_coh=dict(k=2., m=2., c=.5), free5_coh=dict(k=4., m=4., c=.5))
PAIRS = [(a, 'early') for a in ARMS] + [('free3_coh', 'supply')]
T32, T44, T64, MID = pi.T32, pi.T44, pi.T64, pi.MID
MARKS = pi.MARKS
MASS = 8
FORECASTS = dict(C1=.25, C2=.85, C3=.45, C4=.35, C5=.40, C6=.30, C7=.20, C8=.25, C9=.30, C10=.70, C11=.55, C12=.60)


def state_tensions(tensions, pol, n, m, c):
    """The face tensions with the state-keyed rules applied (a copy; cells first, then bodies)."""
    a = 1. - np.clip(np.asarray(pol, float), 0., 1.)
    t = np.array(tensions, float)
    if m:
        t[:n, n:] *= (1. + m * a)[:, None]
        t[n:, :n] *= (1. + m * a)[None, :]
    if c:
        t[:n, :n] *= 1. - c * np.outer(a, a)
    return t


class ClusterCavity(od.OrientedCavity):
    """Radial divisions, unequal polarity inheritance and state-keyed tensions of apolar cells."""

    def __init__(self, params, k=0., m=0., c=0.):
        super().__init__(params, beta=od.RADIAL, inherit=True, k=k)
        self.m, self.c, self.applied = float(m), float(c), 0

    def move(self, sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume):
        if not (self.m or self.c):
            return super().move(sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume)
        model_relax, n = pb.relax_enclosed, len(sites)

        def relax(allsites, gm, shares, normals, offsets, tensions, wall, n_cells, *rest, **kw):
            assert n_cells == n
            self.applied += 1
            return model_relax(allsites, gm, shares, normals, offsets, state_tensions(tensions, pol, n, self.m, self.c), wall, n_cells,
                               *rest, **kw)

        pb.relax_enclosed = relax
        try:
            return super().move(sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume)
        finally:
            pb.relax_enclosed = model_relax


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
    model = ClusterCavity(rm.params(job['seed'], dt=dt, end=END, gradient_device=dev, **settings), **ARMS[job['arm']])
    try:
        return model.run(), model, None, dev
    except Exception as error:                               # the partial history is kept
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:], dev


def summarize(job, result, model, error, dev, marks=MARKS):
    out = od.summarize(job, result, model, error, dev, marks=marks)
    out['state_steps'] = model.applied
    return out


def task(job):
    begin = time.monotonic()
    out = summarize(job, *simulate(job))
    out['wall'] = time.monotonic() - begin
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), round(out['wall']), out.get('error', '')[:200]


# ----------------------------------------------------------------------------- measurements
inner, high, at, same_as, one_sided, inner_high = ic.inner, ic.high, ic.at, pi.same_as, pi.one_sided, od.inner_high


def old_base():
    return {k: json.loads((OLD / 'runs' / f'radial_polar-early-{k}.json').read_text()) for k in SEEDS}


def lining(r):
    """Inner cells touching the largest cavity body at the end, and all inner cells."""
    c = ic.placed(r)
    return [c.get('inner_cells'), inner(r)]


def score(table, old=None):
    old = old or old_base()
    out, stats = dict.fromkeys(FORECASTS), {}
    ok = lambda r: oc.finished(r) and oc.clean(r)
    done = {p: all(oc.finished(table.get((*p, k))) for k in SEEDS) for p in PAIRS}
    stats.update(total=len(jobs()), finished=sum(oc.finished(r) for r in table.values()),
                 unfinished=sorted(name(j) for j in jobs() if not oc.finished(table.get(key(j)))),
                 unclean=sorted(name(j) for j in jobs() if oc.finished(table.get(key(j))) and not oc.clean(table[key(j)])))
    out['C1'] = all(ok(table.get(key(j))) for j in jobs())
    for p, full in done.items():
        if not full:
            continue
        runs = [table[(*p, k)] for k in SEEDS]
        stats['-'.join(p)] = dict(
            **{f'inner_{n}': [inner(r, t) for r in runs] for n, t in (('32', T32), ('44', T44), ('64', T64), ('mid', MID), ('end', END))},
            inner_peak=[max(h['inner'] for h in r['history']) for r in runs], lining_end=[lining(r) for r in runs],
            opened=[min(r['opened']) if r['opened'] else None for r in runs], high_end=[high(r) for r in runs],
            inner_high_end=[inner_high(r) for r in runs], water_end=[oc.water(r, END) for r in runs], one_sided=[one_sided(r) for r in runs],
            depth_end=[ic.placed(r).get('depth') for r in runs], side_cos_end=[ic.placed(r).get('inner_side_cos') for r in runs],
            near_um=[ic.placed(r).get('near_um') for r in runs], far_um=[ic.placed(r).get('far_um') for r in runs],
            bodies_end=[ic.placed(r)['bodies'] for r in runs], rejected_steps=[r.get('rejected_steps') for r in runs],
            state_steps=[r.get('state_steps') for r in runs])
    S = lambda a, c='early': stats[f'{a}-{c}']
    many = lambda xs, n: sum(x >= n for x in xs) >= 4
    sided = lambda a, c='early': sum(S(a, c)['one_sided']) >= 4
    if done['base', 'early']:
        out['C2'] = all(same_as(table['base', 'early', k], old[k]) for k in SEEDS)
    if done['free3', 'early']:
        out['C3'] = many(S('free3')['inner_64'], MASS)
        out['C4'] = many(S('free3')['inner_end'], MASS)
    if done['free15', 'early']:
        out['C5'] = many(S('free15')['inner_64'], MASS)
    if done['free3_coh', 'early']:
        out['C6'] = many(S('free3_coh')['inner_end'], MASS)
        out['C7'] = sided('free3_coh')
    if done['free5_coh', 'early']:
        out['C8'] = many(S('free5_coh')['inner_end'], MASS)
        out['C9'] = sum(d is not None and d >= .15 for d in S('free5_coh')['depth_end']) >= 4
    if done['free3_coh', 'supply']:
        out['C10'] = many(S('free3_coh', 'supply')['inner_end'], 12)
    if done['base', 'early'] and done['free3_coh', 'early']:
        out['C11'] = sum(abs(a - b) <= 3 for a, b in zip(S('free3_coh')['high_end'], S('base')['high_end'])) >= 4
    if all(done.values()):
        out['C12'] = not any(sum(stats['-'.join(p)]['one_sided']) >= 4 for p in PAIRS)
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


def pins():
    files = [Path(__file__), Path(oc.__file__), Path(cs.__file__), Path(pc.__file__), Path(ic.__file__), Path(pi.__file__), Path(od.__file__),
             Path(rm.__file__), Path(ref.__file__), ROOT / 'embryo/live_cavity.py', ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py',
             ROOT / 'embryo/power_cell_batch.py', PROTOCOL, VERIFIER, TEST,
             *[OLD / 'runs' / f'radial_polar-early-{k}.json' for k in SEEDS]]
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if OUT.exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py', 'embryo/reference_model.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, clocks=CLOCKS, arms=ARMS, radial=od.RADIAL, inherit=True, pairs=PAIRS, rounds=od.ROUNDS,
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
    assert all(len(v['axes']) == 24 for v in made.values()), 'the radial bias was not applied as designed'
    assert all((v['state_steps'] > 0) == bool(ARMS[a]['m'] or ARMS[a]['c']) for (a, c, _), v in made.items()), 'state rules'
    table, old = {}, {}
    for j in jobs():
        run = json.loads(json.dumps(made[j['arm'], j['clock'], 1316]))
        for rows in (run['cells'], run['history']):
            for c in list(rows):
                for coarse, fine in zip(CHECK_MARKS, MARKS):
                    if abs(c['t'] - coarse) < 1e-9 and coarse != fine:
                        rows.append(dict(c, t=fine))
        table[key(j)] = run
        old.setdefault(j['seed'], run)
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
