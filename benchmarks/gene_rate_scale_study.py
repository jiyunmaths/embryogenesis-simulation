"""gene-rate-scale-v1: the frozen configuration with its gene rates slowed to the measured NANOG rate.

The factor is fixed by measurement, not fitted: NANOG's protein half-life is 2.3 h
(Abranches, Bekman & Henrique 2013, PLoS ONE 8(3):e59928, Fig 3A, cycloheximide chase
in mouse ES cells), and Saiz et al. 2020 Appendix 1 non-dimensionalise the circuit with
time in units of 1/delta_n, so one model unit IS the NANOG time constant, 2.3/ln2 =
3.32 h.  The model's division clock puts one unit at 1.6 h, so the circuit runs
1.6/3.32 = 0.4822 too fast relative to the cleavage schedule.  `gene_rate_scale`
multiplies the intracellular N and G rates by that factor and leaves the extracellular
ligand, the cleavage schedule and every hours-calibrated window untouched.

Desk work behind it: reviews/2026-12-19-claude-nanog-gata6-rates/result.md.
No pinned file is edited; the dose arm reuses half_dose.DoseCavity unchanged.
"""
import argparse, json, os, time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

from benchmarks import coupled_lead_confirmation as clc
from benchmarks import explore_retention as x
from benchmarks import half_dose as hd

base, ROOT, BENCH = clc.base, clc.ROOT, clc.BENCH
STUDY = 'gene-rate-scale-v1'
OUT = BENCH / STUDY
PROTOCOL = ROOT / 'docs/gene_rate_scale_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-19-claude-gene-rate-scale-verify.py'
TEST = ROOT / 'tests/test_gene_rate_scale_study.py'
SEEDS, CHECK_SEED, STEP, END = clc.SEEDS, 1316, hd.STEP, clc.END

HL_NANOG, UNIT_CLOCK = 2.3, 1.6                        # measured half-life (h); the division-clock time unit (h)
FACTOR = float(round(UNIT_CLOCK/(HL_NANOG/np.log(2.)), 4))   # 0.4822
ARMS = dict(base=dict(),
            slow=dict(settings=dict(gene_rate_scale=FACTOR)),
            slow_gata6_half=dict(settings=dict(gene_rate_scale=FACTOR), gata6_dose=.5))

# thresholds, all fixed before any outcome was computed
T = dict(min_cells=3, delay=4.0, ratio=(1.5, 2.6), embryo64=(17.0, 35.0, 47.9), kept=.25,
         water=(335., 525.), side=-.9, undecided=.80, open_margin=0.)
FORECASTS = dict(G1=.80, G2=.90, G3=.85, G4=.70, G5=.85, G6=.45, G7=.80,
                 G8=.85, G9=.70, G10=.80, G11=.55, G12=.90)


def options(arm):
    opt = dict(clc.options('control'), dt=STEP)
    a = dict(ARMS[arm])
    opt['settings'] = dict(opt['settings'], **a.pop('settings', {}))
    return dict(opt, **a)


def jobs():
    """Base and slow for every history first (the primary comparison), then the half-Gata6 arm."""
    return ([dict(arm=a, seed=k) for k in SEEDS for a in ('base', 'slow')]
            + [dict(arm='slow_gata6_half', seed=k) for k in SEEDS])


name = lambda j: f"{j['arm']}-{j['seed']}"


def task(job, end=END, folder=None, opt=None):
    """One run through the screen's own `run_one`, with the dose class installed in this process only.
    The dose record and the gene factor are read back off the model that ran, not off the options."""
    x.ExploreCavity, x.OUT = hd.DoseCavity, (Path(folder) if folder else OUT)
    hd.DoseCavity.made.clear()
    out = x.run_one(dict(batch='runs', arm=job['arm'], seed=job['seed'], end=end,
                         opt=opt or options(job['arm']), max_wall=None))
    model, path = hd.DoseCavity.made[-1], x.OUT / 'runs' / f"{name(job)}.json"
    r = json.loads(path.read_text())
    r['dose'] = dict(fgf4=model.fgf4_dose, gata6=model.gata6_dose,
                     calls=model.hd_calls, intervals=model.hd_intervals)
    r['gene_rate_scale'] = float(model.p.gene_rate_scale)
    path.write_text(json.dumps(r))
    return out


# ----------------------------------------------------------------------------- readings
def clean(r, arm):
    """The confirmation rule and the half step, the arm's dose record, and the gene factor that actually ran."""
    if r.get('gene_rate_scale') != ARMS[arm].get('settings', {}).get('gene_rate_scale', 1.):
        return False
    dose_arm = 'gata6_half' if arm.endswith('gata6_half') else None
    if not hd.clean(r, dose_arm):
        return False
    if dose_arm is not None:
        return True                      # hd.clean has already checked the dose record
    d = r.get('dose') or {}
    return (d.get('fgf4') == 1. and d.get('gata6') == 1.
            and d.get('calls', 0) > 0 and d.get('intervals') == 0)


def settle(r):
    """The later of the two half-times: when BOTH lineages have reached half their final ICM share."""
    a, b = hd.half_time(r, 1), hd.half_time(r, -1)
    return None if a is None or b is None else max(a, b)


def shares64(r):
    """EPI / PrE / unresolved percentages of ICM cells on the last row with 64 to 89 cells."""
    for w in reversed(r['rows']):
        if 64 <= w['n'] <= 89:
            m = clc.icm(w)
            if not m.sum():
                return None
            lab = np.array(w['labels'])[m]
            return tuple(round(100.*float((lab == s).mean()), 1) for s in (1, -1, 0))
    return None


def readings(r):
    c = hd.readings(r)
    last = r['rows'][-1]
    return dict(settle=settle(r), shares64=shares64(r), icm=c['icm'], nanog=c['nanog'],
                gata6=c['gata6'], undecided=c['undecided'],
                water=c.get('water'), side=c.get('side'), first_open=r.get('first_open'),
                labels={a: int(l) for a, l in zip(last['addresses'], last['labels'])})


def pins():
    return {str(p.relative_to(ROOT)): base.sha256(p) for p in
            (Path(__file__), PROTOCOL, VERIFIER, TEST,
             ROOT/'embryo/extracellular_amount.py', ROOT/'embryo/live_cavity.py',
             ROOT/'embryo/pocket_body.py', ROOT/'embryo/regulation.py',
             ROOT/'tests/test_gene_rate_scale.py',
             ROOT/'benchmarks/half_dose.py', ROOT/'benchmarks/coupled_lead_confirmation.py',
             ROOT/'benchmarks/explore_retention.py') if p.exists()}


def cmd_register():
    if (OUT/'registration.json').exists():
        raise SystemExit(f'{STUDY} is already registered')
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT/'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%dT%H:%M:%S'),
        factor=FACTOR, half_life_h=HL_NANOG, unit_clock_h=UNIT_CLOCK,
        arms=ARMS, seeds=list(SEEDS), step=STEP, end=END,
        thresholds=T, forecasts=FORECASTS, pins=pins()), indent=1))
    print(f'{STUDY} registered: factor {FACTOR}, {len(jobs())} runs, {len(FORECASTS)} forecasts')


def cmd_run(workers, folder=None, end=END):
    todo = [j for j in jobs() if not ((Path(folder) if folder else OUT)/'runs'/f'{name(j)}.json').exists()]
    print(f'{len(todo)} of {len(jobs())} runs to do, {workers} workers', flush=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futures = {pool.submit(task, j, end, folder): j for j in todo}
        for f in as_completed(futures):
            j = futures[f]
            try:
                f.result()
                print(f'done {name(j)}', flush=True)
            except Exception as exc:
                print(f'FAILED {name(j)}: {type(exc).__name__}: {exc}', flush=True)


def cmd_check(folder, end=4.):
    """A short two-arm run that exercises the full loop, written outside the study folder."""
    Path(folder).mkdir(parents=True, exist_ok=True)
    for arm in ('base', 'slow'):
        task(dict(arm=arm, seed=CHECK_SEED), end=end, folder=folder)
        r = json.loads((Path(folder)/'runs'/f'{arm}-{CHECK_SEED}.json').read_text())
        print(arm, 'rows', len(r['rows']), 'n', r['rows'][-1]['n'],
              'gene_rate_scale', r['gene_rate_scale'], flush=True)
    a, b = (json.loads((Path(folder)/'runs'/f'{k}-{CHECK_SEED}.json').read_text()) for k in ('base', 'slow'))
    diff = max(abs(np.array(a['rows'][-1]['ng']) - np.array(b['rows'][-1]['ng'])).ravel())
    print(f'largest |ng| difference on the last row: {diff:.6g} (must be > 0)')
    assert diff > 0, 'the gene factor changed nothing: the option is not reaching the network'


def main():
    p = argparse.ArgumentParser()
    p.add_argument('command', choices=('check', 'register', 'run'))
    p.add_argument('--workers', type=int, default=4)
    p.add_argument('--folder', default=None)
    p.add_argument('--end', type=float, default=None)
    a = p.parse_args()
    if a.command == 'check':
        cmd_check(a.folder or '/tmp/claude-1000/s/989902485368/scratchpad/grs-check', a.end or 4.)
    elif a.command == 'register':
        cmd_register()
    else:
        cmd_run(a.workers, a.folder, a.end or END)


if __name__ == '__main__':
    main()
