"""Trophectoderm/ICM layer, stage 1, version 2: the position-driven Hippo-YAP switch of trophectoderm-layer-v1, with
the two fixes found by Codex's review before v1 ran (v1 withdrawn, never run).

Protocol: docs/trophectoderm_layer_v2_protocol.md.  Design: docs/trophectoderm_layer_design.md.  The switch, its
constants and both chassis are v1's (imported from benchmarks/trophectoderm_layer.py, unchanged).

Fix 1, position changes: a change of a cell's inside/outside status counts only when the cell (or its ancestor) held
the old status for 1 unit before, and the cell and all its descendants hold the new status for 1 unit after, with the
run long enough to see it.  A cell already in the destination class (TE outside, ICM inside) is "already matched";
the others are scored for conversion: the first sample within 6 units at which the cell and all its descendants carry
the destination class while all keep the new position.

Fix 2, where FGF4 comes from versus how much: besides the ICM-source rule (secretion x R(u)), a matched arm scales
every cell's secretion by one factor f = sum(s N R(u)) / sum(s N) at each network step (s: secretion capacity, N:
NANOG concentration at the step start), so total secretion equals the ICM-source total in the same state but is spread
over all cells.

    arm          chassis                                   FGF4 secretion
    ref_layer    frozen reference, early clock             unchanged
    ref_icm      the same                                  x R(u)  (TE cells stop)
    ref_matched  the same                                  x f     (same total, every cell)
    rad_layer    radial + inheritance + k 0.725, late      unchanged
    rad_icm      the same                                  x R(u)
    rad_matched  the same                                  x f

No model file is edited.  64 cells, GPU energy gradient (declared).  Commands: check, register, run, score.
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
from benchmarks import blastocyst_dividing_zygote_cavitation as ref
from embryo import reference_model as rm

base, ROOT, BENCH = oc.base, oc.ROOT, oc.BENCH
STUDY = 'trophectoderm-layer-v2'
OUT, OLD, WITHDRAWN = BENCH / STUDY, BENCH / 'oriented-division-v1', BENCH / 'trophectoderm-layer-v1'
PROTOCOL = ROOT / 'docs/trophectoderm_layer_v2_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-12-claude-trophectoderm-layer-v2-verify.py'
TEST = ROOT / 'tests/test_trophectoderm_layer_v2_study.py'
SEEDS, DT, END = oc.SEEDS, oc.DT, oc.END
CLOCKS, CHASSIS = pc.VARIANTS, tl.CHASSIS
ARMS = dict(ref_layer=dict(chassis='ref', fgf=None), ref_icm=dict(chassis='ref', fgf='icm'), ref_matched=dict(chassis='ref', fgf='matched'),
            rad_layer=dict(chassis='rad', fgf=None), rad_icm=dict(chassis='rad', fgf='icm'), rad_matched=dict(chassis='rad', fgf='matched'))
T32, T44, T64, MID = tl.T32, tl.T44, tl.T64, tl.MID
MARKS = tl.MARKS
HOLD, WINDOW = 1., 6.
FORECASTS = dict(M1=.40, M2=.70, M3=.85, M4=.55, M5=.80, M6=.65, M7=.70, M8=.50, M9=.70, M10=.75, M11=.80)


class LayerCavityV2(tl.LayerCavity):
    """v1's switch; FGF4 secretion unchanged (None), repressed by u ('icm'), or scaled to the same total ('matched')."""

    def __init__(self, params, beta=0., inherit=False, k=0., fgf=None):
        if fgf not in (None, 'icm', 'matched'):
            raise ValueError(f'unknown FGF4 rule {fgf!r}')
        super().__init__(params, beta=beta, inherit=inherit, k=k, fgf=False)
        self.mode, self.matched_factors = fgf, []

    def factors(self, rates, amounts, vols):
        factor = self.secretion_factor(self.grn_addresses)
        if self.mode == 'matched':
            flux = np.asarray(rates, float)[:, 0] * np.clip(np.asarray(amounts, float)[:, 0] / np.asarray(vols, float), 0., None)
            total = float(flux.sum())
            f = float(flux @ factor / total) if total > 0. else float(factor.mean())
            factor = np.full(len(factor), f)
            self.matched_factors.append(f)
        return factor

    def grn_step(self, vols, rates, g, capacity, amounts, reaction, t, dt, clock):
        if self.mode:
            rates = np.array(rates, float)
            rates[:, 0] = rates[:, 0] * self.factors(rates, amounts, vols)
            self.fgf_steps += 1
        return super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)


# ----------------------------------------------------------------------------- position changes (fix 1)
def lineage_events(steps):
    """Position changes from the per-step strings: steps = [dict(t, addresses, inner '0/1', cls 'T/I/U')]."""
    rows = [(s['t'], dict(zip(s['addresses'], s['inner'])), dict(zip(s['addresses'], s['cls']))) for s in steps]
    if not rows:
        return []
    end, events = rows[-1][0], []
    for k in range(1, len(rows)):
        t, inner, cls = rows[k]
        if t <= tl.T_C or end < t + HOLD - 1e-9:
            continue
        for a, now in inner.items():
            was = rows[k - 1][1].get(a)
            if was is None or was == now:
                continue
            ok = True
            for j in range(k - 1, -1, -1):                   # before: the cell, or its ancestor, kept the old status
                tj, inn, _ = rows[j]
                if tj < t - HOLD - 1e-9:
                    break
                rep = next((a[:i] for i in range(len(a), -1, -1) if a[:i] in inn), None)
                if rep is None or inn[rep] != was:
                    ok = False
                    break
            for j in range(k, len(rows)):                    # after: the cell and all its descendants keep the new status
                if not ok or rows[j][0] > t + HOLD + 1e-9:
                    break
                ok = all(v == now for x, v in rows[j][1].items() if x.startswith(a))
            if not ok:
                continue
            want = 'I' if now == '1' else 'T'
            converted = None
            if cls[a] != want:
                for j in range(k, len(rows)):
                    if rows[j][0] > t + WINDOW + 1e-9:
                        break
                    members = [x for x in rows[j][1] if x.startswith(a)]
                    if any(rows[j][1][x] != now for x in members):
                        break
                    if members and all(rows[j][2][x] == want for x in members):
                        converted = round(rows[j][0] - t, 6)
                        break
            events.append(dict(address=a, t=t, inward=now == '1', start=cls[a], already=cls[a] == want, converted=converted))
    return events


# ----------------------------------------------------------------------------- runs
def jobs():
    return [dict(arm=a, clock=CHASSIS[ARMS[a]['chassis']]['clock'], seed=k) for a in ARMS for k in SEEDS]


key, name = ic.key, ic.name


def simulate(job, dt=DT):
    import torch
    torch.set_num_threads(1)
    arm = ARMS[job['arm']]
    ch = CHASSIS[arm['chassis']]
    settings = dict(CLOCKS[ch['clock']])
    if dt != DT and 'activate' in settings:
        settings['activate'] = round(settings['activate'] / dt) * dt
    dev = cs.device()
    model = LayerCavityV2(rm.params(job['seed'], dt=dt, end=END, gradient_device=dev, **settings), beta=ch['beta'], inherit=ch['inherit'],
                          k=ch['k'], fgf=arm['fgf'])
    try:
        return model.run(), model, None, dev
    except Exception as error:                               # the partial history is kept
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:], dev


def summarize(job, result, model, error, dev, marks=MARKS):
    out = tl.summarize(job, result, model, error, dev, marks=marks)
    out.pop('exposures', None)                               # v1's rule; replaced by the lineage rule below
    f = model.matched_factors
    out.update(fgf=model.mode, fgf_steps=model.fgf_steps,
               matched_factor=dict(n=len(f), min=min(f), mean=float(np.mean(f)), max=max(f)) if f else None,
               events=lineage_events(out['layer_steps']) if out['layer_aligned'] else None)
    return out


def task(job):
    begin = time.monotonic()
    out = summarize(job, *simulate(job))
    out['wall'] = time.monotonic() - begin
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), round(out['wall']), out.get('error', '')[:200]


# ----------------------------------------------------------------------------- measurements
census, pattern, nanog_share = tl.census, tl.pattern, tl.nanog_share


def score(table):
    out, stats = dict.fromkeys(FORECASTS), {}
    ok = lambda r: oc.finished(r) and oc.clean(r) and r.get('layer_aligned')
    K = lambda a, k: key(dict(arm=a, clock=CHASSIS[ARMS[a]['chassis']]['clock'], seed=k))
    done = {a: all(oc.finished(table.get(K(a, k))) for k in SEEDS) for a in ARMS}
    stats.update(total=len(jobs()), finished=sum(oc.finished(r) for r in table.values()),
                 unfinished=sorted(name(j) for j in jobs() if not oc.finished(table.get(key(j)))),
                 unclean=sorted(name(j) for j in jobs() if oc.finished(table.get(key(j))) and not ok(table[key(j)])))
    out['M1'] = all(ok(table.get(key(j))) for j in jobs())
    R = lambda a: [table[K(a, k)] for k in SEEDS]
    for a, full in done.items():
        if not full:
            continue
        runs = R(a)
        stats[a] = dict(**{f'census_{n}': [census(r, t) for r in runs] for n, t in (('32', T32), ('44', T44), ('64', T64), ('mid', MID), ('end', END))},
                        events=[r['events'] for r in runs], water_end=[oc.water(r, END) for r in runs], opened=[r.get('opened') for r in runs],
                        depth_end=[ic.placed(r).get('depth') for r in runs], fgf_steps=[r['fgf_steps'] for r in runs],
                        matched_factor=[r.get('matched_factor') for r in runs])
    four = lambda flags: sum(bool(x) for x in flags) >= 4
    share = lambda c: nanog_share(c)
    if done['rad_layer']:
        s = stats['rad_layer']
        out['M2'] = four(pattern(c) for c in s['census_64'])
        out['M3'] = four(c['inner'] > 0 and c['icm_in'] < .5 * c['inner'] for c in s['census_32'])
        out['M9'] = four(c['icm_nanog'] >= 2 and c['icm_gata6'] >= 2 for c in s['census_64'])
    if done['ref_layer']:
        need = [e for run in stats['ref_layer']['events'] for e in run if not e['inward'] and e['t'] >= T32 and not e['already']]
        out['M4'] = bool(need) and sum(e['converted'] is not None for e in need) >= .5 * len(need)
        stats['ref_layer']['outward_after_32'] = dict(
            needing_conversion=len(need), converted=sum(e['converted'] is not None for e in need),
            already=sum(1 for run in stats['ref_layer']['events'] for e in run if not e['inward'] and e['t'] >= T32 and e['already']))
    if done['ref_layer'] and done['ref_icm']:
        a, b = stats['ref_layer'], stats['ref_icm']
        out['M5'] = four(y['gata6'] < x['gata6'] for x, y in zip(a['census_end'], b['census_end']))
        out['M10'] = four(abs(y - x) <= .1 * x for x, y in zip(a['water_end'], b['water_end']))
    if done['ref_layer'] and done['ref_matched']:
        out['M11'] = four(y['gata6'] < x['gata6'] for x, y in zip(stats['ref_layer']['census_end'], stats['ref_matched']['census_end']))
    if done['rad_icm']:
        out['M8'] = four(c['icm_nanog'] >= 2 and c['icm_gata6'] >= 2 for c in stats['rad_icm']['census_64'])
    if done['rad_icm'] and done['rad_matched']:
        pairs = zip(stats['rad_icm']['census_64'], stats['rad_matched']['census_64'])
        out['M6'] = four(share(x) is not None and share(y) is not None and share(x) < share(y) for x, y in pairs)
    if done['rad_icm'] and done['rad_layer']:
        pairs = zip(stats['rad_layer']['census_64'], stats['rad_icm']['census_64'])
        out['M7'] = four(share(x) is not None and share(y) is not None and share(y) > share(x) for x, y in pairs)
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


def pins():
    files = [Path(__file__), Path(tl.__file__), tl.DESIGN, Path(oc.__file__), Path(cs.__file__), Path(pc.__file__), Path(ic.__file__),
             Path(pi.__file__), Path(od.__file__), Path(rm.__file__), Path(ref.__file__), ROOT / 'embryo/live_cavity.py',
             ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py', ROOT / 'embryo/power_cell_batch.py',
             ROOT / 'embryo/extracellular_amount.py', PROTOCOL, VERIFIER, TEST,
             *[OLD / 'runs' / f"{CHASSIS[c]['old']}-{k}.json" for c in CHASSIS for k in SEEDS]]
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if OUT.exists():
        raise FileExistsError('already registered')
    if (WITHDRAWN / 'runs').exists() or not (WITHDRAWN / 'WITHDRAWN.md').exists():
        raise ValueError('v1 must be withdrawn and never run')
    OUT.mkdir(parents=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py', 'embryo/reference_model.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), replaces='trophectoderm-layer-v1 (withdrawn before any run)',
        forecasts=FORECASTS, clocks=CLOCKS, arms=ARMS, chassis=CHASSIS,
        layer=dict(t_c=tl.T_C, tau_y=tl.TAU_Y, tau=tl.TAU, h=tl.H, r=tl.R_REP, cut=tl.CUT, substeps=tl.SUB, hold=HOLD, window=WINDOW),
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


def cmd_check(workers=1):
    """History 1316 at step 0.5, every arm in full, on the GPU, through summary and scoring.  No outcome printed."""
    begin = time.monotonic()
    os.nice(19)
    with ProcessPoolExecutor(workers) as pool:
        made = dict(pool.map(check_one, [dict(arm=a, clock=CHASSIS[ARMS[a]['chassis']]['clock'], seed=1316) for a in ARMS]))
    for (a, c, _), v in made.items():
        print(a, c, 'finished on ' + v['device'] if 'error' not in v else 'FAILED at t = %s: %s' % (v['reached'], v['error'][:300]))
    assert all('error' not in v and v['layer_aligned'] and v['polarity_aligned'] and v['events'] is not None for v in made.values())
    assert all((v['fgf_steps'] > 0) == (ARMS[a]['fgf'] is not None) for (a, c, _), v in made.items()), 'the FGF4 rule'
    assert all((v['matched_factor'] is not None) == (ARMS[a]['fgf'] == 'matched') for (a, c, _), v in made.items()), 'the matched factor'
    assert all(v['matched_factor'] is None or 0. < v['matched_factor']['min'] <= v['matched_factor']['max'] <= 1. + 1e-12 for v in made.values())
    assert all(len(v['layer_cells']) == 1 + len(CHECK_MARKS) and 'exposures' not in v for v in made.values()), 'marks'
    table = {}
    for j in jobs():
        run = json.loads(json.dumps(made[j['arm'], j['clock'], 1316]))
        for rows in (run['cells'], run['history'], run['layer_cells'], run['cavity']):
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
    for cmd in ('register', 'score'):
        sub.add_parser(cmd)
    c = sub.add_parser('check'); c.add_argument('--workers', type=int, default=1)
    r = sub.add_parser('run'); r.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    if args.cmd == 'run':
        cmd_run(args.workers)
    elif args.cmd == 'check':
        cmd_check(args.workers)
    else:
        dict(register=cmd_register, score=cmd_score)[args.cmd]()
