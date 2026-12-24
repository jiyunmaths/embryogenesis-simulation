"""FGF4 from the ICM at the normal total (fgf4-source-location-v1).

Protocol: docs/fgf4_source_location_protocol.md.  The TE/ICM switch, its constants and both chassis are
trophectoderm-layer-v1's (benchmarks/trophectoderm_layer.py, unchanged); the `_all` arms are trophectoderm-layer-v2's
layer arms run again with extra records.

At each network step, with s the secretion capacity, N the NANOG concentration at the step start and u the TE
programme, every cell's secretion is multiplied by

    factor_i = R(u_i) * S / S_icm,   S = sum s N,   S_icm = sum s N R(u)

so total secretion at the step start equals what every cell would secrete in the same state, but it comes from the
ICM-class cells (a TE cell keeps ~6% of its weight).  While every weight is 1 (before compaction) the factor is
exactly 1.  The sensitivity arm applies the same pattern at 1/1000 strength, 1 + 0.001 (factor - 1), still at the
all-cell total: labels feed back into the mechanics, so it measures how far a tiny, location-shaped change spreads.

    arm          chassis                                   FGF4 secretion
    ref_all      frozen reference, early clock             unchanged
    ref_icmsrc   the same                                  x factor
    rad_all      radial + inheritance + k 0.725, late      unchanged
    rad_icmsrc   the same                                  x factor
    rad_milli    the same                                  x (1 + 0.001 (factor - 1))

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
from embryo import live_cavity as lc
from embryo import reference_model as rm

base, ROOT, BENCH = oc.base, oc.ROOT, oc.BENCH
STUDY = 'fgf4-source-location-v1'
OUT, V2 = BENCH / STUDY, BENCH / 'trophectoderm-layer-v2'
PROTOCOL = ROOT / 'docs/fgf4_source_location_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-12-claude-fgf4-source-location-verify.py'
TEST = ROOT / 'tests/test_fgf4_source_location_study.py'
SEEDS, DT, END = oc.SEEDS, oc.DT, oc.END
CLOCKS, CHASSIS = pc.VARIANTS, tl.CHASSIS
ARMS = dict(ref_all=dict(chassis='ref', source=None), ref_icmsrc=dict(chassis='ref', source='icm'),
            rad_all=dict(chassis='rad', source=None), rad_icmsrc=dict(chassis='rad', source='icm'),
            rad_milli=dict(chassis='rad', source='milli'))
MILLI = 1e-3
V2_ARM = dict(ref_all='ref_layer', rad_all='rad_layer')
T32, T44, T64, MID = tl.T32, tl.T44, tl.T64, tl.MID
MARKS = tl.MARKS
GATE = .05                                                   # 99th percentile |end-of-step mismatch|
FORECASTS = dict(S1=.85, S2=.90, S3=.80, S4=.70, S5=.25, S6=.65, S7=.65, S8=.20, S9=.65, S10=.60)


class SourceCavity(tl.LayerCavity):
    """v1's switch, passive; with source 'icm' FGF4 secretion is re-weighted by R(u) at the all-cell total, with
    'milli' the same pattern at 1/1000 strength."""

    def __init__(self, params, beta=0., inherit=False, k=0., source=None, marks=MARKS):
        if source not in (None, 'icm', 'milli'):
            raise ValueError(f'unknown FGF4 source {source!r}')
        super().__init__(params, beta=beta, inherit=inherit, k=k, fgf=False)
        self.source, self.source_trace, self.marks = source, [], set(round(t, 8) for t in marks)

    def weighting(self, rates, amounts, vols):
        """(factor applied, scale S/S_icm, share S_icm/S, total S) at the step start."""
        s = np.asarray(rates, float)[:, 0]
        n0 = np.clip(np.asarray(amounts, float)[:, 0] / np.asarray(vols, float), 0., None)
        w = self.secretion_factor(self.grn_addresses)
        total, own = float(s @ n0), float((s * n0) @ w)
        scale = 1. if np.all(w == 1.) else (total / own if own > 0. else 1.)
        full = w * scale
        factor = dict(icm=full, milli=1. + MILLI * (full - 1.)).get(self.source, np.ones(len(s)))
        return factor, scale, (own / total if total > 0. else None), total

    def grn_step(self, vols, rates, g, capacity, amounts, reaction, t, dt, clock):
        s = np.array(rates, float)[:, 0]
        factor, scale, share, total = self.weighting(rates, amounts, vols)
        if self.source:
            rates = np.array(rates, float)
            rates[:, 0] = s * factor
            self.fgf_steps += 1
        out = super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)
        n1 = np.clip(np.asarray(out[1], float)[:, 0] / np.asarray(vols, float), 0., None)
        end_total = float(s @ n1)
        stamp = round(t + dt, 8)
        row = dict(t=stamp, scale=scale, share=share, start_total=total, end_total=end_total,
                   mismatch=float((s * factor) @ n1 / end_total - 1.) if end_total > 0. else 0.)
        if stamp in self.marks:
            n = len(s)
            gg = np.asarray(g, float)[:n, :n] * lc.CFG['length_squared']
            cls = tl.classes(*np.array([self.layer[a][1:] for a in self.grn_addresses], float).T)
            theta = np.broadcast_to(np.asarray(self.grn_options.get('decay', lc.CFG['theta']), float), (n,))
            row['cells'] = dict(addresses=list(self.grn_addresses), factor=factor.tolist(), link=gg.sum(axis=1).tolist(),
                                te_link=(gg @ (cls == 1)).tolist(), icm_link=(gg @ (cls == -1)).tolist(),
                                loss=(theta * np.asarray(capacity, float)[:n] + np.asarray(rates, float)[:, 1]).tolist())
        self.source_trace.append(row)
        return out


# ----------------------------------------------------------------------------- runs
def jobs():
    return [dict(arm=a, clock=CHASSIS[ARMS[a]['chassis']]['clock'], seed=k) for a in ARMS for k in SEEDS]


key, name = ic.key, ic.name


def simulate(job, dt=DT, marks=MARKS):
    import torch
    torch.set_num_threads(1)
    arm = ARMS[job['arm']]
    ch = CHASSIS[arm['chassis']]
    settings = dict(CLOCKS[ch['clock']])
    if dt != DT and 'activate' in settings:
        settings['activate'] = round(settings['activate'] / dt) * dt
    dev = cs.device()
    model = SourceCavity(rm.params(job['seed'], dt=dt, end=END, gradient_device=dev, **settings), beta=ch['beta'], inherit=ch['inherit'],
                         k=ch['k'], source=arm['source'], marks=marks)
    try:
        return model.run(), model, None, dev
    except Exception as error:                               # the partial history is kept
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:], dev


def summarize(job, result, model, error, dev, marks=MARKS):
    out = tl.summarize(job, result, model, error, dev, marks=marks)
    out.pop('exposures', None)
    snaps = result['snapshots'] if result else model.snapshots
    m = len(snaps)
    trace = model.layer_trace[-m:] if m else []
    raw = {round(r['t'], 8): r for r in getattr(model, 'raw_trace', [])}
    src = {r['t']: r for r in model.source_trace}
    keep = set(round(t, 8) for t in marks)
    aligned = bool(out['layer_aligned']) and m > 0 and all(
        round(s['t'], 8) in raw and raw[round(s['t'], 8)]['addresses'] == list(s['addresses']) and round(s['t'], 8) in src
        and (round(s['t'], 8) not in keep or src[round(s['t'], 8)]['cells']['addresses'] == list(s['addresses'])) for s in snaps)
    history, levels = [], []
    if aligned:
        for s, tr in zip(snaps, trace):
            t = round(s['t'], 8)
            sensed, state = np.array(raw[t]['raw'], float), np.array(s['state'], float)
            cls, inner = tl.classes(tr['u'], tr['v']), np.array(s['inner'], bool)
            mean = lambda mask: float(sensed[mask].mean()) if mask.any() else None
            avg = float(sensed.mean())
            history.append(dict(t=s['t'], icm=mean(cls == -1), te=mean(cls == 1), un=mean(cls == 0), inner=mean(inner), outer=mean(~inner),
                                all=avg, cv=float(sensed.std() / avg) if avg > 0. else None, scale=src[t]['scale'], share=src[t]['share'],
                                mismatch=src[t]['mismatch'], start_total=src[t]['start_total'], end_total=src[t]['end_total']))
            if t in keep:
                c = src[t]['cells']
                levels.append(dict(t=s['t'], addresses=list(s['addresses']), N=state[:, 0].tolist(), G=state[:, 1].tolist(), F=state[:, 2].tolist(),
                                   sensed=sensed.tolist(), factor=c['factor'], link=c['link'], te_link=c['te_link'], icm_link=c['icm_link'],
                                   loss=c['loss']))
    late = [abs(r['mismatch']) for r in model.source_trace if r['t'] > tl.T_C]
    scales = [r['scale'] for r in model.source_trace if T32 < r['t'] <= T44 + 1e-9]
    out.update(source=model.source, fgf_steps=model.fgf_steps, levels_aligned=bool(aligned), fgf_history=history, levels=levels,
               mismatch=dict(n=len(late), p99=float(np.percentile(late, 99)), max=float(max(late))) if late else None,
               window_scale=dict(n=len(scales), min=min(scales), mean=float(np.mean(scales)), max=max(scales)) if scales else None)
    return out


def task(job):
    begin = time.monotonic()
    out = summarize(job, *simulate(job))
    out['wall'] = time.monotonic() - begin
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), round(out['wall']), out.get('error', '')[:200]


# ----------------------------------------------------------------------------- measurements
census, nanog_share = tl.census, tl.nanog_share


def at_history(r, t):
    return next(h for h in r['fgf_history'] if abs(h['t'] - t) < 1e-9)


def replay_match(r, old):
    """Addresses, inner flags and labels equal at every mark, u and v within 1e-9 (None if a record is missing)."""
    if old is None or not r.get('layer_cells'):
        return None
    for t in MARKS:
        a = next((c for c in r['layer_cells'] if abs(c['t'] - t) < 1e-9), None)
        b = next((c for c in old['layer_cells'] if abs(c['t'] - t) < 1e-9), None)
        if a is None or b is None or a['addresses'] != b['addresses'] or a['inner'] != b['inner'] or a['labels'] != b['labels']:
            return False
        if max(np.max(np.abs(np.subtract(a[x], b[x]))) for x in ('u', 'v')) > 1e-9:
            return False
    return True


def v2_record(arm, seed):
    p = V2 / 'runs' / f"{V2_ARM[arm]}-{CHASSIS[ARMS[arm]['chassis']]['clock']}-{seed}.json"
    return json.loads(p.read_text()) if p.exists() else None


def score(table, old=None):
    old = old if old is not None else {(a, k): v2_record(a, k) for a in V2_ARM for k in SEEDS}
    out, stats = dict.fromkeys(FORECASTS), {}
    ok = lambda r: oc.finished(r) and oc.clean(r) and r.get('layer_aligned') and r.get('levels_aligned')
    K = lambda a, k: key(dict(arm=a, clock=CHASSIS[ARMS[a]['chassis']]['clock'], seed=k))
    done = {a: all(oc.finished(table.get(K(a, k))) for k in SEEDS) for a in ARMS}
    stats.update(total=len(jobs()), finished=sum(oc.finished(r) for r in table.values()),
                 unfinished=sorted(name(j) for j in jobs() if not oc.finished(table.get(key(j)))),
                 unclean=sorted(name(j) for j in jobs() if oc.finished(table.get(key(j))) and not ok(table[key(j)])))
    out['S1'] = all(ok(table.get(key(j))) for j in jobs())
    R = lambda a: [table[K(a, k)] for k in SEEDS]
    for a, full in done.items():
        if not full:
            continue
        runs = R(a)
        stats[a] = dict(**{f'census_{n}': [census(r, t) for r in runs] for n, t in (('32', T32), ('44', T44), ('64', T64), ('mid', MID), ('end', END))},
                        fields_44=[at_history(r, T44) if r.get('levels_aligned') else None for r in runs],
                        water_end=[oc.water(r, END) for r in runs], opened=[r.get('opened') for r in runs],
                        fgf_steps=[r['fgf_steps'] for r in runs], mismatch=[r.get('mismatch') for r in runs],
                        window_scale=[r.get('window_scale') for r in runs])
    four = lambda flags: sum(bool(x) for x in flags) >= 4
    if done['ref_all'] and done['rad_all']:
        match = {f'{a}-{k}': replay_match(table[K(a, k)], old.get((a, k))) for a in V2_ARM for k in SEEDS}
        stats['replay'] = match
        out['S2'] = all(v is True for v in match.values())
    for a in ('ref_icmsrc', 'rad_icmsrc', 'rad_milli'):
        if done[a]:
            stats[a]['gate'] = all(m is not None and m['p99'] <= GATE for m in stats[a]['mismatch'])
    if done['rad_icmsrc']:
        out['S3'] = four(c['icm_gata6'] >= 2 for c in stats['rad_icmsrc']['census_64'])
        out['S6'] = four(c['nanog'] == 32 and c['gata6'] == 32 for c in stats['rad_icmsrc']['census_64'])
    if done['rad_all'] and done['rad_icmsrc']:
        pairs = list(zip(stats['rad_all']['census_64'], stats['rad_icmsrc']['census_64']))
        out['S4'] = four(abs(y['icm_nanog'] - x['icm_nanog']) <= 2 and abs(y['icm_gata6'] - x['icm_gata6']) <= 2 for x, y in pairs)
        out['S5'] = four(nanog_share(x) is not None and nanog_share(y) is not None and nanog_share(y) < nanog_share(x) for x, y in pairs)
        ratio = lambda h: h['icm'] / h['te'] if h and h['icm'] is not None and h['te'] else None
        enrich = [ratio(y) / ratio(x) if ratio(x) and ratio(y) is not None else None
                  for x, y in zip(stats['rad_all']['fields_44'], stats['rad_icmsrc']['fields_44'])]
        stats['rad_enrichment_44'] = enrich
        out['S8'] = four(e is not None and e >= 1.10 for e in enrich)
    if done['rad_all'] and done['rad_milli']:
        pairs = list(zip(stats['rad_all']['census_64'], stats['rad_milli']['census_64']))
        out['S10'] = four(all(x[f] == y[f] for f in ('icm_nanog', 'icm_gata6', 'nanog', 'gata6')) for x, y in pairs)
        if done['rad_icmsrc']:                               # reported, not scored: a location effect counts beyond the floor
            d = lambda x, y: abs(y['icm_nanog'] - x['icm_nanog']) + abs(y['icm_gata6'] - x['icm_gata6'])
            stats['distance_64'] = dict(icmsrc=[d(x, y) for x, y in zip(stats['rad_all']['census_64'], stats['rad_icmsrc']['census_64'])],
                                        milli=[d(x, y) for x, y in pairs])
    if done['rad_all']:
        out['S9'] = four(h is not None and h['cv'] is not None and h['cv'] < .10 for h in stats['rad_all']['fields_44'])
    if done['ref_all'] and done['ref_icmsrc']:
        pairs = zip(stats['ref_all']['census_64'], stats['ref_icmsrc']['census_64'])
        out['S7'] = four(abs(y['nanog'] - x['nanog']) <= 2 and abs(y['gata6'] - x['gata6']) <= 2 for x, y in pairs)
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


def pins():
    files = [Path(__file__), Path(tl.__file__), tl.DESIGN, Path(oc.__file__), Path(cs.__file__), Path(pc.__file__), Path(ic.__file__),
             Path(pi.__file__), Path(od.__file__), Path(rm.__file__), Path(ref.__file__), ROOT / 'embryo/live_cavity.py',
             ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py', ROOT / 'embryo/power_cell_batch.py',
             ROOT / 'embryo/extracellular_amount.py', ROOT / 'embryo/regulation.py', PROTOCOL, VERIFIER, TEST,
             *[V2 / 'runs' / f"{V2_ARM[a]}-{CHASSIS[ARMS[a]['chassis']]['clock']}-{k}.json" for a in V2_ARM for k in SEEDS]]
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if OUT.exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py', 'embryo/reference_model.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), follows='trophectoderm-layer-v2 (location untestable below the PrE level)',
        forecasts=FORECASTS, clocks=CLOCKS, arms=ARMS, chassis=CHASSIS, gate=GATE,
        layer=dict(t_c=tl.T_C, tau_y=tl.TAU_Y, tau=tl.TAU, h=tl.H, r=tl.R_REP, cut=tl.CUT, substeps=tl.SUB),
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
    return key(job), json.loads(json.dumps(summarize(job, *simulate(job, dt=.5, marks=CHECK_MARKS), marks=CHECK_MARKS)))


def cmd_check(workers=1):
    """History 1316 at step 0.5, every arm in full, on the GPU, through summary and scoring.  No outcome printed."""
    begin = time.monotonic()
    os.nice(19)
    with ProcessPoolExecutor(workers) as pool:
        made = dict(pool.map(check_one, [dict(arm=a, clock=CHASSIS[ARMS[a]['chassis']]['clock'], seed=1316) for a in ARMS]))
    for (a, c, _), v in made.items():
        print(a, c, 'finished on ' + v['device'] if 'error' not in v else 'FAILED at t = %s: %s' % (v['reached'], v['error'][:300]))
    assert all('error' not in v and v['layer_aligned'] and v['levels_aligned'] for v in made.values()), 'alignment'
    assert all((v['fgf_steps'] > 0) == (ARMS[a]['source'] is not None) for (a, c, _), v in made.items()), 'the source rule'
    assert all(len(v['levels']) == len(CHECK_MARKS) and len(v['fgf_history']) == len(v['history']) for v in made.values()), 'records'
    assert all(v['mismatch'] is not None and v['window_scale'] is not None for v in made.values()), 'matching records'
    assert all(abs(h['mismatch']) < 1e-12 for (a, c, _), v in made.items() if ARMS[a]['source'] is None for h in v['fgf_history']), 'controls'
    table = {}
    for j in jobs():
        run = json.loads(json.dumps(made[j['arm'], j['clock'], 1316]))
        for rows in (run['cells'], run['history'], run['layer_cells'], run['cavity'], run['fgf_history'], run['levels']):
            for c in list(rows):
                for coarse, fine in zip(CHECK_MARKS, MARKS):
                    if abs(c['t'] - coarse) < 1e-9 and coarse != fine:
                        rows.append(dict(c, t=fine))
        table[key(j)] = run
    fake_old = {(a, k): table[key(dict(arm=a, clock=CHASSIS[ARMS[a]['chassis']]['clock'], seed=k))] for a in V2_ARM for k in SEEDS}
    result = score(table, old=fake_old)
    assert all(v is not None for v in result['outcomes'].values()), 'a forecast could not be scored'
    assert all(v2_record(a, k) is not None for a in V2_ARM for k in SEEDS), 'v2 records'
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
