"""Independent check of coupled-lead-step-convergence-v1.  Written before any outcome was read.

Reads registration.json, this study's run files and the confirmation study's reference run files directly, and imports
nothing from the study or the model.  With its own code it checks that the reference files are the registered ones
(sha256), that every run used the registered configuration and time step, which runs are clean, and recomputes: inside
counts at 64 and 128 cells, the inner mass's side, the cavity volume, the two layers, the NANOG-high share, the stage
tables, every gap between time steps, every outcome and the Brier score.  Compares with summary.json.

Usage: python <this file> [study output directory [reference runs directory]]   (arguments exist for the dry run)
"""
import hashlib, json, math, sys
from pathlib import Path

BENCH = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else BENCH / 'coupled-lead-step-convergence-v1'
REF = Path(sys.argv[2]) if len(sys.argv) > 2 else BENCH / 'coupled-lead-confirmation-v1' / 'runs'
REG = json.loads((OUT / 'registration.json').read_text())
P = REG['forecasts']
END, CUT = 27., 10.
ALL, NEW_HALF, QUARTER = (1501, 1502, 1503, 1504, 1505), (1503, 1504, 1505), (1501, 1502)
STEP = {'control': None, 'control_repeat': None, 'control_fine': .0625, 'half': .0625, 'quarter': .03125}
SAIZ = {'64-89': (17.0, 35.0, 47.9), '90-119': (37.9, 50.3, 11.8)}
CONFIG = dict(k=1.5, k_from=9.125, lock=True, enclosed=False, seal=100., relax_n=4, beta=.8, coh=.5, clock=3., clock_z=.4, cav_n=3.,
              part=.05, part_from=32)
NEW = [f'quarter-{k}' for k in QUARTER] + [f'half-{k}' for k in NEW_HALF]
OLD = [f'control-{k}' for k in ALL] + [f'{a}-{k}' for a in ('control_fine', 'control_repeat') for k in QUARTER]
assert REG['jobs'] == NEW and sorted(REG['reference_runs']) == sorted(OLD), 'the registered job lists are not the expected ones'


def load(folder, tag):
    p = folder / f'{tag}.json'
    return json.loads(p.read_text()) if p.exists() else None


def configured(tag, r):
    """The saved job record carries the registered options, the control signal window and the arm's time step."""
    opt, arm = r['job']['opt'], tag.rsplit('-', 1)[0]
    return (all(opt.get(k) == v for k, v in CONFIG.items()) and opt['settings']['commit_time'] == .5
            and [list(w) for w in opt['settings']['signal_treatment']] == [[16., 1e9, 1.15, 0.]] and opt.get('dt') == STEP[arm]
            and r['job']['end'] == END and r['job']['seed'] == int(tag.rsplit('-', 1)[1]))


def good(r, step):
    if r is None or r['error'] is not None or r['reached'] is None or r['reached'] < END - 1e-9 or not r['rows']:
        return False
    last, c = r['rows'][-1], r['checks']
    if last['n'] != 128 or any(k not in last for k in ('ctr', 'cav', 'cav_face', 'out_um2')):
        return False
    if c['max_ligand_error'] is None or c['max_ligand_error'] > 1e-9 or c['lens_ledger_pl'] is None:
        return False
    if abs(r['rows'][1]['t'] - r['rows'][0]['t'] - (step or .125)) > 1e-9:               # the run really took the arm's step
        return False
    return abs(c['lens_ledger_pl']['residual']) <= 1e-2 and r['part_divisions'] == 96


def stage(r, lo, hi):
    acc, frames = [0., 0., 0.], 0
    for row in r['rows']:
        if lo <= row['n'] <= hi:
            f = [l for l, c in zip(row['labels'], row['cls']) if c == 'I']
            if f:
                frames += 1
                for i, s in enumerate((1, -1, 0)):
                    acc[i] += 100. * sum(l == s for l in f) / len(f)
    return [a / frames for a in acc] if frames else None


def layers(row):
    out, face, lab = row['out_um2'], row['cav_face'], row['labels']
    inside = [v < CUT for v in out]
    deep = [i for i in range(len(out)) if inside[i] and face[i] <= CUT]
    lining = [i for i in range(len(out)) if inside[i] and face[i] > CUT]
    tally = lambda idx: (len(idx), sum(lab[i] == 1 for i in idx), sum(lab[i] == -1 for i in idx))
    centre = [sum(row['ctr'][i][d] for i in range(len(out)) if inside[i]) / max(sum(inside), 1) for d in range(3)]
    norm = lambda v: math.sqrt(sum(u * u for u in v))
    cos = sum(u * v for u, v in zip(centre, row['cav'])) / max(norm(centre), 1e-9) / max(norm(row['cav']), 1e-9) if any(inside) else 0.
    return dict(strict=row['inner'].count('1'), inside=sum(inside), cos=cos, deep=tally(deep), lining=tally(lining))


def at_cells(r, n):
    rows = [layers(w) for w in r['rows'] if w['n'] == n and all(k in w for k in ('ctr', 'cav', 'out_um2'))]
    return {k: sum(g[k] for g in rows) / len(rows) for k in ('strict', 'inside', 'cos')} if rows else None


def nanog_all(r):
    lab = r['rows'][-1]['labels']
    return sum(l == 1 for l in lab) / len(lab)


def icm_share(r):
    f = [l for l, c in zip(r['rows'][-1]['labels'], r['rows'][-1]['cls']) if c == 'I']
    return sum(l == 1 for l in f) / len(f) if f else None


for tag, digest in REG['reference_runs'].items():
    assert hashlib.sha256((REF / f'{tag}.json').read_bytes()).hexdigest() == digest, ('reference run file is not the registered one', tag)
new = {tag: load(OUT / 'runs', tag) for tag in NEW}
old = {tag: load(REF, tag) for tag in OLD}
wrong = [tag for tag, r in {**new, **old}.items() if r is not None and not configured(tag, r)]
assert not wrong, ('a run did not use the registered configuration', wrong)
extra = sorted(p.stem for p in (OUT / 'runs').glob('*.json') if p.stem not in NEW) if (OUT / 'runs').exists() else []
assert not extra, ('unregistered run files', extra)
ok = {tag: good(r, STEP[tag.rsplit('-', 1)[0]]) for tag, r in new.items()}
assert all(good(r, STEP[tag.rsplit('-', 1)[0]]) for tag, r in old.items()), 'a reference run is not clean'
print('clean new runs', sum(ok.values()), 'of', len(ok), '| unclean:', sorted(t for t, v in ok.items() if not v))
O, N = dict.fromkeys(P), {}
O['S1'] = all(ok.values())
coarse = {k: old[f'control-{k}'] for k in ALL}
half = {k: (old[f'control_fine-{k}'] if k in QUARTER else (new[f'half-{k}'] if ok[f'half-{k}'] else None)) for k in ALL}
quarter = {k: (new[f'quarter-{k}'] if ok[f'quarter-{k}'] else None) for k in QUARTER}
fmt = lambda v: None if v is None else round(v, 2)
for k in ALL:
    line = []
    for label, r in (('coarse', coarse[k]), ('repeat', old.get(f'control_repeat-{k}')), ('half', half[k]), ('quarter', quarter.get(k))):
        if r is not None:
            a, e = at_cells(r, 128), layers(r['rows'][-1])
            line.append(f"{label}: strict {fmt(a['strict'])} inside {fmt(a['inside'])} at64 {fmt(at_cells(r, 64)['strict'])} cos {fmt(a['cos'])} "
                        f"water {round(r['rows'][-1]['water_pl'])} deep {e['deep']} lining {e['lining']} NANOG {fmt(nanog_all(r))}")
    print(k, *line, sep='\n    ')
if all(quarter[k] is not None for k in QUARTER):
    a = [(at_cells(half[k], 128), at_cells(quarter[k], 128)) for k in QUARTER]
    N['quarter_strict_gap'] = [abs(u['strict'] - v['strict']) for u, v in a]
    N['quarter_inside_gap'] = [abs(u['inside'] - v['inside']) for u, v in a]
    N['quarter_share_gap'] = [abs(nanog_all(half[k]) - nanog_all(quarter[k])) for k in QUARTER]
    O['S2'] = all(g <= 8. for g in N['quarter_strict_gap'])
    O['S3'] = all(g <= 4. for g in N['quarter_strict_gap'])
    O['S4'] = all(g <= 8. for g in N['quarter_inside_gap'])
    O['S5'] = all(g <= .05 for g in N['quarter_share_gap'])
    tables = [[(stage(half[k], lo, hi), stage(quarter[k], lo, hi)) for lo, hi in ((64, 89), (90, 119))] for k in QUARTER]
    if all(u and v for t in tables for u, v in t):
        N['quarter_stage_gap'] = [max(abs(a - b) for u, v in t for a, b in zip(u, v)) for t in tables]
        O['S17'] = all(g <= 10. for g in N['quarter_stage_gap'])
    print('quarter against half: strict gap', [fmt(g) for g in N['quarter_strict_gap']], '| inside gap', [fmt(g) for g in N['quarter_inside_gap']],
          '| NANOG share gap', [round(g, 3) for g in N['quarter_share_gap']], '| largest stage-table gap', [fmt(g) for g in N.get('quarter_stage_gap', [])])
if all(half[k] is not None for k in NEW_HALF):
    a = [(at_cells(coarse[k], 128), at_cells(half[k], 128)) for k in NEW_HALF]
    N['half_strict_gap'] = [abs(u['strict'] - v['strict']) for u, v in a]
    N['half_share_gap'] = [abs(nanog_all(coarse[k]) - nanog_all(half[k])) for k in NEW_HALF]
    N['half_strict64_gap'] = [abs(at_cells(coarse[k], 64)['strict'] - at_cells(half[k], 64)['strict']) for k in NEW_HALF]
    O['S6'] = all(g <= 8. for g in N['half_strict_gap'])
    O['S7'] = all(v['strict'] >= 20. for _, v in a)
    O['S8'] = all(23. <= v['inside'] <= 46. for _, v in a)
    O['S9'] = all(g <= .05 for g in N['half_share_gap'])
    O['S10'] = all(g <= 3. for g in N['half_strict64_gap'])
    end = [layers(half[k]['rows'][-1]) for k in NEW_HALF]
    O['S13'] = all(e['deep'][0] >= 4 and e['deep'][1] + e['deep'][2] > 0 and e['deep'][1] >= .8 * (e['deep'][1] + e['deep'][2])
                   and e['lining'][1] + e['lining'][2] > 0 and e['lining'][2] >= .7 * (e['lining'][1] + e['lining'][2]) for e in end)
    print('half against coarse: strict gap', [fmt(g) for g in N['half_strict_gap']], '| NANOG share gap', [round(g, 3) for g in N['half_share_gap']],
          '| strict gap at 64 cells', [fmt(g) for g in N['half_strict64_gap']])
if all(half[k] is not None for k in ALL):
    N['half_stage_mean'] = {}
    for item, key, (lo, hi) in (('S11', '64-89', (64, 89)), ('S12', '90-119', (90, 119))):
        per = [stage(half[k], lo, hi) for k in ALL]
        mean = [sum(p[i] for p in per) / len(per) for i in range(3)] if all(per) else None
        N['half_stage_mean'][key] = mean
        O[item] = mean is not None and all(abs(m - t) <= 10. for m, t in zip(mean, SAIZ[key]))
        print(f'half-step stage {key}: model', None if mean is None else [round(v, 1) for v in mean], 'embryo', SAIZ[key], '| per history',
              [[round(v) for v in p] if p else None for p in per])
if all(ok.values()):
    fresh = [new[tag] for tag in NEW]
    water, shape, share = [r['rows'][-1]['water_pl'] for r in fresh], [at_cells(r, 128) for r in fresh], [icm_share(r) for r in fresh]
    O['S14'] = all(335. <= w <= 525. for w in water)
    O['S15'] = all(s is not None and s['cos'] <= -.9 for s in shape)
    O['S16'] = all(s is not None and .35 <= s <= .65 for s in share)
    print('new runs: cavity (pL)', [round(w) for w in water], '| side cos', [fmt(s['cos']) for s in shape], '| ICM-class NANOG share', [fmt(s) for s in share])
O = {k: (None if v is None else bool(v)) for k, v in O.items()}
scored = {k: v for k, v in O.items() if v is not None and P[k] is not None}
brier = sum((P[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
print('outcomes', O)
print('scored', len(scored), 'held', sum((P[k] >= .5) == v for k, v in scored.items()), 'Brier', None if brier is None else round(brier, 4))
summary = OUT / 'summary.json'
if summary.exists():
    S = json.loads(summary.read_text())
    assert S['outcomes'] == O, ('outcomes differ from summary.json', {k: (S['outcomes'][k], O[k]) for k in O if S['outcomes'][k] != O[k]})
    assert (S['brier'] is None and brier is None) or abs(S['brier'] - brier) < 1e-12, 'Brier score differs'
    close = lambda u, v: u is None and v is None or (u is not None and v is not None and all(abs(a - b) < 1e-9 for a, b in zip(u, v)))
    for key in ('quarter_strict_gap', 'quarter_inside_gap', 'quarter_share_gap', 'quarter_stage_gap', 'half_strict_gap', 'half_share_gap', 'half_strict64_gap'):
        if key in N or key in S['stats']:
            assert close(N.get(key), S['stats'].get(key)), (key, N.get(key), S['stats'].get(key))
    for key, mean in N.get('half_stage_mean', {}).items():
        assert close(mean, S['stats']['half_stage_mean'][key]), ('stage mean', key)
    print('agrees with summary.json')
else:
    print('no summary.json to compare with')
