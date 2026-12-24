"""Independent check of coupled-lead-confirmation-v1.  Written before any outcome was read.

Reads the run files and registration.json directly and imports nothing from the study or the model.  Recomputes, with
its own code: which runs are clean; the stage table of ICM-class fates; the end balance; agreement with the 32-cell
ancestor against shuffled labels (same generator rule as the protocol); the block effects and their error against the
embryo effects stored at registration; inside-cell counts, the inner mass's side, the cavity volume and the two layers;
the block's effect on shape; the repeat and fine-step gaps; every outcome and the Brier score.  Checks from the saved
job records that every run used the registered configuration.  Compares with summary.json.

Usage: python <this file> [study output directory]   (the argument exists for the dry run on archived exploratory runs)
"""
import json, math, sys
from pathlib import Path

import numpy as np

OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/coupled-lead-confirmation-v1')
REG = json.loads((OUT / 'registration.json').read_text())
P, OBS, SEEDS, SUBSET = REG['forecasts'], REG['observed'], REG['seeds'], REG['subset']
END, CUT = 27., 10.
LATE, EARLY = ('032514_R4', '051514_R3'), ('041114_R5', '072814_R3P')
START = {'032514_R4': 19., '051514_R3': 18.25, '041114_R5': 10., '072814_R3P': 12.125}
SAIZ = {'64-89': (17.0, 35.0, 47.9), '90-119': (37.9, 50.3, 11.8), '120-999': (48.1, 47.3, 4.6)}
CONFIG = dict(k=1.5, k_from=9.125, lock=True, enclosed=False, seal=100., relax_n=4, beta=.8, coh=.5, clock=3., clock_z=.4, cav_n=3.,
              part=.05, part_from=32)
EXPECTED = ([f'control-{k}' for k in SEEDS] + [f'block_{l}-{k}' for l in LATE for k in SEEDS] + [f'block_{l}-{k}' for l in EARLY for k in SUBSET]
            + [f'{a}-{k}' for a in ('control_repeat', 'control_fine') for k in SUBSET])


def load(tag):
    p = OUT / 'runs' / f'{tag}.json'
    return json.loads(p.read_text()) if p.exists() else None


def configured(tag, r):
    """The saved job record carries the registered options, windows and time step."""
    opt, arm = r['job']['opt'], tag.rsplit('-', 1)[0]
    block = START[arm[6:]] if arm.startswith('block_') else None
    want = [[16., 1e9, 1.15, 0.]] if block is None else [[16., block, 1.15, 0.], [block, 1e9, 0., 0.]]
    return (all(opt.get(k) == v for k, v in CONFIG.items()) and opt['settings']['commit_time'] == .5
            and [list(w) for w in opt['settings']['signal_treatment']] == want and opt.get('dt') == (.0625 if arm == 'control_fine' else None)
            and r['job']['end'] == END and r['job']['seed'] == int(tag.rsplit('-', 1)[1]))


def good(r):
    if r is None or r['error'] is not None or r['reached'] is None or r['reached'] < END - 1e-9 or not r['rows']:
        return False
    last, c = r['rows'][-1], r['checks']
    if last['n'] != 128 or any(k not in last for k in ('ctr', 'cav', 'cav_face', 'out_um2')):
        return False
    if c['max_ligand_error'] is None or c['max_ligand_error'] > 1e-9 or c['lens_ledger_pl'] is None:
        return False
    return abs(c['lens_ledger_pl']['residual']) <= 1e-2 and r['part_divisions'] == 96


def fates(row):
    """Labels of the ICM-class cells of one saved step."""
    return [l for l, c in zip(row['labels'], row['cls']) if c == 'I']


def stage(r, lo, hi):
    acc, frames = [0., 0., 0.], 0
    for row in r['rows']:
        if lo <= row['n'] <= hi:
            f = fates(row)
            if f:
                frames += 1
                for i, s in enumerate((1, -1, 0)):
                    acc[i] += 100. * sum(l == s for l in f) / len(f)
    return [a / frames for a in acc] if frames else None


def ancestor(row):
    cells = [(a[:5], l) for a, l, c in zip(row['addresses'], row['labels'], row['cls']) if c == 'I' and l != 0]
    if len(cells) < 4:
        return None
    clones = sorted({a for a, _ in cells})
    index = [[i for i, (a, _) in enumerate(cells) if a == c] for c in clones]
    def share(labels):
        total = 0
        for members in index:
            plus = sum(labels[i] == 1 for i in members)
            total += max(plus, len(members) - plus)
        return total / len(labels)
    labels = np.array([l for _, l in cells])
    rng = np.random.default_rng(20261215)
    shuffled = [share(rng.permutation(labels)) for _ in range(2000)]
    return float(share(labels)), float(np.percentile(shuffled, 95))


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


runs = {tag: load(tag) for tag in EXPECTED}
ok = {tag: good(r) for tag, r in runs.items()}
wrong = [tag for tag, r in runs.items() if r is not None and not configured(tag, r)]
assert not wrong, ('a run did not use the registered configuration', wrong)
extra = sorted(p.stem for p in (OUT / 'runs').glob('*.json') if p.stem not in EXPECTED)
assert not extra, ('unregistered run files', extra)
got = lambda arm, seeds: all(ok[f'{arm}-{k}'] for k in seeds)
four = lambda flags: sum(1 for f in flags if f) >= 4
O = dict.fromkeys(P)
O['K1'] = all(ok.values())
print('clean runs', sum(ok.values()), 'of', len(ok), '| unclean:', sorted(t for t, v in ok.items() if not v))
N = {}
if got('control', SEEDS):
    C = [runs[f'control-{k}'] for k in SEEDS]
    early = [stage(r, 32, 63) for r in C]
    O['K2'] = four(e is not None and e[2] >= 80. for e in early)
    N['stage_mean'] = {}
    for item, key, (lo, hi) in (('K3', '64-89', (64, 89)), ('K4', '90-119', (90, 119)), ('K5', '120-999', (120, 999))):
        per = [stage(r, lo, hi) for r in C]
        mean = [sum(p[i] for p in per) / len(per) for i in range(3)] if all(per) else None
        N['stage_mean'][key] = mean
        O[item] = mean is not None and all(abs(m - t) <= 10. for m, t in zip(mean, SAIZ[key]))
        print(f'stage {key}: model', None if mean is None else [round(v, 1) for v in mean], 'embryo', SAIZ[key], '| per history',
              [[round(v) for v in p] if p else None for p in per])
    print('stage 32-63 undecided per history', [round(e[2], 1) if e else None for e in early])
    share = []
    for r in C:
        f = fates(r['rows'][-1])
        share.append(sum(l == 1 for l in f) / len(f) if f else None)
    N['icm_nanog_share'] = share
    O['K6'] = four(s is not None and .35 <= s <= .65 for s in share)
    clones = [ancestor(r['rows'][-1]) for r in C]
    O['K7'] = four(c is not None and c[0] <= c[1] + .02 for c in clones)
    print('ICM-class NANOG share at end', [round(s, 3) for s in share], '| ancestor agreement / shuffled 95th', [None if c is None else (round(c[0], 3), round(c[1], 3)) for c in clones])
    s64, s128, end = [at_cells(r, 64) for r in C], [at_cells(r, 128) for r in C], [layers(r['rows'][-1]) for r in C]
    O['K13'] = four(s is not None and s['strict'] >= 18. for s in s64)
    O['K14'] = four(s is not None and 23. <= s['inside'] <= 46. for s in s128)
    O['K15'] = four(s is not None and s['strict'] >= 20. for s in s128)
    O['K16'] = four(s is not None and s['cos'] <= -.9 for s in s128)
    water = [r['rows'][-1]['water_pl'] for r in C]
    O['K17'] = all(335. <= w <= 525. for w in water)
    O['K18'] = four(e['deep'][0] >= 4 and e['deep'][1] + e['deep'][2] > 0 and e['deep'][1] >= .8 * (e['deep'][1] + e['deep'][2]) for e in end)
    O['K19'] = four(e['lining'][1] + e['lining'][2] > 0 and e['lining'][2] >= .7 * (e['lining'][1] + e['lining'][2]) for e in end)
    print('strict inside at 64 cells', [None if s is None else round(s['strict'], 1) for s in s64], '| at 128 cells', [None if s is None else round(s['strict'], 1) for s in s128])
    print('inside (<10 um2) at 128 cells', [None if s is None else round(s['inside'], 1) for s in s128], '| side cos', [None if s is None else round(s['cos'], 2) for s in s128])
    print('cavity at end (pL)', [round(w) for w in water], '| deep n/N/G', [e['deep'] for e in end], '| lining n/N/G', [e['lining'] for e in end])
effect = {}
for litter, seeds in [(l, SEEDS) for l in LATE] + [(l, SUBSET) for l in EARLY]:
    if got('control', seeds) and got('block_' + litter, seeds):
        c = [nanog_all(runs[f'control-{k}']) for k in seeds]
        t = [nanog_all(runs[f'block_{litter}-{k}']) for k in seeds]
        effect[litter] = (sum(t) / len(t) - sum(c) / len(c), t)
        print(f'block {litter}: control {sum(c)/len(c):.3f} treated {sum(t)/len(t):.3f} effect {effect[litter][0]:+.3f} embryo {OBS[litter]:+.3f} | per history',
              [round(v - u, 3) for u, v in zip(c, t)])
if all(l in effect for l in LATE):
    O['K8'] = all(abs(effect[l][0] - OBS[l]) <= .07 for l in LATE)
    O['K9'] = effect['051514_R3'][0] > effect['032514_R4'][0]
if all(l in effect for l in EARLY):
    O['K10'] = all(v >= .98 for l in EARLY for v in effect[l][1])
if len(effect) == 4:
    N['effect_mae'] = 100. * sum(abs(effect[l][0] - OBS[l]) for l in effect) / 4
    O['K11'], O['K12'] = N['effect_mae'] <= 10., N['effect_mae'] <= 13.8
    print('effect error over four litters (points)', round(N['effect_mae'], 2), '| baselines: exposure hours 13.8, frozen reference 7.2')
if got('control', SEEDS) and got('block_051514_R3', SEEDS):
    pairs = [(runs[f'control-{k}'], runs[f'block_051514_R3-{k}']) for k in SEEDS]
    a = [(at_cells(c, 128), at_cells(b, 128)) for c, b in pairs]
    if all(u is not None and v is not None for u, v in a):
        N['block_inside_change'] = [v['strict'] - u['strict'] for u, v in a]
        O['K20'] = sum(N['block_inside_change']) / len(a) <= -4.
    lin = [(layers(c['rows'][-1])['lining'][1], layers(b['rows'][-1])['lining'][1]) for c, b in pairs]
    O['K21'] = four(v > u for u, v in lin)
    print('block from 18.25: change in strict inside at 128 cells', [round(v, 1) for v in N.get('block_inside_change', [])], '| lining NANOG control, block', lin)
for item, arm, limit, key in (('K22', 'control_repeat', .03, 'repeat_gap'), ('K23', 'control_fine', .05, 'fine_gap')):
    if got('control', SUBSET) and got(arm, SUBSET):
        N[key] = [abs(nanog_all(runs[f'control-{k}']) - nanog_all(runs[f'{arm}-{k}'])) for k in SUBSET]
        O[item] = all(g <= limit for g in N[key])
        print(arm, 'gap in NANOG share', [round(g, 3) for g in N[key]])
if got('control', SUBSET) and got('control_fine', SUBSET):
    a = [(at_cells(runs[f'control-{k}'], 128), at_cells(runs[f'control_fine-{k}'], 128)) for k in SUBSET]
    if all(u is not None and v is not None for u, v in a):
        N['fine_inside_gap'] = [abs(u['strict'] - v['strict']) for u, v in a]
        O['K24'] = all(g <= 8. for g in N['fine_inside_gap'])
        print('fine step gap in strict inside at 128 cells', [round(g, 1) for g in N['fine_inside_gap']])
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
    close = lambda u, v: u is None and v is None or all(abs(a - b) < 1e-9 for a, b in zip(u, v))
    for key in ('icm_nanog_share', 'block_inside_change', 'repeat_gap', 'fine_gap', 'fine_inside_gap'):
        if key in N or key in S['stats']:
            assert close(N.get(key), S['stats'].get(key)), (key, N.get(key), S['stats'].get(key))
    for key, mean in N.get('stage_mean', {}).items():
        assert close(mean, S['stats']['stage_mean'][key]), ('stage mean', key)
    if 'effect_mae' in N:
        assert abs(N['effect_mae'] - S['stats']['effect_mae']) < 1e-9, 'effect error differs'
    for litter, (value, _) in effect.items():
        assert abs(value - S['stats']['effects'][litter]['effect']) < 1e-12, ('effect', litter)
    print('agrees with summary.json')
else:
    print('no summary.json to compare with')
