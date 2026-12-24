"""Independent check of erk-spread-v1.  Written before any outcome was read.

Reads registration.json, this study's run files and the frozen control files directly, and imports nothing from the
study or the model.  With its own code it checks that the control files are the registered ones (sha256), that every
run used the frozen configuration, the half step, its arm's dose and the registered spread at every network step,
which runs are clean, and recomputes: the GATA6-high and NANOG-high shares of ICM-class cells, the 64-89-cell stage
table, the 10% and 90% times of the GATA6-high share, the fate prediction from each cell's early spread value (AUC),
the cavity volume, the inside counts and the inner mass's side, every outcome and the Brier score.  Compares with
summary.json.

Usage: python <this file> [study output directory]   (the argument exists for the dry run)
"""
import hashlib, json, math, sys
from pathlib import Path

BENCH = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else BENCH / 'erk-spread-v1'
REG = json.loads((OUT / 'registration.json').read_text())
P = REG['forecasts']
END, CUT, STEP, SD, TAU = 27., 10., .0625, .17, 3.9
SEEDS = (1501, 1502, 1503, 1504, 1505)
ARMS = {'spread_control': (1., 1.), 'spread_fgf4_half': (.5, 1.), 'spread_gata6_half': (1., .5)}   # (secretion, GATA6 production)
CONTROL = {1501: 'control_fine-1501', 1502: 'control_fine-1502', 1503: 'half-1503', 1504: 'half-1504', 1505: 'half-1505'}
WHERE = {1501: BENCH / 'coupled-lead-confirmation-v1' / 'runs', 1502: BENCH / 'coupled-lead-confirmation-v1' / 'runs',
         1503: BENCH / 'coupled-lead-step-convergence-v1' / 'runs', 1504: BENCH / 'coupled-lead-step-convergence-v1' / 'runs',
         1505: BENCH / 'coupled-lead-step-convergence-v1' / 'runs'}
CONFIG = dict(k=1.5, k_from=9.125, lock=True, enclosed=False, seal=100., relax_n=4, beta=.8, coh=.5, clock=3., clock_z=.4, cav_n=3.,
              part=.05, part_from=32)
NEW = [f'{a}-{k}' for k in SEEDS for a in ('spread_control', 'spread_fgf4_half')] + [f'spread_gata6_half-{k}' for k in SEEDS]
assert REG['jobs'] == NEW and sorted(REG['reference_runs']) == [str(k) for k in SEEDS], 'the registered job lists are not the expected ones'
assert REG['spread'] == dict(sd=SD, time=TAU, floor=.05) and REG['step'] == STEP


def configured(r, seed, dose=None):
    opt = r['job']['opt']
    ok = (all(opt.get(k) == v for k, v in CONFIG.items()) and opt['settings']['commit_time'] == .5
          and [list(w) for w in opt['settings']['signal_treatment']] == [[16., 1e9, 1.15, 0.]] and opt.get('dt') == STEP
          and r['job']['end'] == END and r['job']['seed'] == seed)
    if dose is None:
        return ok and not any(k in opt for k in ('fgf4_dose', 'gata6_dose', 'spread_sd', 'spread_time'))
    return (ok and opt.get('fgf4_dose', 1.) == dose[0] and opt.get('gata6_dose', 1.) == dose[1]
            and opt.get('spread_sd') == SD and opt.get('spread_time') == TAU)


def good(r, dose=None):
    if r is None or r['error'] is not None or r['reached'] is None or r['reached'] < END - 1e-9 or not r['rows']:
        return False
    last, c = r['rows'][-1], r['checks']
    if last['n'] != 128 or any(k not in last for k in ('ctr', 'cav', 'cav_face', 'out_um2')):
        return False
    if c['max_ligand_error'] is None or c['max_ligand_error'] > 1e-9 or c['lens_ledger_pl'] is None:
        return False
    if abs(c['lens_ledger_pl']['residual']) > 1e-2 or r['part_divisions'] != 96 or abs(r['rows'][1]['t'] - r['rows'][0]['t'] - STEP) > 1e-9:
        return False
    if dose is None:
        return True
    d, s = r.get('dose') or {}, r.get('spread') or {}
    return (d.get('fgf4') == dose[0] and d.get('gata6') == dose[1] and d.get('calls', 0) > 0
            and d.get('intervals') == (d['calls'] if dose[1] != 1. else 0)
            and s.get('sd') == SD and s.get('time') == TAU and s.get('calls') == d['calls'] and s.get('applied') == s.get('calls')
            and all(row.get('sp') is not None for row in r['rows']))


def icm_labels(row):
    return [l for l, c in zip(row['labels'], row['cls']) if c == 'I']


def shares(r):
    f = icm_labels(r['rows'][-1])
    n, g = sum(l == 1 for l in f), sum(l == -1 for l in f)
    return dict(icm=len(f), nanog=n, gata6=g, undecided=len(f) - n - g, pre=g / len(f), epi=n / len(f))


def stage(r, lo, hi):
    acc, frames = [0., 0., 0.], 0
    for row in r['rows']:
        if lo <= row['n'] <= hi:
            f = icm_labels(row)
            if f:
                frames += 1
                for i, s in enumerate((1, -1, 0)):
                    acc[i] += 100. * sum(l == s for l in f) / len(f)
    return [a / frames for a in acc] if frames else None


def reach(r, sign, fraction):
    f = icm_labels(r['rows'][-1])
    final = sum(l == sign for l in f)
    if final < 3 or not f:
        return None
    goal = fraction * final / len(f)
    for row in r['rows']:
        if row['n'] >= 32:
            g = icm_labels(row)
            if g and sum(l == sign for l in g) / len(g) >= goal:
                return row['t']
    return None


def settle(r):
    a, b = reach(r, -1, .1), reach(r, -1, .9)
    return None if a is None or b is None else b - a


def early(r):
    """(end label, mean spread value of the cell or its ancestor over 12 <= t < 16) for decided final ICM-class cells."""
    last = r['rows'][-1]
    window = [row for row in r['rows'] if 12. <= row['t'] < 16. and row.get('sp')]
    out = []
    for a, c, l in zip(last['addresses'], last['cls'], last['labels']):
        if c != 'I' or l == 0:
            continue
        vals = []
        for row in window:
            match = [v for b, v in zip(row['addresses'], row['sp']) if a.startswith(b) and v is not None]
            if match:
                vals.append(match[0])
        if vals:
            out.append((l, sum(vals) / len(vals)))
    return out


def auc(pairs):
    pre = [v for l, v in pairs if l == -1]
    epi = [v for l, v in pairs if l == 1]
    if not pre or not epi:
        return None
    return sum(1. if p > q else .5 if p == q else 0. for p in pre for q in epi) / (len(pre) * len(epi))


def shape128(r):
    acc = []
    for row in r['rows']:
        if row['n'] == 128 and all(k in row for k in ('ctr', 'cav', 'out_um2')):
            inside = [v < CUT for v in row['out_um2']]
            k = max(sum(inside), 1)
            mass = [sum(row['ctr'][i][d] for i in range(128) if inside[i]) / k for d in range(3)] if any(inside) else [0., 0., 0.]
            norm = lambda v: math.sqrt(sum(u * u for u in v))
            cos = sum(a * b for a, b in zip(mass, row['cav'])) / max(norm(mass), 1e-9) / max(norm(row['cav']), 1e-9)
            acc.append((row['inner'].count('1'), sum(inside), cos))
    return None if not acc else dict(strict=sum(a[0] for a in acc) / len(acc), inside=sum(a[1] for a in acc) / len(acc),
                                     cos=sum(a[2] for a in acc) / len(acc))


fmt = lambda v: None if v is None else round(v, 3)
mean = lambda v: sum(v) / len(v)
most = lambda flags: sum(bool(f) for f in flags) >= 4

# ----------------------------------------------------------------------------- files
frozen = {}
for k in SEEDS:
    path = WHERE[k] / f'{CONTROL[k]}.json'
    assert hashlib.sha256(path.read_bytes()).hexdigest() == REG['reference_runs'][str(k)], ('control file is not the registered one', k)
    r = json.loads(path.read_text())
    assert configured(r, k), ('control run not at the frozen configuration', k)
    frozen[k] = r if good(r) else None
print('frozen controls: registered hashes, frozen configuration;', sum(v is not None for v in frozen.values()), 'of 5 clean')
new, ok = {}, {}
for tag in NEW:
    arm, seed = tag.rsplit('-', 1)
    path = OUT / 'runs' / f'{tag}.json'
    r = json.loads(path.read_text()) if path.exists() else None
    if r is not None:
        assert configured(r, int(seed), ARMS[arm]), ('run not at the registered configuration, dose and spread', tag)
    ok[tag] = good(r, ARMS[arm])
    new[tag] = r if ok[tag] else None
print('new runs clean:', sum(ok.values()), 'of', len(NEW), '| unclean', sorted(k for k, v in ok.items() if not v))

# ----------------------------------------------------------------------------- outcomes
O, N = dict.fromkeys(P), {}
O['S1'] = all(ok.values())
ctrl = {k: new[f'spread_control-{k}'] for k in SEEDS}
have = lambda d: all(d[k] is not None for k in SEEDS)
for arm, keys in (('spread_fgf4_half', ('S2', 'S3', 'S4', None)), ('spread_gata6_half', ('S6', None, None, 'S7'))):
    het = {k: new[f'{arm}-{k}'] for k in SEEDS}
    if not (have(het) and have(ctrl)):
        print(arm, 'not scoreable: a run or its spread control is missing or unclean')
        continue
    h, c = [shares(het[k]) for k in SEEDS], [shares(ctrl[k]) for k in SEEDS]
    cm = mean([v['pre'] for v in c])
    ratio = mean([v['pre'] for v in h]) / cm if cm > 0. else None
    N[arm] = dict(ratio=ratio, pre=[v['pre'] for v in h], epi=[v['epi'] for v in h])
    kept, band, rise, direction = keys
    O[kept] = most(u['pre'] >= .25 * v['pre'] and u['gata6'] > 0 for u, v in zip(h, c))
    if band:
        O[band] = ratio is not None and .25 <= ratio <= .85
    if rise:
        O[rise] = most(u['epi'] > v['epi'] for u, v in zip(h, c)) and mean([v['epi'] for v in h]) - mean([v['epi'] for v in c]) >= .05
    if direction:
        O[direction] = most(u['pre'] < v['pre'] and u['epi'] > v['epi'] for u, v in zip(h, c))
    print(f'{arm}: N/G/U', [[v['nanog'], v['gata6'], v['undecided']] for v in h], '| spread control', [[v['nanog'], v['gata6'], v['undecided']] for v in c])
    print(f'{arm}: PrE share', [fmt(v['pre']) for v in h], 'spread control', [fmt(v['pre']) for v in c],
          '| kept', [fmt(u['pre'] / v['pre']) if v['pre'] else None for u, v in zip(h, c)], '| ratio of means', fmt(ratio))
    if arm == 'spread_fgf4_half':
        e = [stage(het[k], 32, 63) for k in SEEDS]
        O['S13'] = most(x is not None and x[2] >= 50. for x in e)
        print('spread_fgf4_half: undecided % at 32-63 cells', [fmt(x[2]) if x else None for x in e])
if have(ctrl) and all(v is not None for v in frozen.values()):
    c, f = [shares(ctrl[k]) for k in SEEDS], [shares(frozen[k]) for k in SEEDS]
    O['S5'] = most(abs(u['pre'] - v['pre']) <= .10 for u, v in zip(c, f))
    print('spread control vs frozen control: PrE share', [fmt(v['pre']) for v in c], 'vs', [fmt(v['pre']) for v in f])
    t = [stage(ctrl[k], 64, 89) for k in SEEDS]
    if all(t):
        five = [mean([x[i] for x in t]) for i in range(3)]
        N['stage64'] = five
        O['S8'] = all(abs(a - b) <= 10. for a, b in zip(five, (17., 35., 48.)))
        print('spread control, 64-89 cells N/G/U', [fmt(v) for v in five], '(embryo 17 / 35 / 48)')
    pairs = [(settle(ctrl[k]), settle(frozen[k])) for k in SEEDS]
    O['S9'] = sum(u is not None and v is not None and u - v >= 1. for u, v in pairs) >= 4
    print('GATA6-high 10% to 90% time, spread control vs frozen', pairs)
    pooled = [p for k in SEEDS for p in early(ctrl[k])]
    N['auc'] = auc(pooled)
    O['S10'] = N['auc'] is not None and N['auc'] <= .80
    print('early spread value -> end label, AUC', fmt(N['auc']), '| GATA6-high / NANOG-high cells', sum(l == -1 for l, _ in pooled), sum(l == 1 for l, _ in pooled))
    gaps = [abs(shape128(ctrl[k])['strict'] - shape128(frozen[k])['strict']) for k in SEEDS]
    N['strict_gap'] = gaps
    O['S11'] = sum(g <= 4. for g in gaps) >= 4
    print('strictly inside at 128 cells, spread control vs frozen: gaps', [fmt(g) for g in gaps])
if all(ok.values()):
    fresh = [new[tag] for tag in NEW]
    water, shape = [r['rows'][-1]['water_pl'] for r in fresh], [shape128(r) for r in fresh]
    O['S12'] = all(335. <= w <= 525. for w in water) and all(s is not None and s['cos'] <= -.9 for s in shape)
    print('new runs: cavity (pL)', [round(w) for w in water], '| side cos', [fmt(s['cos']) for s in shape])
O = {k: (None if v is None else bool(v)) for k, v in O.items()}
scored = {k: v for k, v in O.items() if v is not None}
brier = sum((P[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
print('outcomes', O)
print('scored', len(scored), 'held', sum((P[k] >= .5) == v for k, v in scored.items()), 'Brier', None if brier is None else round(brier, 4))
summary = OUT / 'summary.json'
if summary.exists():
    S = json.loads(summary.read_text())
    assert S['outcomes'] == O, ('outcomes differ from summary.json', {k: (S['outcomes'][k], O[k]) for k in O if S['outcomes'][k] != O[k]})
    assert (S['brier'] is None and brier is None) or abs(S['brier'] - brier) < 1e-12, 'Brier score differs'
    close = lambda u, v: len(u) == len(v) and all(abs(a - b) < 1e-9 for a, b in zip(u, v))
    for arm in ('spread_fgf4_half', 'spread_gata6_half'):
        if arm in N or arm in S['stats']:
            assert close(N[arm]['pre'], S['stats'][arm]['pre']) and close(N[arm]['epi'], S['stats'][arm]['epi']), ('shares differ', arm)
    for key in ('auc',):
        if key in N or key in S['stats']:
            assert (N[key] is None and S['stats'][key] is None) or abs(N[key] - S['stats'][key]) < 1e-9, (key, 'differs')
    if 'strict_gap' in N or 'strict_gap' in S['stats']:
        assert close(N['strict_gap'], S['stats']['strict_gap']), 'strict gaps differ'
    print('agrees with summary.json')
else:
    print('no summary.json to compare with')
