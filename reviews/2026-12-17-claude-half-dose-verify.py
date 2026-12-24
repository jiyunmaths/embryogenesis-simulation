"""Independent check of half-dose-v1.  Written before any outcome was read.

Reads registration.json, this study's run files and the reference run files directly, and imports nothing from the
study or the model.  With its own code it checks that the reference files are the registered ones (sha256), that every
run used the frozen configuration, the half step and its arm's dose at every network step, which runs are clean, and
recomputes: the GATA6-high and NANOG-high shares of ICM-class cells, the stage tables, the half times, the cavity
volume, the inside counts and the inner mass's side, every outcome and the Brier score.  Compares with summary.json.

Usage: python <this file> [study output directory]   (the argument exists for the dry run)
"""
import hashlib, json, math, sys
from pathlib import Path

BENCH = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else BENCH / 'half-dose-v1'
REG = json.loads((OUT / 'registration.json').read_text())
P = REG['forecasts']
END, CUT, STEP = 27., 10., .0625
SEEDS = (1501, 1502, 1503, 1504, 1505)
ARMS = {'fgf4_half': (.5, 1.), 'gata6_half': (1., .5)}                      # (secretion dose, GATA6 production dose)
CONTROL = {1501: 'control_fine-1501', 1502: 'control_fine-1502', 1503: 'half-1503', 1504: 'half-1504', 1505: 'half-1505'}
NOISE = {1501: 'quarter-1501', 1502: 'quarter-1502'}
WHERE = {'control_fine': BENCH / 'coupled-lead-confirmation-v1' / 'runs', 'half': BENCH / 'coupled-lead-step-convergence-v1' / 'runs',
         'quarter': BENCH / 'coupled-lead-step-convergence-v1' / 'runs'}
REF_STEP = {'control_fine': .0625, 'half': .0625, 'quarter': .03125}
CONFIG = dict(k=1.5, k_from=9.125, lock=True, enclosed=False, seal=100., relax_n=4, beta=.8, coh=.5, clock=3., clock_z=.4, cav_n=3.,
              part=.05, part_from=32)
NEW = [f'{a}-{k}' for k in SEEDS for a in ARMS]
OLD = sorted(list(CONTROL.values()) + list(NOISE.values()))
assert REG['jobs'] == NEW and sorted(REG['reference_runs']) == OLD, 'the registered job lists are not the expected ones'
assert REG['arms'] == {'fgf4_half': {'fgf4_dose': .5}, 'gata6_half': {'gata6_dose': .5}} and REG['step'] == STEP


def configured(r, seed, step, dose=None):
    opt = r['job']['opt']
    ok = (all(opt.get(k) == v for k, v in CONFIG.items()) and opt['settings']['commit_time'] == .5
          and [list(w) for w in opt['settings']['signal_treatment']] == [[16., 1e9, 1.15, 0.]] and opt.get('dt') == step
          and r['job']['end'] == END and r['job']['seed'] == seed)
    if dose is None:
        return ok and 'fgf4_dose' not in opt and 'gata6_dose' not in opt
    return ok and opt.get('fgf4_dose', 1.) == dose[0] and opt.get('gata6_dose', 1.) == dose[1]


def good(r, step, dose=None):
    if r is None or r['error'] is not None or r['reached'] is None or r['reached'] < END - 1e-9 or not r['rows']:
        return False
    last, c = r['rows'][-1], r['checks']
    if last['n'] != 128 or any(k not in last for k in ('ctr', 'cav', 'cav_face', 'out_um2')):
        return False
    if c['max_ligand_error'] is None or c['max_ligand_error'] > 1e-9 or c['lens_ledger_pl'] is None:
        return False
    if abs(c['lens_ledger_pl']['residual']) > 1e-2 or r['part_divisions'] != 96:
        return False
    if abs(r['rows'][1]['t'] - r['rows'][0]['t'] - step) > 1e-9:
        return False
    if dose is None:
        return True
    d = r.get('dose') or {}
    return (d.get('fgf4') == dose[0] and d.get('gata6') == dose[1] and d.get('calls', 0) > 0
            and d.get('intervals') == (d['calls'] if dose[1] != 1. else 0))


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


def half_time(r, sign):
    f = icm_labels(r['rows'][-1])
    final = sum(l == sign for l in f)
    if final < 3 or not f:
        return None
    goal = .5 * final / len(f)
    for row in r['rows']:
        if row['n'] >= 32:
            g = icm_labels(row)
            if g and sum(l == sign for l in g) / len(g) >= goal:
                return row['t']
    return None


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
    return None if not acc else dict(strict=sum(a[0] for a in acc) / len(acc), inside=sum(a[1] for a in acc) / len(acc), cos=sum(a[2] for a in acc) / len(acc))


fmt = lambda v: None if v is None else round(v, 3)
mean = lambda v: sum(v) / len(v)

# ----------------------------------------------------------------------------- files
ref = {}
for tag in OLD:
    arm, seed = tag.rsplit('-', 1)
    path = WHERE[arm] / f'{tag}.json'
    assert hashlib.sha256(path.read_bytes()).hexdigest() == REG['reference_runs'][tag], ('reference file is not the registered one', tag)
    r = json.loads(path.read_text())
    assert configured(r, int(seed), REF_STEP[arm]), ('reference run not at the registered configuration', tag)
    ref[tag] = r if good(r, REF_STEP[arm]) else None
print('reference files: registered hashes, frozen configuration;', sum(v is not None for v in ref.values()), 'of', len(ref), 'clean')
new, ok = {}, {}
for tag in NEW:
    arm, seed = tag.rsplit('-', 1)
    path = OUT / 'runs' / f'{tag}.json'
    r = json.loads(path.read_text()) if path.exists() else None
    if r is not None:
        assert configured(r, int(seed), STEP, ARMS[arm]), ('run not at the registered configuration and dose', tag)
    ok[tag] = good(r, STEP, ARMS[arm])
    new[tag] = r if ok[tag] else None
print('new runs clean:', sum(ok.values()), 'of', len(NEW), '| unclean', sorted(k for k, v in ok.items() if not v))

# ----------------------------------------------------------------------------- outcomes
O, N = dict.fromkeys(P), {}
O['H1'] = all(ok.values())
control = {k: ref[CONTROL[k]] for k in SEEDS}
most = lambda flags: sum(bool(f) for f in flags) >= 4
for k, tag in NOISE.items():
    if ref[tag] is not None and control[k] is not None:
        a, b = shares(ref[tag]), shares(control[k])
        print(f'noise reference {k}: quarter vs half step, PrE share gap {abs(a["pre"] - b["pre"]):.3f}, EPI share gap {abs(a["epi"] - b["epi"]):.3f}')
for arm, L in (('fgf4_half', 'F'), ('gata6_half', 'G')):
    het = {k: new[f'{arm}-{k}'] for k in SEEDS}
    if any(v is None for v in het.values()) or any(v is None for v in control.values()):
        print(arm, 'not scoreable: a run or its control is missing or unclean')
        continue
    h, c = [shares(het[k]) for k in SEEDS], [shares(control[k]) for k in SEEDS]
    ratio = mean([v['pre'] for v in h]) / mean([v['pre'] for v in c]) if mean([v['pre'] for v in c]) > 0. else None
    N[arm] = dict(ratio=ratio, pre=[v['pre'] for v in h], epi=[v['epi'] for v in h])
    O[L + '1'] = most(u['pre'] < v['pre'] for u, v in zip(h, c)) and mean([v['pre'] for v in c]) - mean([v['pre'] for v in h]) >= .05
    O[L + '2'] = most(u['pre'] >= .25 * v['pre'] and u['gata6'] > 0 for u, v in zip(h, c))
    O[L + '3'] = ratio is not None and .25 <= ratio <= .85
    O[L + '4'] = most(u['epi'] > v['epi'] for u, v in zip(h, c)) and mean([v['epi'] for v in h]) - mean([v['epi'] for v in c]) >= .05
    print(f'{arm}: N/G/U counts', [[v['nanog'], v['gata6'], v['undecided']] for v in h], '| control', [[v['nanog'], v['gata6'], v['undecided']] for v in c])
    print(f'{arm}: PrE share', [fmt(v['pre']) for v in h], 'control', [fmt(v['pre']) for v in c], '| ratio of means', fmt(ratio),
          '| EPI share', [fmt(v['epi']) for v in h], 'control', [fmt(v['epi']) for v in c])
    for key, (lo, hi) in (('32-63', (32, 63)), ('64-89', (64, 89)), ('90-119', (90, 119)), ('120+', (120, 999))):
        print(f'{arm}: stage {key} N/G/U', [[round(x) for x in stage(het[k], lo, hi)] if stage(het[k], lo, hi) else None for k in SEEDS],
              '| control', [[round(x) for x in stage(control[k], lo, hi)] if stage(control[k], lo, hi) else None for k in SEEDS])
    if arm == 'fgf4_half':
        O['F5'] = all(abs(u['icm'] - v['icm']) <= 4 for u, v in zip(h, c))
        early = [stage(het[k], 32, 63) for k in SEEDS]
        O['F6'] = most(e is not None and e[2] >= 80. for e in early)
        print('fgf4_half: ICM-class cells', [v['icm'] for v in h], 'control', [v['icm'] for v in c])
    else:
        late, late_c = [stage(het[k], 90, 119) for k in SEEDS], [stage(control[k], 90, 119) for k in SEEDS]
        if all(late) and all(late_c):
            N['late_gap'] = mean([e[2] for e in late]) - mean([e[2] for e in late_c])
            O['G5'] = N['late_gap'] >= 5.
        tp, tc = [half_time(het[k], -1) for k in SEEDS], [half_time(control[k], -1) for k in SEEDS]
        pairs = [(u, v) for u, v in zip(tp, tc) if u is not None and v is not None]
        if len(pairs) >= 4:
            O['G6'] = sum(u - v >= .5 for u, v in pairs) >= 4
        print('gata6_half: PrE half time', tp, 'control', tc, '| undecided gap at 90-119 cells', fmt(N.get('late_gap')))
    print(f'{arm}: EPI half time', [half_time(het[k], 1) for k in SEEDS], 'control', [half_time(control[k], 1) for k in SEEDS])
if all(ok.values()):
    fresh = [new[tag] for tag in NEW]
    water, shape = [r['rows'][-1]['water_pl'] for r in fresh], [shape128(r) for r in fresh]
    O['C1'] = all(335. <= w <= 525. for w in water)
    O['C2'] = all(s is not None and 23. <= s['inside'] <= 46. for s in shape)
    O['C3'] = all(s is not None and s['cos'] <= -.9 for s in shape)
    print('new runs: cavity (pL)', [round(w) for w in water], '| inside', [fmt(s['inside']) for s in shape], '| side cos', [fmt(s['cos']) for s in shape])
    if all(v is not None for v in control.values()):
        base = {k: shape128(control[k]) for k in SEEDS}
        gap = {arm: [abs(shape128(new[f'{arm}-{k}'])['strict'] - base[k]['strict']) for k in SEEDS] for arm in ARMS}
        N['strict_gap'] = gap
        O['C4'] = all(sum(g <= 4. for g in gap[arm]) >= 4 for arm in ARMS)
        print('strictly inside at 128 cells, gap to control:', {a: [fmt(g) for g in v] for a, v in gap.items()}, '| control', [fmt(base[k]['strict']) for k in SEEDS])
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
    close = lambda u, v: all(abs(a - b) < 1e-9 for a, b in zip(u, v)) and len(u) == len(v)
    for arm in ARMS:
        if arm in N or arm in S['stats']:
            assert close(N[arm]['pre'], S['stats'][arm]['pre']) and close(N[arm]['epi'], S['stats'][arm]['epi']), ('shares differ', arm)
            assert (N[arm]['ratio'] is None and S['stats'][arm]['ratio'] is None) or abs(N[arm]['ratio'] - S['stats'][arm]['ratio']) < 1e-9, ('ratio differs', arm)
    if 'strict_gap' in N or 'strict_gap' in S['stats']:
        assert all(close(N['strict_gap'][a], S['stats']['strict_gap'][a]) for a in ARMS), 'strict gaps differ'
    print('agrees with summary.json')
else:
    print('no summary.json to compare with')
