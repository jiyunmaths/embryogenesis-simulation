"""POST HOC audit of erk-spread-v1 (not registered scoring).  Reads the saved run files only; imports nothing from
the study or the model.  Answers three things the assessment left open:
  A. was the measured spread actually realised in what cells read?
  B. the fate-prediction AUC (registered item S10, which the verifier left unscored because an arm was unclean);
  C. is the zero settling time a real effect or a degenerate metric?
Definitions for B and C are copied from the pinned verifier (reviews/2026-12-18-claude-erk-spread-verify.py).
Usage: python3 -I audit.py"""
import json, math, statistics as st
from pathlib import Path

D = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/erk-spread-v1/runs')
FROZEN = {'1502': Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/coupled-lead-confirmation-v1/runs/control_fine-1502.json'),
          '1503': Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/coupled-lead-step-convergence-v1/runs/half-1503.json'),
          '1504': Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/coupled-lead-step-convergence-v1/runs/half-1504.json'),
          '1505': Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/coupled-lead-step-convergence-v1/runs/half-1505.json')}
KS = ['1502', '1503', '1504', '1505']
FLOOR = .05
load = lambda p: json.loads(Path(p).read_text())

print('A. Realised spread.  The model multiplies each cell\'s read gain by max(1 + sp, %.2f).' % FLOOR)
print('   SD of (1 + sp) across cells = the realised relative spread; registered SD 0.17, embryo ERK spread 17%.')
print(f"   {'history':9s} {'cells':>6s} {'t=10':>8s} {'t=14':>8s} {'t=18':>8s} {'t=22':>8s} {'t=26':>8s}  {'floor hits':>10s}")
for k in KS:
    r = load(D / f'spread_control-{k}.json')
    out, hits, tot = [], 0, 0
    for target in (10., 14., 18., 22., 26.):
        row = min((w for w in r['rows'] if w.get('sp')), key=lambda w: abs(w['t'] - target))
        v = [1. + x for x in row['sp'] if x is not None]
        out.append(st.pstdev(v) if len(v) > 1 else float('nan'))
    for w in r['rows']:
        for x in (w.get('sp') or []):
            if x is not None:
                tot += 1; hits += (1. + x) < FLOOR
    print(f"   {k:9s} {r['rows'][-1]['n']:6d} " + ' '.join(f'{x:8.3f}' for x in out) + f"  {hits}/{tot}")

print('\nB. Fate prediction from the early spread value (verifier definition: mean sp of the cell or its ancestor')
print('   over 12 <= t < 16, against its end label; AUC = P(a PrE cell\'s value > an EPI cell\'s)).')
def early(r):
    last = r['rows'][-1]
    window = [w for w in r['rows'] if 12. <= w['t'] < 16. and w.get('sp')]
    out = []
    for a, c, l in zip(last['addresses'], last['cls'], last['labels']):
        if c != 'I' or l == 0:
            continue
        vals = []
        for w in window:
            m = [v for b, v in zip(w['addresses'], w['sp']) if a.startswith(b) and v is not None]
            if m:
                vals.append(m[0])
        if vals:
            out.append((l, sum(vals) / len(vals)))
    return out
def auc(pairs):
    pre = [v for l, v in pairs if l == -1]; epi = [v for l, v in pairs if l == 1]
    if not pre or not epi:
        return None
    return sum(1. if p > q else .5 if p == q else 0. for p in pre for q in epi) / (len(pre) * len(epi))
pooled = []
for k in KS:
    p = early(load(D / f'spread_control-{k}.json')); pooled += p
    a = auc(p)
    print(f"   {k}: AUC {a if a is None else round(a, 3)}  (PrE {sum(l == -1 for l, _ in p)}, EPI {sum(l == 1 for l, _ in p)} cells)")
a = auc(pooled)
print(f"   pooled four histories: AUC {round(a, 3)}  (PrE {sum(l == -1 for l, _ in pooled)}, EPI {sum(l == 1 for l, _ in pooled)})")
print('   registered item S10 was "AUC <= 0.80" (forecast 0.30); embryo ERK->fate AUC 0.57-0.76 (Simon 2020).')
print('   S10 would be', 'TRUE' if a <= .80 else 'FALSE', 'on these four histories (not scored: the fifth control failed).')

print('\nC. Settling time.  Verifier: time from 10% to 90% of the FINAL GATA6-high share, over rows from 32 cells.')
def share(w):
    n = [l for c, l in zip(w['cls'], w['labels']) if c == 'I']
    return (sum(l == -1 for l in n) / len(n)) if n else None
for k in KS:
    for tag, r in (('spread', load(D / f'spread_control-{k}.json')), ('frozen', load(FROZEN[k]))):
        rows = [w for w in r['rows'] if w['n'] >= 32]
        tr = [(w['t'], share(w), w['n']) for w in rows]
        tr = [(t, s, n) for t, s, n in tr if s is not None]
        fin = tr[-1][1]
        first = tr[0]
        t10 = next((t for t, s, _ in tr if s >= .1 * fin), None)
        t90 = next((t for t, s, _ in tr if s >= .9 * fin), None)
        print(f"   {k} {tag:7s} first row t={first[0]:6.3f} n={first[2]:3d} share {first[1]:.3f} | final {fin:.3f} |"
              f" t10 {t10} t90 {t90} | settle {None if None in (t10, t90) else round(t90 - t10, 3)}")

print('\nD. What the trajectory actually does (the verifier\'s settle metric assumes a rising share).')
print('   Share = GATA6-high / ICM-class.  "stable from" = last time the share leaves a +-0.05 band around its final value.')
print('   "late switches" = ICM-class cells at the end whose label differs from their own label at the 64-cell stage.')
def traj(r):
    out = []
    for w in r['rows']:
        if w['n'] < 32:
            continue
        idx = [i for i, c in enumerate(w['cls']) if c == 'I']
        if not idx:
            continue
        lab = [w['labels'][i] for i in idx]
        out.append((w['t'], w['n'], sum(l == -1 for l in lab) / len(lab), sum(l == 0 for l in lab) / len(lab)))
    return out
def switches(r):
    at64 = next((w for w in r['rows'] if w['n'] >= 64), None)
    last = r['rows'][-1]
    if at64 is None:
        return None
    was = dict(zip(at64['addresses'], at64['labels']))
    n = ch = res = 0
    for a, c, l in zip(last['addresses'], last['cls'], last['labels']):
        if c != 'I':
            continue
        m = [v for b, v in was.items() if a.startswith(b)]
        if not m:
            continue
        n += 1
        if m[0] == 0 and l != 0:
            res += 1
        elif m[0] != 0 and l != 0 and m[0] != l:
            ch += 1
    return n, ch, res, at64['t'], at64['n']
for k in KS:
    for tag, r in (('spread', load(D / f'spread_control-{k}.json')), ('frozen', load(FROZEN[k]))):
        tr = traj(r); fin = tr[-1][2]
        stable = next((t for i, (t, _, s, _) in enumerate(tr) if all(abs(x[2] - fin) <= .05 for x in tr[i:])), None)
        peak = max(tr, key=lambda x: x[2])
        n, ch, res, t64, n64 = switches(r)
        print(f"   {k} {tag:7s} start {tr[0][2]:.2f} peak {peak[2]:.2f}@t{peak[0]:.1f} final {fin:.2f} | stable from t={stable}"
              f" | undecided at 64 cells {next((u for t, nn, s, u in tr if nn >= 64), float('nan')):.2f}"
              f" | from t={t64:.2f} (n={n64}): {ch}/{n} switched label, {res}/{n} resolved from undecided")

print('\nE. Is the progenitor state kept?  ng rows hold (N/xm, G/g*); an embryo double-positive progenitor is both')
print('   near 1.  Eight ICM-class cells of history 1502 at two times:')
for tag, p in (('frozen', FROZEN['1502']), ('spread', D / 'spread_control-1502.json')):
    r = load(p)
    for target in (12.8, 16.5):
        w = min(r['rows'], key=lambda w: abs(w['t'] - target))
        idx = [i for i, c in enumerate(w['cls']) if c == 'I'][:8]
        cells = ' '.join(f"[{w['labels'][i]:+d} N{w['ng'][i][0]:.2f} G{w['ng'][i][1]:.2f}]" for i in idx)
        print(f"   {tag:7s} t={w['t']:5.2f} n={w['n']:3d}  {cells}")
