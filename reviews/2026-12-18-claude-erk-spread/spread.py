"""Cell-to-cell spread of ERK reporter (C:N) among inner cells, Simon et al. 2020 data."""
import sys, json; sys.path.insert(0, sys.argv[2])
from load import load
import numpy as np
from collections import defaultdict
D = sys.argv[1]
L = load(f'{D}/Lineage_12hr.csv'); M = load(f'{D}/PD03.csv')
cv = lambda v: float(np.std(v, ddof=1)/np.mean(v))
out = {}

def tracks(rows, cond=lambda r: True):
    t = defaultdict(list)
    for r in rows:
        if r['TE.ICM'] == 'ICM' and cond(r): t[(r['Embryo.Id'], r['UniqueID'])].append((r['TimeM'], r['Value']))
    return {k: sorted(v) for k, v in t.items()}

# 1. 2-h movies (5-min frames): control vs MEK inhibitor, spread of each cell's 2-h mean across ICM cells, per embryo
print('== 2-h movies, ICM cells: spread across cells of each cell\'s mean C:N (per embryo)')
for trt in ('Control', '1uM PD03'):
    T = tracks(M, lambda r, trt=trt: r['Treatment'] == trt)
    emb = defaultdict(list); within = []
    for (e, u), v in T.items():
        x = np.array([b for a, b in v])
        if len(x) >= 12: emb[e].append(x.mean()); within.append(cv(x))
    per = {e: (len(m), round(float(np.mean(m)), 3), round(cv(m), 3)) for e, m in emb.items()}
    print(f'  {trt:9s}: per embryo (cells, mean, CV across cells) {per}')
    print(f'             median within-cell CV over 2 h {np.median(within):.3f}')
    out[f'2h-{trt}'] = dict(per=per, within=float(np.median(within)))

# 2. 12-h movies: spread across ICM cells at the start, by stage (first 2 h mean of parent tracks)
print('\n== 12-h movies, ICM cells, first 2 h of each parent track (pre-division)')
for st in ('<32', '32_64'):
    T = tracks(L, lambda r, st=st: r['Stage'] == st and r['Mitosis'] == 'Parent')
    emb = defaultdict(list)
    for (e, u), v in T.items():
        x = np.array([b for a, b in v if a <= 120])
        if len(x) >= 6: emb[e].append(x.mean())
    per = {e: (len(m), round(float(np.mean(m)), 3), round(cv(m), 3)) for e, m in emb.items() if len(m) >= 4}
    print(f'  stage {st:6s}: {per}')
    out[f'12h-early-{st}'] = per

# 3. persistence: correlation of a cell's deviation from its embryo's mean across lags
print('\n== persistence: correlation between a cell\'s deviation at time t and t+lag (12-h movies, ICM, stage 32-64)')
T = tracks(L, lambda r: r['Stage'] in ('32_64', '<32') and r['Mitosis'] == 'Parent')
frame = defaultdict(dict)
for (e, u), v in T.items():
    for a, b in v: frame[(e, a)][u] = b
dev = defaultdict(dict)
for (e, a), cells in frame.items():
    if len(cells) >= 4:
        m = np.mean(list(cells.values()))
        for u, b in cells.items(): dev[u][a] = b/m - 1
pers = {}
for lag in (15, 30, 60, 120, 240, 360):
    xs, ys = [], []
    for u, d in dev.items():
        for a, b in d.items():
            if a + lag in d: xs.append(b); ys.append(d[a + lag])
    r = float(np.corrcoef(xs, ys)[0, 1]) if len(xs) > 20 else float('nan'); pers[lag] = (r, len(xs))
    print(f'  lag {lag:3d} min: r = {r:.2f}  (pairs {len(xs)})')
out['persistence'] = pers

# 4. does early ERK relate to final lineage? first-2-h mean of parent track vs end identity of that cell (EPI vs PrE)
print('\n== early ERK vs final identity (12-h movies, ICM parent tracks starting before 64 cells; deviation from embryo mean)')
emb = defaultdict(list)
T = tracks(L, lambda r: r['Mitosis'] == 'Parent' and r['Stage'] in ('<32', '32_64'))
ident = {}
for r in L: ident[r['UniqueID']] = r['Identity']
for (e, u), v in T.items():
    x = np.array([b for a, b in v if a <= 120])
    if len(x) >= 6: emb[e].append((u, x.mean()))
pts = []
for e, cells in emb.items():
    if len(cells) < 4: continue
    m = np.mean([b for u, b in cells])
    for u, b in cells:
        # identity of the cell or of its daughters
        ids = {ident.get(u)} | {ident.get(k) for k in ident if k.startswith(u) and k != u}
        lab = 'PrE' if 'PrE' in ids and 'EPI' not in ids else 'EPI' if 'EPI' in ids and 'PrE' not in ids else None
        if lab: pts.append((lab, b/m - 1))
pre = np.array([d for l, d in pts if l == 'PrE']); epi = np.array([d for l, d in pts if l == 'EPI'])
auc = float(np.mean([[1. if p > q else .5 if p == q else 0. for q in epi] for p in pre])) if len(pre) and len(epi) else float('nan')
print(f'  PrE cells {len(pre)}: mean deviation {100*pre.mean():+.1f}% | EPI cells {len(epi)}: {100*epi.mean():+.1f}% | AUC {auc:.2f}')
out['predict'] = dict(pre=len(pre), epi=len(epi), pre_mean=float(pre.mean()) if len(pre) else None, epi_mean=float(epi.mean()) if len(epi) else None, auc=auc)
json.dump(out, open(sys.argv[3], 'w'), indent=1, default=str)
