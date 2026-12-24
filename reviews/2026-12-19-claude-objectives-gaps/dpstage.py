import json, numpy as np
from pathlib import Path
F = {'1502':'coupled-lead-confirmation-v1/runs/control_fine-1502.json',
     '1503':'coupled-lead-step-convergence-v1/runs/half-1503.json',
     '1504':'coupled-lead-step-convergence-v1/runs/half-1504.json',
     '1505':'coupled-lead-step-convergence-v1/runs/half-1505.json'}
B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
LO, HI, GMIN = 1.82606/4.2252, 7.30424/4.2252, 0.5
print('progenitor (double-positive) share among ICM cells, frozen controls')
print('thresholds: N/Nu in [%.4f, %.4f], G/Gu >= %.2f  (model progenitors())' % (LO, HI, GMIN))
for k, rel in F.items():
    r = json.load(open(B / rel))
    rows = r['rows']
    print('\n--- %s  (%d rows, keys of ng: %s) ---' % (k, len(rows), np.shape(rows[0]['ng'])))
    rec = []
    for w in rows:
        m = np.array([c == 'I' for c in w['cls']])
        if m.sum() == 0:
            continue
        ng = np.asarray(w['ng'])
        if ng.shape[0] == 2:
            ng = ng.T
        N, G = ng[m, 0], ng[m, 1]
        dp = ((N >= LO) & (N <= HI) & (G >= GMIN)).mean()
        rec.append((w['t'], w['n'], int(m.sum()), dp))
    # sample at cell-count bands
    for lo, hi, lbl in ((32, 64, '32-64'), (64, 89, '64-89'), (90, 119, '90-119'), (120, 999, '>=120')):
        s = [d for t, n, ni, d in rec if lo <= n <= hi]
        if s:
            print('  %-8s cells: DP share %.2f - %.2f (mean %.2f, %d rows)' % (lbl, min(s), max(s), float(np.mean(s)), len(s)))
    above = [(t, n) for t, n, ni, d in rec if d >= 0.5]
    a25 = [(t, n) for t, n, ni, d in rec if d >= 0.25]
    if above:
        print('  DP>=0.50 from t %.2f (n %d) to t %.2f (n %d)  -> %.2f units' % (above[0][0], above[0][1], above[-1][0], above[-1][1], above[-1][0]-above[0][0]))
    if a25:
        print('  DP>=0.25 from t %.2f (n %d) to t %.2f (n %d)  -> %.2f units' % (a25[0][0], a25[0][1], a25[-1][0], a25[-1][1], a25[-1][0]-a25[0][0]))
