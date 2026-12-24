"""Design-stage summary of the high-both pilot (history 999, not in the registered set)."""
import json, math, sys
from pathlib import Path
import numpy as np
from benchmarks.stage_response import high_both_progenitor as H

out = Path(sys.argv[1])
res = json.loads((out/'result.json').read_text())
rows = json.loads((out/'rows.json').read_text())
print('failures', res['failures'])
print('gates', res['gates'])
print('gate values', {k: v for k, v in res['gate_values'].items() if k != 'start'})
rng = np.random.default_rng(1)
for r in sorted(rows, key=lambda r: (not r['noise'], r['task'][0], r['task'][1])):
    arm, tau, h, op = r['task']
    a = np.load(out/r['file'])
    cls, GN = a['cls'][0, :, r['index']], a['GN'][0, :, r['index']]
    counts = lambda c: {H.CODES[k]: int((c == k).sum()) for k in range(5) if (c == k).sum()}
    hit = np.flatnonzero(((cls == 0).sum(1) >= 2) & ((cls == 1).sum(1) >= 2))
    first_lin = np.flatnonzero(((cls == 0) | (cls == 1)).any(1))
    s = f"{arm:6s} tau {tau:5.0f} {'noise' if r['noise'] else 'det  '} units {r['units']}: "
    s += f"first lineage cell t={first_lin[0]+1 if first_lin.size else None}; "
    s += f"2N+2G at t={hit[0]+1 if hit.size else None} HB then {int((cls[hit[0]] == 4).sum()) if hit.size else '-'}; "
    s += f"t_op={r['levels'][0]['t_op']}; end {counts(cls[-1])}; coarse end {counts(np.array(r['levels'][1]['end_cls']))}"
    print(s)
    if arm != 'abrupt':
        u6, u7 = math.ceil(tau*math.log(1/0.6))-1, math.ceil(tau*math.log(1/0.7))-1
        rho = H.spearman_noisy(GN[u7, :, 0].astype(float), GN[u7, :, 1].astype(float), 0.10, 256, rng)
        print(f"        HB fraction at A=0.6: {(cls[u6] == 4).mean():.2f}; rho at A=0.7: {rho:.3f}; "
              f"classes at t=" + ', '.join(f"{t}:{counts(cls[t-1])}" for t in (50, 150, 300, 600, 1000, 1500, 2200) if t <= r['units']))
