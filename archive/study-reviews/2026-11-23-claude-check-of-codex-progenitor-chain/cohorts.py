"""Independent re-integration of the fresh and snapshot cohorts from saved adapted states (own assembly of the published
equations, numpy + LSODA), own classifier, own dwell computation, own reduced circuit inputs none. Claude, post hoc."""
import json, sys
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.integrate import solve_ivp
from benchmarks.stage_response import high_both_progenitor as H
from embryo.noise_formation import cell_terms, ligand_production
from benchmarks.stage_response.progenitor_repair import ligand as LIG
p, l = H.params(), LIG(); B = H.published_bounds(p); LO, HI = .027952, .032078
BASE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
def rhs(t, y, g):
    G, N, R, E = y[:-1].reshape(-1, 4).T; F = y[-1]
    pG, dG, pN, dN, pR, dR, _ = cell_terms(p, G, N, R, E, F)
    dE = g*p['va']*R*F/(F+p['Kd'])*(1-E)/(p['Ka']+1-E)-p['vin']*E/(p['Ki']+E)
    return np.r_[np.column_stack([pG-dG, pN-dN, pR-dR, dE]).ravel(), ligand_production(l, N).mean()-l['kdf']*F]
def cls(G, N):
    g, n = G/B[0], N/B[1]
    return np.where((n >= .8) & (g <= .1), 'N', np.where((g >= .8) & (n <= .1), 'G', np.where((g >= .25) & (n >= .25), 'C', 'O')))
def dwell(t, s):                       # dense piecewise-linear, 0.01 unit
    tt = np.arange(0, t[-1], .01); b = np.interp(tt, t, s) < LO
    e = np.flatnonzero(np.diff(np.r_[0, b.astype(int), 0])); return max((e[1::2]-e[::2]), default=0)*.01
def one(a):
    study, h = a
    d = BASE/f'progenitor-{study}-v1'/(f'h{h:02}' if study == 'fresh-forecast' else f'h{h}')
    z = np.load(d/('preparation.npz' if study == 'fresh-forecast' else 'truth_start.npz'))
    gain = z['gains'] if study == 'fresh-forecast' else z['gain']; ad = z['adapted']
    # own adaptation from the stochastic endpoint
    s0 = z['start']; r = solve_ivp(rhs, (0, 600), s0[:-2], args=(gain,), method='LSODA', rtol=1e-11, atol=1e-13, max_step=10)
    y0 = r.y[:, -1]; x = y0[:-1].reshape(-1, 4); lab = cls(x[:, 0], x[:, 1]); out = []
    for op in ('sham', 'G', 'N'):
        idx = np.arange(16) if op == 'sham' else np.setdiff1d(np.arange(16), np.flatnonzero(lab == op)[:2])
        if op != 'sham' and (lab == op).sum() < 2: continue
        T = np.arange(0, 2601, 5.)
        r = solve_ivp(rhs, (0, 2600), np.r_[x[idx].ravel(), y0[-1]], args=(gain[idx],), t_eval=T, method='LSODA', rtol=1e-11, atol=1e-13, max_step=10)
        e = r.y[:-1, -1].reshape(-1, 4); end = cls(e[:, 0], e[:, 1]); F = r.y[-1]
        for j, i in enumerate(idx):
            if lab[i] != 'C': continue
            s = gain[i]*F/(2+F)
            out.append(dict(h=h, op=op, cell=int(i), obs=str(end[j]), dw=float(dwell(T, s)), ever=bool(s.min() < LO),
                            depth=float(1-s.min()/LO), area=float(np.trapezoid(np.maximum(LO-s, 0), T)), final='N' if s[-1] < LO else 'G' if s[-1] > HI else 'C', S0=float(s[0]), gain=float(gain[i]),
                            F=[float(v) for v in F[:61]]))
    return out, float(abs(y0-ad[:-2]).max()), lab.tolist()
if __name__ == '__main__':
    with ProcessPoolExecutor(6) as ex:
        for st, ids in (('fresh-forecast', range(36)), ('snapshot-forecast', range(36, 72))):
            R = list(ex.map(one, [(st, h) for h in ids])); rows = [r for q in R for r in q[0]]
            json.dump(rows, open(Path(sys.argv[1])/f'{st}.json', 'w'))
            print(st, 'max adapt diff', max(q[1] for q in R), 'tags', sum(v.count('C') for _, _, v in R))
            for op in ('sham', 'G', 'N'):
                g = [r for r in rows if r['op'] == op]; print(op, len(g), {c: sum(r['obs'] == c for r in g) for c in 'NGCO'}, 'final ok', sum(r['final'] == r['obs'] for r in g))
            g = [r for r in rows if r['op'] == 'N']; pos = [r for r in g if r['obs'] == 'N']; neg = [r for r in g if r['obs'] != 'N']
            for nm, f in (('ever', lambda r: r['ever']), ('dw16', lambda r: r['dw'] >= 16), ('dw20', lambda r: r['dw'] >= 20), ('dw24', lambda r: r['dw'] >= 24), ('final', lambda r: r['final'] == 'N')):
                print('  ', nm, 'TP', sum(map(f, pos)), 'FP', sum(map(f, neg)), 'FN', len(pos)-sum(map(f, pos)))
            print('   pos dwell min', min(r['dw'] for r in pos), 'neg dwell max', max(r['dw'] for r in neg), 'pos hist', len({r['h'] for r in pos}))
            print('   area: pos min', min(r['area'] for r in pos), 'neg max', max(r['area'] for r in neg))
            k = {}
            for r in rows: k.setdefault((r['h'], r['cell']), {})[r['op']] = r['obs']
            print('   dual', sum(v.get('N') == 'N' and v.get('G') == 'G' and v['sham'] == 'C' for v in k.values()))
