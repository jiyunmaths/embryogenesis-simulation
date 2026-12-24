"""Design-stage scan: single-cell stable states of the published circuit vs fixed F,
with mutual-repression thresholds Kig and Kin2 scaled by lam (weaker repression)."""
import sys, numpy as np
from scipy.optimize import fsolve
from embryo.tristable import TristableCircuit
from benchmarks.stage_response import progenitor_repair as P

base = P.params()
def states(p, F):
    c = TristableCircuit(p, F)
    ub = c.upper_bounds
    found = []
    rng = np.random.default_rng(0)
    starts = [np.r_[g, n, 0, 0] for g in np.linspace(0, ub[0], 7) for n in np.linspace(0, ub[1], 7)]
    for s in starts:
        s = s.copy(); s[2] = (p['vsfr2']*s[0]/(p['Kafr']+s[0]) + p['vsfr1']*(1-s[1]/(p['Kifr']+s[1])))/p['kdfr']
        s[3] = 0.5
        x, info, ier, _ = fsolve(c.rhs, s, fprime=c.jacobian, full_output=True, xtol=1e-13)
        if ier != 1 or np.max(np.abs(c.rhs(x))) > 1e-10 or (x < -1e-9).any() or x[3] > 1+1e-9: continue
        ev = np.linalg.eigvals(c.jacobian(x))
        if ev.real.max() >= 0: continue
        if not any(np.max(np.abs(x - y)) < 1e-6 for y in found): found.append(x)
    return found, ub

def classify(x, ub):
    g, n = x[0]/ub[0], x[1]/ub[1]
    if n >= .8 and g <= .1: return 'N'
    if g >= .8 and n <= .1: return 'G'
    if g >= .25 and n >= .25: return 'C'
    return 'O'

for arg in sys.argv[1:]:
    lam = arg; p = dict(base)
    for kv in arg.split(','):
        k, v = kv.split('='); p[k] = base[k]*float(v)
    Fs = np.round(np.arange(0.030, 0.140, 0.0005), 5)
    rec = {}
    for F in Fs:
        st, ub = states(p, F)
        for x in st:
            rec.setdefault(classify(x, ub), []).append((F, x))
    print(f'lam {lam}: ub G {ub[0]:.3f} N {ub[1]:.3f}')
    for k in 'NGCO':
        if k not in rec: print(f'  {k}: none'); continue
        F = [f for f, _ in rec[k]]
        print(f'  {k}: F {min(F):.4f}-{max(F):.4f} (n={len(F)})')
    if 'C' in rec:
        Fc = [f for f, _ in rec['C']]; mid = Fc[len(Fc)//2]
        xc = [x for f, x in rec['C'] if f == mid][0]
        xn = [x for f, x in rec.get('N', []) if f == mid]; xg = [x for f, x in rec.get('G', []) if f == mid]
        s = f'  C at F={mid:.4f}: G {xc[0]:.3f} N {xc[1]:.3f}'
        if xn and xg:
            s += f' | N band N {xn[0][1]:.3f} G {xn[0][0]:.4f} | G band G {xg[0][0]:.3f} N {xg[0][1]:.4f}'
            s += f' | ratios N_C/N_N {xc[1]/xn[0][1]:.2f} G_C/G_G {xc[0]/xg[0][0]:.2f}'
        print(s)
        rN=[];rG=[]
        for f, x in rec['C']:
            xn=[y for ff,y in rec.get('N',[]) if ff==f]; xg=[y for ff,y in rec.get('G',[]) if ff==f]
            if xn and xg: rN.append(x[1]/xn[0][1]); rG.append(x[0]/xg[0][0])
        if rN: print(f'  across C window with both lineages: N_C/N_N {min(rN):.2f}-{max(rN):.2f}, G_C/G_G {min(rG):.2f}-{max(rG):.2f}')
