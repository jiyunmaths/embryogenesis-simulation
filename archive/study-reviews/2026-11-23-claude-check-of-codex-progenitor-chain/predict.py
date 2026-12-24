import json, gzip, collections, numpy as np
from scipy.optimize import fsolve
import branches as b
from benchmarks.stage_response import high_both_progenitor as H
p, B = b.p, b.B
def track(S0, y0, direction, want):
    """Follow a stable branch from S0 in small steps until it disappears; return last S where it exists."""
    S, y, h = S0, np.array(y0, float), .0002
    while h > 1e-9:
        z, _, ok, _ = fsolve(b.f, y, args=(S+direction*h,), full_output=True, xtol=1e-13)
        J = H.numjac(lambda v: b.f(v, S+direction*h), z)
        if ok == 1 and np.abs(b.f(z, S+direction*h)).max() < 1e-10 and np.linalg.eigvals(J).real.max() < 0 and np.abs(z-y).max() < .08 and z.min() > -1e-9:
            S += direction*h; y = z
        else: h /= 2
        if not 0 < S < .2: break
    return S, y
get = lambda S, c: [y for y in b.stable(S) if b.cls(y) == c][0]
C0, G0, N0 = get(.030, 'C'), get(.030, 'G'), get(.030, 'N')
C_lo, C_hi = track(.030, C0, -1, 'C')[0], track(.030, C0, 1, 'C')[0]
G_lo = track(.030, G0, -1, 'G')[0]; N_hi = track(.030, N0, 1, 'N')[0]
# marker cutoff on the G branch (N/B = 0.1)
lo, hi, y = G_lo+1e-6, .030, G0
for _ in range(45):
    m = (lo+hi)/2; ys = [z for z in b.stable(m, 5) if z[0]/B[0] > .6 and z[1]/B[1] < .2]
    if ys and ys[0][1]/B[1] > .1: lo = m
    else: hi = m
G_cut = hi
print('C branch %.6f-%.6f  G fold %.6f  G marker cutoff %.6f  N fold %.6f' % (C_lo, C_hi, G_lo, G_cut, N_hi))
S = lambda g, F: g*F/(F+p['Kd'])
def predict(start, s):
    if start in 'G': return 'N' if s < G_lo else 'O' if s < G_cut else 'G'
    if start == 'O': return 'N' if s < G_lo else 'O' if s < G_cut else 'G'     # O is the G branch below the cutoff
    if start == 'C': return 'N' if s < C_lo else 'G' if s > C_hi else 'C'
    return 'N' if s < N_hi else 'G'
A = 'archive/study-reviews/2026-11-23-'
tab = {}
def score(name, start, s, obs, margin):
    t = tab.setdefault(name, [0, 0, [], collections.Counter()]); t[0] += 1
    if predict(start, s) == obs: t[1] += 1
    else: t[2].append((start, round(s, 5), obs, predict(start, s)))
for c in json.load(open(A+'progenitor-ligand-retention/cells.json')):
    for d, cs in c['doses'].items():
        for v in cs.values(): score('retention', v['initial'], S(c['gain'], v['ligand']), v['endpoint'], 0)
for nm in ('progenitor-ligand-withdrawal', 'progenitor-ligand-restoration'):
    for c in json.load(open(A+nm+'/cells.json')):
        for k, v in c['cases'].items(): score(nm, v['initial'], S(c['gain'], v['ligand']), v['endpoint'], 0)
for k, t in tab.items(): print(k, f'{t[1]}/{t[0]} endpoints predicted', t[2][:4])
