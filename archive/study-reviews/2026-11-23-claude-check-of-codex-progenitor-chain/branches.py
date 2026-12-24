"""Independent single-cell branch map against effective input S = gain*F/(F+Kd): stable states by dense multistart."""
import numpy as np
from scipy.optimize import fsolve
from benchmarks.stage_response import high_both_progenitor as H
p = H.params(); B = H.published_bounds(p); Kd = p['Kd']
def f(y, S):
    from embryo.noise_formation import cell_terms
    G, N, R, E = y
    pG, dG, pN, dN, pR, dR, _ = cell_terms(p, G, N, R, E, 0.06)
    return np.array([pG-dG, pN-dN, pR-dR, p['va']*R*S*(1-E)/(p['Ka']+1-E)-p['vin']*E/(p['Ki']+E)])
def stable(S, seeds=9):
    out = []
    for g in np.linspace(0, B[0], seeds):
        for n in np.linspace(0, B[1], seeds):
            for e in (.05, .3, .7, .95):
                y, _, ok, _ = fsolve(f, [g, n, 3., e], args=(S,), full_output=True, xtol=1e-13)
                if ok != 1 or np.abs(f(y, S)).max() > 1e-10 or (y < -1e-9).any() or y[3] > 1: continue
                J = H.numjac(lambda z: f(z, S), y)
                if np.linalg.eigvals(J).real.max() < 0 and not any(np.abs(y-z).max() < 1e-5 for z in out): out.append(y)
    return out
def cls(y):
    g, n = y[0]/B[0], y[1]/B[1]
    return 'N' if n >= .8 and g <= .1 else 'G' if g >= .8 and n <= .1 else 'C' if g >= .25 and n >= .25 else 'O'
def branch(S):
    return sorted([(cls(y), round(y[0]/B[0], 4), round(y[1]/B[1], 4)) for y in stable(S)])
if __name__ == '__main__':
    for S in (0, .015, .02, .022, .024, .0255, .0265, .0269, .027, .0272, .0275, .028, .0285, .029, .0295, .030, .031, .032, .0325, .033, .035, .04, .05):
        print(S, branch(S), 'F at gain 1:', round(S*Kd/(1-S), 5))
