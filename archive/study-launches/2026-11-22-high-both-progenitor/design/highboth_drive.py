"""Design-stage: published circuit plus an ERK-independent shared drive vA*A added to both
GATA6 and NANOG production, either inside the mutual-repression factor ('in') or outside ('out').
Reports stable states at A = 1 versus the published lineage states at the same F."""
import importlib.util, sys, numpy as np
from scipy.optimize import fsolve
spec = importlib.util.spec_from_file_location('s', '/tmp/claude-1000/-home-sji-Documents-Programming-Python-embryogenesis-simulation/b4ec7005-2b84-40f1-89ce-766c01e83c49/scratchpad/highboth_scan.py')
argv = sys.argv; sys.argv = ['x']; S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S); sys.argv = argv
from embryo.tristable import TristableCircuit
base = S.base

class Driven(TristableCircuit):
    def __init__(self, p, F, vA, where):
        super().__init__(p, F); self.vA, self.where = vA, where
    def rhs(self, y, signal=None):
        f = super().rhs(y, signal); G, N = y[0], y[1]; p = self.parameters
        rg = 1 - S.np.asarray(G*0+ N**p['q']/(p['Kig']**p['q']+N**p['q']))
        rn = 1 - G**p['w']/(p['Kin2']**p['w']+G**p['w'])
        if self.where == 'in': f[0] += self.vA*rg; f[1] += self.vA*rn
        else: f[0] += self.vA; f[1] += self.vA
        return f
    def jacobian(self, y, signal=None):
        J = super().jacobian(y, signal); G, N = y[0], y[1]; p = self.parameters
        if self.where == 'in':
            from embryo.tristable import _hill_derivative as hd
            J[0, 1] -= self.vA*hd(N, p['Kig'], p['q']); J[1, 0] -= self.vA*hd(G, p['Kin2'], p['w'])
        return J

def states(c):
    ub = c.upper_bounds*3; found = []
    for g in np.linspace(0, ub[0], 9):
        for n in np.linspace(0, ub[1], 9):
            for e in (0.1, 0.5, 0.9):
                s = np.r_[g, n, 3., e]
                x, _, ier, _ = fsolve(c.rhs, s, fprime=c.jacobian, full_output=True, xtol=1e-13)
                if ier != 1 or np.max(np.abs(c.rhs(x))) > 1e-10 or (x < -1e-9).any() or x[3] > 1: continue
                if np.linalg.eigvals(c.jacobian(x)).real.max() >= 0: continue
                if not any(np.max(np.abs(x-y)) < 1e-6 for y in found): found.append(x)
    return found
ref = {}
for F in (0.060, 0.0625, 0.065):
    st, ub = S.states(base, F); d = {S.classify(x, ub): x for x in st}
    ref[F] = (d['N'][1], d['G'][0])
for where in ():
    for vA in (0.5, 1.0, 1.5, 2.0):
        row = []
        for F in ref:
            st = states(Driven(base, F, vA, where))
            row.append(f"F{F}: " + ' / '.join(f"({x[1]/ref[F][0]:.2f},{x[0]/ref[F][1]:.2f})" for x in sorted(st, key=lambda z: z[0])))
        print(where, vA, ' | '.join(row))

print('release scan, unrepressed drive, effective vA*A')
for F in (0.060, 0.0625, 0.065):
    out = []
    for a in (0.8, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.05):
        st = states(Driven(base, F, a, 'out'))
        cls = []
        for x in sorted(st, key=lambda z: z[0]):
            rN, rG = x[1]/ref[F][0], x[0]/ref[F][1]
            cls.append('HB' if min(rN, rG) >= .8 else 'N' if rN >= .8 and rG < .2 else 'G' if rG >= .8 and rN < .2 else 'C' if min(rN, rG) >= .25 else 'O')
        out.append(f"{a}:{'+'.join(cls)}")
    print(F, ' '.join(out))
