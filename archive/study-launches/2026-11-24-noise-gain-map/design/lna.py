"""Linear-noise intrinsic CV of G and N at the published coexpressing state and at isolated settled states, per Omega (cell + fixed F, noise on G, N, R as in high_both_progenitor)."""
import numpy as np
from scipy.linalg import solve_continuous_lyapunov
from benchmarks.stage_response import high_both_progenitor as H
p, l = H.params(), H.lig(); s = H.homogeneous_point(p, l, 0., np.r_[.96, 1.5, 3., .5, .0585])
def cv(y, F):
    cell = lambda q: H.drift(p, l, q[None, :], F, 0., 1.)[0][0]; J = H.numjac(cell, y)
    pG, dG, pN, dN, pR, dR, _ = [np.ravel(v)[0] for v in H.terms(p, y[None, :], np.array([F])[0], 0., 1.)]
    Dm = np.diag([pG+dG, pN+dN, pR+dR, 0.]); S = solve_continuous_lyapunov(J, -Dm); return np.sqrt(np.diag(S)[:2])/y[:2], S, np.linalg.eigvals(J).real.max()
for nm, y, F in [('coexpressing', s['state'], s['F'])]+[(f'settled {c}', q, H.F_REF) for c, q in zip('ABC', H.single_stable_states(p, H.F_REF, 0.))]:
    (c, S, m) = cv(y, F); print(nm, 'G,N', y[:2].round(3), 'slowest', round(m, 4), {Om: (c/np.sqrt(Om)).round(3).tolist() for Om in (25, 100, 400)})
