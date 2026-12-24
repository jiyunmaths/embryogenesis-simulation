"""Part 1c (the correct decomposition).  The uniform state is stable against UNIFORM perturbations at every dose
(onecell2.py); what matters is the DIFFERENTIAL mode, in which cells diverge from one another.  For a coupling
kernel with eigenvalue mu, the Jacobian's signal column is multiplied by mu: the uniform mode is mu = 1, the
symmetry-breaking mode is mu = 0 under global coupling (one cell's output does not change what it reads).
This is the mode the project's 0.694 cliff belongs to.  Usage: python3 -I onecell3.py"""
import numpy as np
from scipy.optimize import brentq

A, K, TG, TF = 10., .9, .1, .1
M = {'A': 2, 'C': 1}
fixed_point = lambda m, gd: brentq(lambda N: A / (1 + (gd * N * (gd * N / (1 + N**m)) / K**2)**m) - N, 1e-12, A)

def jac(m, gd, N, mu):
    G = gd * N / (1 + N**m); S = gd * N; z = S * G / K**2
    dAdz = -A * m * z**(m - 1) / (1 + z**m)**2
    return np.array([[-1., dAdz * S / K**2, mu * dAdz * G * gd / K**2],
                     [-gd * N * m * N**(m - 1) / (1 + N**m)**2 / TG, -1. / TG, mu * gd / (1 + N**m) / TG],
                     [1. / TF, 0., -1. / TF]])
lead = lambda m, gd, mu: max(np.linalg.eigvals(jac(m, gd, fixed_point(m, gd), mu)).real)

print('Part 1c.  Stability of the coexpressing (uniform) state, by mode.\n')
print('The embryo keeps a double-positive stage from 32 to about 120 cells: roughly two divisions, about 24 h,')
print('about 15 model units (1 unit = 1.6 h).\n')
for tag in ('A', 'C'):
    m = M[tag]
    crit = None
    try:
        crit = brentq(lambda gd: lead(m, gd, 0.), .2, 3.)
    except ValueError:
        pass
    print(f"circuit {tag} (exponent {m}): symmetry-breaking mode loses stability at gain x dose ="
          f" {None if crit is None else round(crit, 4)}   [project cliff: 0.694]")
    print(f"   {'gain x dose':>12s} {'uniform mode':>13s} {'differential':>13s} {'time to grow 0.003 -> 0.5':>26s}"
          f" {'0.17 -> 0.5':>13s}")
    for gd in (.5, .694, .8, 1., 1.15, 1.3):
        lu, ld = lead(m, gd, 1.), lead(m, gd, 0.)
        e = lambda eps: (np.log(.5 / eps) / ld if ld > 1e-9 else float('inf'))
        print(f"   {gd:12.3f} {lu:13.4f} {ld:13.4f} {e(.003):26.2f} {e(.17):13.2f}")
    print()
print('Bessonnard / De Mot (onecell2-output.txt): the coexpressing steady state exists only near Fp = 0.07 and is')
print('UNSTABLE there (leading eigenvalue +0.631).  Its EPI and PrE states have eigenvalue -0.077, a time constant')
print('of 13 units, so that circuit is slow everywhere.  Neither circuit has a stable coexpressing attractor.')
