"""Part 1 (one cell): is the coexpressing state a stable steady state, and how fast do cells leave it?
Circuits: A frozen (embryo/regulation.py structure), C soft frozen (both mutual-inhibition exponents 2 -> 1),
B Bessonnard 2014 / De Mot 2016 (reviews/2026-12-18-claude-circuit-screen/bess.py, imported unchanged).
Desk work; nothing is imported from the frozen model's runners.  Usage: python3 -I onecell.py"""
import sys, json, numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
sys.path.insert(0, '/home/sji/Documents/Programming/Python/embryogenesis-simulation/reviews/2026-12-18-claude-circuit-screen')
import bess

A, K, TG, TF = 10., .9, .1, .1
M = {'A': 2, 'C': 1}          # the mutual-inhibition exponent

def uniform(m):
    """Self-consistent uniform state: every cell reads its own output (S = N)."""
    f = lambda x: A / (1 + (x * x / (K**2 * (1 + x**m)))**m) - x
    x = brentq(f, 1e-12, A)
    return x, x / (1 + x**m)

def rhs(y, S, m, gd=1.):
    N, G = y
    z = S * G / K**2
    return np.array([A / (1 + z**m) - N, (gd * S / (1 + N**m) - G) / TG])

def jac(y, S, m, gd=1.):
    N, G = y; z = S * G / K**2
    dz = -A * m * z**(m - 1) / (1 + z**m)**2
    return np.array([[-1., dz * S / K**2],
                     [-gd * S * m * N**(m - 1) / (1 + N**m)**2 / TG, -1. / TG]])

print('Part 1.  The coexpressing state and its stability.\n')
print('Normalisation: ng = (N/N_u, G/G_u) against the UNIFORM state, so the coexpressing state is (1, 1).')
for tag in ('A', 'C'):
    m = M[tag]; Nu, Gu = uniform(m)
    print(f"\ncircuit {tag} (exponent {m}): uniform state N_u {Nu:.4f}, G_u {Gu:.4f}")
    print(f"   {'gain x dose':>12s} {'leading eigenvalue':>19s} {'stable?':>8s}  {'escape time from a perturbation of':>36s}")
    print(f"   {'':>12s} {'':>19s} {'':>8s}  {'0.3% (3D model)':>17s} {'17% (measured)':>17s}")
    for gd in (.5, .6, .69, .694, .70, .8, 1., 1.15, 1.3):
        S = gd * Nu                      # a uniform population: every cell reads gain*dose*N_u
        ev = np.linalg.eigvals(jac((Nu, Gu), S, m))
        lam = max(ev.real)
        # escape = time for a relative perturbation eps to grow to 0.5 (half way to an attractor), linear estimate
        esc = (lambda eps: (np.log(.5 / eps) / lam if lam > 1e-9 else float('inf')))
        print(f"   {gd:12.3f} {lam:19.4f} {'no' if lam > 0 else 'yes':>8s}  {esc(.003):17.2f} {esc(.17):17.2f}")

print('\n\nBessonnard / De Mot circuit: steady states at the wild-type input, from the published start state.')
p = bess.P
def b_rhs(y, Fp):
    G, N, FR, E, Fs = y
    h = lambda a, Kk, mm: a**mm / (Kk**mm + a**mm)
    dG = (p['vsg1'] * h(E, p['Kag1'], p['r']) + p['vsg2'] * h(G, p['Kag2'], p['s'])) * (1 - h(N, p['Kig'], p['q'])) - p['kdg'] * G
    dN = (p['vsn1'] * (1 - h(E, p['Kin1'], p['u'])) + p['vsn2'] * h(N, p['Kan'], p['v'])) * (1 - h(G, p['Kin2'], p['w'])) - p['kdn'] * N
    dFR = p['vsfr1'] * (1 - h(N, p['Kifr'], p['x'])) + p['vsfr2'] * h(G, p['Kafr'], p['y']) - p['kdfr'] * FR
    dE = p['va'] * FR * Fp / (p['Kd'] + Fp) * (1 - E) / (p['Ka'] + 1 - E) - p['vi'] * E / (p['Ki'] + E)
    dFs = p['vsf'] * h(N, p['Kaf'], p['z']) - p['kdf'] * Fs + p['vex']
    return np.array([dG, dN, dFR, dE, dFs])
from scipy.optimize import fsolve
starts = [np.array([.1, .1, 2.8, .25, .07]), np.array([2., .1, 2.8, .6, .07]), np.array([.1, 2., 2.8, .1, .5]),
          np.array([.8, .8, 2.8, .3, .3]), np.array([.5, .5, 2., .4, .2])]
Fp = .07
found = []
for s in starts:
    r, info, ok, msg = fsolve(lambda y: b_rhs(y, Fp), s, full_output=True)
    if ok != 1 or np.any(r < -1e-9):
        continue
    if any(np.allclose(r, f[0], atol=1e-4) for f in found):
        continue
    J = np.zeros((5, 5)); e = 1e-6
    for i in range(5):
        d = np.zeros(5); d[i] = e
        J[:, i] = (b_rhs(r + d, Fp) - b_rhs(r - d, Fp)) / (2 * e)
    found.append((r, max(np.linalg.eigvals(J).real)))
print(f"   input Fp = {Fp} (the published start).  {'G':>8s} {'N':>8s} {'ERK':>8s}  {'leading eig':>12s} {'stable':>7s}  class")
for r, lam in found:
    G, N = r[0], r[1]
    cls = 'EPI' if N >= 10 * G else ('PrE' if G >= 10 * N else 'coexpressing')
    print(f"   {'':>18s} {G:8.4f} {N:8.4f} {r[3]:8.4f}  {lam:12.4f} {'yes' if lam < 0 else 'no':>7s}  {cls}")
