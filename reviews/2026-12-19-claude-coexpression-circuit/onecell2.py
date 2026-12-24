"""Part 1b (corrected): the same question with the signal treated SELF-CONSISTENTLY (S = gain*dose*F, F -> N),
which is the form the project's 0.694 cliff was computed in, plus a scan of the Bessonnard input.
onecell.py (output onecell-external-output.txt) held S external and fixed; that is a different question and gives
a different boundary (about 0.55).  Both are kept.  Usage: python3 -I onecell2.py"""
import sys, numpy as np
from scipy.optimize import brentq, fsolve
sys.path.insert(0, '/home/sji/Documents/Programming/Python/embryogenesis-simulation/reviews/2026-12-18-claude-circuit-screen')
import bess

A, K, TG, TF = 10., .9, .1, .1
M = {'A': 2, 'C': 1}

def fixed_point(m, gd):
    """N = a/(1+z^m), z = gd*N*G/K^2, G = gd*N/(1+N^m), F = N."""
    def f(N):
        G = gd * N / (1 + N**m); z = gd * N * G / K**2
        return A / (1 + z**m) - N
    return brentq(f, 1e-12, A)

def jac3(m, gd, N):
    G = gd * N / (1 + N**m); F = N; S = gd * F; z = S * G / K**2
    dAdz = -A * m * z**(m - 1) / (1 + z**m)**2
    # d/dN, d/dG, d/dF of each equation
    return np.array([
        [-1., dAdz * S / K**2, dAdz * G * gd / K**2],
        [-gd * F * m * N**(m - 1) / (1 + N**m)**2 / TG, -1. / TG, gd / (1 + N**m) / TG],
        [1. / TF, 0., -1. / TF]])

print('Part 1b.  Self-consistent single cell (S = gain*dose*F).  Coexpressing state = the uniform fixed point.\n')
for tag in ('A', 'C'):
    m = M[tag]
    lo, hi = .3, 2.
    g = lambda gd: max(np.linalg.eigvals(jac3(m, gd, fixed_point(m, gd))).real)
    try:
        crit = brentq(g, lo, hi)
    except ValueError:
        crit = None
    print(f"circuit {tag} (exponent {m}): the coexpressing fixed point loses stability at gain x dose ="
          f" {crit if crit is None else round(crit, 4)}")
    print(f"   {'gain x dose':>12s} {'N*':>8s} {'G*':>8s} {'leading eig':>12s} {'stable':>7s}"
          f" {'escape from 0.3%':>17s} {'escape from 17%':>16s}")
    for gd in (.5, .6, .69, .694, .7, .8, 1., 1.15, 1.3):
        N = fixed_point(m, gd); G = gd * N / (1 + N**m)
        lam = max(np.linalg.eigvals(jac3(m, gd, N)).real)
        e = (lambda eps: np.log(.5 / eps) / lam if lam > 1e-9 else float('inf'))
        print(f"   {gd:12.3f} {N:8.4f} {G:8.4f} {lam:12.4f} {'yes' if lam < 0 else 'no':>7s}"
              f" {e(.003):17.2f} {e(.17):16.2f}")
    print()

print('Bessonnard / De Mot: all steady states against the Fgf4 input Fp, with stability.')
p = bess.P
def b_rhs(y, Fp):
    G, N, FR, E, Fs = y
    h = lambda a, Kk, mm: a**mm / (Kk**mm + a**mm)
    return np.array([
        (p['vsg1'] * h(E, p['Kag1'], p['r']) + p['vsg2'] * h(G, p['Kag2'], p['s'])) * (1 - h(N, p['Kig'], p['q'])) - p['kdg'] * G,
        (p['vsn1'] * (1 - h(E, p['Kin1'], p['u'])) + p['vsn2'] * h(N, p['Kan'], p['v'])) * (1 - h(G, p['Kin2'], p['w'])) - p['kdn'] * N,
        p['vsfr1'] * (1 - h(N, p['Kifr'], p['x'])) + p['vsfr2'] * h(G, p['Kafr'], p['y']) - p['kdfr'] * FR,
        p['va'] * FR * Fp / (p['Kd'] + Fp) * (1 - E) / (p['Ka'] + 1 - E) - p['vi'] * E / (p['Ki'] + E),
        p['vsf'] * h(N, p['Kaf'], p['z']) - p['kdf'] * Fs + p['vex']])
def states(Fp):
    out = []
    rng = np.random.default_rng(0)
    seeds = [np.array([.1, .1, 2.8, .25, .07]), np.array([2., .05, 2.8, .6, .07]), np.array([.05, 2., 2.8, .06, .5]),
             np.array([.8, .8, 2.8, .3, .3]), np.array([.47, 1.6, 2.2, .2, .4]), np.array([1., 1., 2.5, .35, .25])]
    seeds += [np.r_[rng.uniform(0, 2.5, 2), rng.uniform(0, 6), rng.uniform(0, 1), rng.uniform(0, 1)] for _ in range(60)]
    for s in seeds:
        r, info, ok, msg = fsolve(lambda y: b_rhs(y, Fp), s, full_output=True)
        if ok != 1 or np.any(r < -1e-7) or np.max(np.abs(b_rhs(r, Fp))) > 1e-8:
            continue
        if any(np.allclose(r, f[0], atol=1e-4) for f in out):
            continue
        J = np.zeros((5, 5)); e = 1e-6
        for i in range(5):
            d = np.zeros(5); d[i] = e
            J[:, i] = (b_rhs(r + d, Fp) - b_rhs(r - d, Fp)) / (2 * e)
        out.append((r, max(np.linalg.eigvals(J).real)))
    return out
print(f"   {'Fp':>7s}  {'G':>8s} {'N':>8s} {'leading eig':>12s} {'stable':>7s}  class")
for Fp in (.02, .05, .07, .1, .15, .2, .3, .5, 1., 2.):
    for r, lam in sorted(states(Fp), key=lambda x: x[0][1]):
        G, N = r[0], r[1]
        cls = 'EPI' if N >= 10 * G else ('PrE' if G >= 10 * N else 'COEXPRESSING')
        print(f"   {Fp:7.2f}  {G:8.4f} {N:8.4f} {lam:12.4f} {'yes' if lam < 0 else 'no':>7s}  {cls}")
