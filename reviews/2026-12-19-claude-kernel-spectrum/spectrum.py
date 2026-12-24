"""Spectrum of the model's effective ligand reception kernel, from the captured networks.

    tau * cap .* dC/dt = Route @ (sec .* N) - [diag(bulk_decay .* cap) + diag(R' uptake) + L^2 Lap] C
    S = gain .* (Sense @ C) + offset

so at the quasi-steady state of the extracellular field

    K = diag(gain) * Sense * A^-1 * Route * diag(secretion),
    A = diag(bulk_decay .* capacities) + diag(receptor' uptake) + length_squared * Laplacian

K maps per-cell N to per-cell read signal, which is what `w` does in RegulatoryNetwork, so its
Perron root is the model's effective gain*dose and mu_k = lambda_k / lambda_Perron.

`fixed_point`, `jac_mode`, `growth` and `cliff` are copied verbatim from
reviews/2026-12-19-claude-nanog-gata6-rates/predict.py so the cliff numbers are identical.
"""
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
ALPHA, K_H = 10., .9
GAIN_FROZEN, TAU_G, TAU_F = 1.15, .1, .1
FACTOR, SLOW_LAMBDA = .4822, .589   # gene_rate_scale and the escape rate it gives (rates study, section 5)


def fixed_point(gd):
    f = lambda x: ALPHA / (1 + (gd*gd*x*x/(K_H*K_H*(1+x*x)))**2) - x
    x = brentq(f, 1e-12, ALPHA)
    return x, gd*x/(1+x*x), x


def jac_mode(gd, mu, tau_g, tau_f):
    N, G, F = fixed_point(gd)
    S = gd*N
    z = S*G/K_H**2
    slope = -2*ALPHA*z/(1+z*z)**2/K_H**2
    return np.array([
        [-1.,                      slope*S,      slope*G*gd*mu],
        [-2*S*N/(1+N*N)**2/tau_g,  -1/tau_g,     gd*mu/((1+N*N)*tau_g)],
        [1/tau_f,                  0.,           -1/tau_f],
    ])


def growth(gd, mu, tau_g=TAU_G, tau_f=TAU_F):
    return float(np.linalg.eigvals(jac_mode(gd, mu, tau_g, tau_f)).real.max())


def cliff(mu):
    try:
        return brentq(lambda gd: growth(gd, mu), .3, 1.5)
    except ValueError:
        return None


def kernel(d):
    """K, A and the pieces, from one captured network."""
    cap, lap = d['capacities'], d['laplacian']
    R = d['receptor']                                        # n x m
    loss = d['bulk_decay']*cap + R.T @ d['uptake']
    A = np.diag(loss) + float(d['length_squared'])*lap
    sense = d['sense'] if 'sense' in d.files else R
    route = d['route'] if 'route' in d.files else R.T        # m x n
    gain = np.atleast_1d(d['gain'])
    Ainv_route = np.linalg.solve(A, route)
    Kmat = gain.reshape(-1, 1) * (sense @ Ainv_route) * d['secretion'][None, :]   # size-1 gain broadcasts
    return Kmat, A, loss, sense, route


def report(path):
    d = np.load(path)
    n, t = int(d['n']), float(d['t'])
    Kmat, A, loss, sense, route = kernel(d)
    print(f"\n=== n = {n} cells, t = {t:.3f}, {str(d['kind'])}, m = {int(d['m'])} sites ===")
    print(f"  routing is sense-transpose: {np.allclose(route, sense.T, atol=1e-12)}"
          f"   (sense identity: {np.allclose(sense, np.eye(sense.shape[0]), atol=1e-12)})")
    print(f"  gain {np.atleast_1d(d['gain']).ravel()[:3]}  gene_rate_scale {float(d['gene_rate_scale']):.4f}")

    ev = np.linalg.eigvals(Kmat)
    imag = float(np.abs(ev.imag).max())
    ev = np.sort(ev.real)[::-1]
    per = ev[0]
    mu = ev/per
    print(f"  Perron root {per:.4f}  (the model's effective gain*dose)   max |imag| {imag:.2e}")
    print(f"  mu: uniform {mu[0]:+.4f} | differential {mu[1]:+.4f} (largest) ... {mu[-1]:+.4f} (smallest)")
    print(f"      median differential {float(np.median(mu[1:])):+.4f}   any negative: {bool((mu < -1e-9).any())}"
          f"   count below 0.05: {int((mu[1:] < .05).sum())} of {len(mu)-1}")
    print(f"      quartiles of the differential modes: "
          + ', '.join(f'{q:+.4f}' for q in np.percentile(mu[1:], [0, 25, 50, 75, 100])))

    # symmetrised check: K is similar to diag(sec)^1/2 A^-1 diag(sec)^1/2 when route = sense'
    if np.allclose(route, sense.T, atol=1e-12):
        s = np.sqrt(d['secretion'])
        B = s[:, None]*np.linalg.solve(A, np.eye(A.shape[0]))*s[None, :]
        w = np.linalg.eigvalsh(.5*(B+B.T))
        print(f"  similar symmetric form: eigenvalues all positive {bool((w > 0).all())}, "
              f"min {w.min():.3e}, condition {w.max()/w.min():.1f}")

    print(f"  cliff at mu = {mu[-1]:+.4f} (the first mode to go unstable): {cliff(float(mu[-1]))}")
    for m0 in (0., .25, .5):
        print(f"  cliff at mu = {m0:+.2f}: {cliff(m0)}")

    # extracellular relaxation, per model unit, against the circuit's escape rate
    # A diag(1/cap) is similar to diag(1/cap)^1/2 A diag(1/cap)^1/2, so its eigenvalues are real and positive
    r = 1./np.sqrt(d['capacities'])
    rel = np.linalg.eigvalsh(r[:, None]*A*r[None, :])/float(d['tau_f'])
    lam = growth(GAIN_FROZEN, 0.)
    slow = growth(GAIN_FROZEN, 0., TAU_G, TAU_F)*0. + SLOW_LAMBDA
    print(f"  extracellular relaxation rates /unit: {rel.min():.3g} (slowest) to {rel.max():.3g} (fastest)")
    print(f"  circuit escape rate at gain 1.15, mu=0: {lam:+.4f} /unit"
          f"   -> slowest extracellular mode is {rel.min()/lam:.1f}x faster")
    print(f"  under gene_rate_scale {FACTOR}: circuit {slow:+.4f} /unit"
          f"   -> separation widens to {rel.min()/slow:.1f}x")
    return dict(n=n, t=t, mu_min=float(mu[-1]), mu_2=float(mu[1]), perron=float(per),
                any_neg=bool((mu < -1e-9).any()), rel_min=float(rel.min()), ratio=float(rel.min()/lam))


if __name__ == '__main__':
    print('circuit reference: cliff(mu=0) = %.4f, cliff(mu=-1) = %.4f, cliff(mu=+1) = %s'
          % (cliff(0.), cliff(-1.), cliff(1.)))
    out = [report(p) for p in sorted(HERE.glob('net-*.npz'))]
    if out:
        print('\n--- summary ---')
        print(' n     t      Perron    mu_2      mu_min    any<0   slowest/circuit')
        for r in out:
            print(' %-5d %-6.2f %-9.4f %+-9.4f %+-9.4f %-7s %.1fx'
                  % (r['n'], r['t'], r['perron'], r['mu_2'], r['mu_min'], r['any_neg'], r['ratio']))
