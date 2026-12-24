"""Check A: stability of the uniform state of one cell (pool signal fixed) with commitment memory."""
import numpy as np
from scipy.optimize import brentq, fsolve
alpha, K, tg, tf = 10., .9, .1, .1
S_STR = 3.
m = lambda G: G**4/(1+G**4)

def uniform(dg, theta, tau, fade):
    """Fixed point (N, G, M) with pool signal S0 = dg*N; memory steady M = theta m(G)/(1+tau/fade)."""
    k = 0. if fade == 0 else tau/fade
    def eqs(x):
        N, G, M = x; S = dg*N + S_STR*M
        return [alpha/(1+(S*G/K**2)**2)-N, S/(1+N*N)-G, theta*m(G)/(1+k)-M]
    N0 = brentq(lambda x: alpha/(1+(x*x/(K**2*(1+x*x)))**2)-x, 1e-12, alpha)
    return fsolve(eqs, [N0, N0/(1+N0**2), 0.], xtol=1e-14)

def growth(dg, theta, tau, fade):
    N, G, M = uniform(dg, theta, tau, fade); S0 = dg*N; S = S0 + S_STR*M; z = S*G/K**2
    sl = -2*alpha*z/(1+z*z)**2/K**2          # d(alpha/(1+z^2))/dz / ... : dN'/dz = sl*K^2/... handled below
    dNdz = -2*alpha*z/(1+z*z)**2
    dz_dG, dz_dM = S/K**2, S_STR*G/K**2
    dSdM = S_STR
    J = np.zeros((3, 3))
    J[0] = [-1, dNdz*dz_dG, dNdz*dz_dM]
    J[1] = [-2*S*N/(1+N*N)**2/tg, -1/tg, dSdM/(1+N*N)/tg]
    inv = (1/tau + (0 if fade == 0 else 1/fade))
    J[2] = [0, theta*4*G**3/(1+G**4)**2/tau, -inv]
    return np.linalg.eigvals(J).real.max()

def threshold(theta, tau, fade):
    lo, hi = .3, 1.2
    for _ in range(50):
        mid = (lo+hi)/2
        if growth(mid, theta, tau, fade) > 1e-9: hi = mid
        else: lo = mid
    return hi

if __name__ == '__main__':
    print('uniform G at the cliff and memory term in the read signal:')
    N, G, M = uniform(.694, 1., .5, 0); print(f'  frozen law at dose x gain 0.694: N {N:.3f} G {G:.4f} memory {M:.5f}  memory term {S_STR*M:.5f} of S {0.694*N:.3f}')
    print('\nlaw                       tau_i=0.05   tau_i=0.5   tau_i=4.7  (dose x gain at which the uniform state splits)')
    laws = [('no memory', 0., 0), ('frozen (ceiling 1)', 1., 0), ('ceiling .9', .9, 0), ('ceiling .8', .8, 0), ('ceiling .75', .75, 0),
            ('fade 20', 1., 20), ('fade 10', 1., 10), ('fade 6', 1., 6)]
    for name, th, fd in laws:
        row = [threshold(th, tau, fd) for tau in (.05, .5, 4.7)]
        print(f'  {name:22s} ' + '  '.join(f'{r:9.4f}' for r in row) + '   shift vs 0.694: ' + ', '.join(f'{100*(r/0.694-1):+.2f}%' for r in row))
