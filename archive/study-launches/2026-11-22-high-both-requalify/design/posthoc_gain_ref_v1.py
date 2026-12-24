"""POST HOC diagnostic (after outcomes), high-both-progenitor-v1: where do BDF and Radau
disagree in the gain tau 50 reference, and which is closer to a tighter solve? Does not change qualification."""
import numpy as np
from scipy.integrate import solve_ivp
from benchmarks.stage_response import high_both_progenitor as H
arm, tau = 'gain', 50.
p, l = H.params(), H.lig()
st = H.homogeneous_point(p, l, 1.)
taus, gains, delays = H.tau_vector(arm, tau, 0), H.gain_vector(arm, 0), H.delay_vector(arm, 0)
units = H.noise_units(arm, taus, delays)+H.TAIL
N0 = H.N0
def rhs(t, y):
    x = y[:4*N0].reshape(N0, 4)
    dx, dF, _ = H.drift(p, l, x, y[4*N0], H.drive(arm, taus, t, delays), gains)
    return np.r_[dx.ravel(), dF]
y0 = np.r_[np.tile(st['state'], N0), st['F']]
tt = np.arange(1, units+1, dtype=float)
scale = np.r_[np.tile(H.bounds(p), N0), st['F']]
sol = {}
for m, rt, at in [('BDF', 1e-9, 1e-11), ('Radau', 1e-9, 1e-11), ('Radau', 1e-12, 1e-14), ('DOP853', 1e-12, 1e-14)]:
    s = solve_ivp(rhs, (0., float(units)), y0, method=m, t_eval=tt, rtol=rt, atol=at, max_step=1.)
    sol[(m, rt)] = s.y.T/scale; print(m, rt, s.success)
d = np.abs(sol[('BDF', 1e-9)]-sol[('Radau', 1e-9)])
i, j = np.unravel_index(d.argmax(), d.shape)
print('max BDF-Radau', d.max(), 'at t', tt[i], 'cell', j//4, 'var', 'GNRE'[j%4] if j < 4*N0 else 'F')
print('per-time max >1e-7 at t:', tt[d.max(1) > 1e-7][[0, -1]] if (d.max(1) > 1e-7).any() else None)
tight = sol[('Radau', 1e-12)]
print('tight Radau vs DOP853', np.abs(tight-sol[('DOP853', 1e-12)]).max())
for k in [('BDF', 1e-9), ('Radau', 1e-9)]:
    print(k, 'vs tight', np.abs(sol[k]-tight).max())
cls = [H.classify(p, H.lineage_refs(p), tight[k, 0:4*N0:4]*H.bounds(p)[0], tight[k, 1:4*N0:4]*H.bounds(p)[1]) for k in (i-5, i, i+5)]
print('classes around max', [c.tolist() for c in cls])
