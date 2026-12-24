"""Claude review, 1 Dec 2026. Effective conductance of the resolved residual slit relative to g = pi.
Integrates the two-reservoir Laplace balance (p = 2/R, V = 4/3 pi R^3, Q = g (p_small - p_large)) from the saved
+1 survivor state to 80% of retained water at g = pi, and compares with the reported conditional times."""
import numpy as np
from scipy.integrate import solve_ivp

V1, V2 = 13.546297725128955, 10.867402520515487
rest = V1 / 0.5510825000157602 - V1 - V2
tot = V1 + V2 + rest
R = lambda v: (3 * v / (4 * np.pi)) ** (1 / 3)


def t80(g):
    ev = lambda t, y: y[0] / tot - 0.8
    ev.terminal = True
    s = solve_ivp(lambda t, y: [g * (2 / R(y[1]) - 2 / R(y[0])), -g * (2 / R(y[1]) - 2 / R(y[0]))],
                  (0, 1e7), [V1, V2], events=ev, rtol=1e-10, atol=1e-12)
    return s.t_events[0][0]


tp = t80(np.pi)
print(f"time to 80% at g = pi: {tp:.3f}")
for name, t in (("narrow", 42203.37523330467), ("wide", 9794.731812283557)):
    print(f"{name}: reported {t:.0f} -> effective g = {np.pi * tp / t:.3e} = {tp / t:.2e} x pi")
print("power-network backbone: g_port = 320 pi, g_seg = 450 pi * Lbar/L (per segment)")
