"""Desk calculation: where does the live model's own native pocket pressure law
dp/du change sign?  Reads only the shared, documented pv_laws function.  No
simulation run, no files edited.
"""
import numpy as np
from scipy.optimize import brentq
from benchmarks import blastocyst_power_network as pn

def dp_du(u):
    v = u * pn.VSTAR
    _, dp, _, _ = pn.pv_laws(np.array([v]), np.array([1.0]))  # gamma_p cancels from the sign
    return dp[0]

u = np.geomspace(1e-3, 50.0, 8000)
dp = np.array([dp_du(x) for x in u])
flips = np.where(np.diff(np.sign(dp)) != 0)[0]
roots = [brentq(dp_du, u[i], u[i+1]) for i in flips if u[i] > 2e-4]
print("U_MIN =", pn.U_MIN, " U_CORE =", pn.U_CORE, " VSTAR =", pn.VSTAR)
print("sign-change points in u = V/VSTAR:", roots)
for r in roots:
    print(f"  u* = {r:.6f}  ->  V* = {r*pn.VSTAR:.6f} (in VSTAR units)")
