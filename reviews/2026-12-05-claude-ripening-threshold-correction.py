"""Corrected desk calculation: the ripening threshold for the actual pressure law used
by histories 1311-1315 (zygote-closed-loop and its chain), read-only, no simulation run.

p(v) = p0 + kappa*v + A*(1+0.22*rho)*((v+FILM)**(-1/3) - FILM**(-1/3)),  A = 45*(0.025+FILM)**(4/3)
from archive/study-reviews/2026-12-04-zygote-closed-loop/run.py: local_pressure().
"""
import numpy as np

P0, KAPPA, FILM = 0.25, 1.5, 0.025
GAMMA = 45.0 * (0.025 + FILM) ** (4.0 / 3.0)

def A_of_rho(rho):
    return GAMMA * (1.0 + 0.22 * rho)

def v_star(rho):
    # dp/dv = kappa - (A/3)*(v+FILM)**(-4/3) = 0  =>  (v+FILM)**(4/3) = A/(3*kappa)
    A = A_of_rho(rho)
    return (A / (3.0 * KAPPA)) ** 0.75 - FILM

for rho in (0.0, 0.5, 1.0):
    print(f"rho={rho:.2f}  A={A_of_rho(rho):.4f}  v* = {v_star(rho):.4f}")

# unit conversion: one raw "v" unit = VUNIT_FRACTION * dry_volume of the embryo
VUNIT_FRACTION = 0.01
# 40um-equivalent dry embryo radius, as used elsewhere in this chain's own calibration
import math
dry_volume_um3 = 4.0/3.0*math.pi*40.0**3
unit_um3 = VUNIT_FRACTION * dry_volume_um3
unit_pL = unit_um3 / 1000.0
print(f"\n1 raw v unit =~ {unit_um3:.1f} um^3 =~ {unit_pL:.4f} pL  (at the 40um dry-radius convention)")
for rho in (0.0, 1.0):
    print(f"  v*(rho={rho}) =~ {v_star(rho)*unit_pL:.4f} pL")
