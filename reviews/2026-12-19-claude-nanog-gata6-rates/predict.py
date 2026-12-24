"""Desk prediction: what the measured NANOG turnover rate does to the frozen circuit.

Reads the frozen circuit from embryo/regulation.py (not a copy of it).
Mode decomposition as in reviews/2026-12-19-claude-coexpression-circuit/onecell3.py:
the reception kernel enters the Jacobian only in the F columns, so for a kernel
eigenvector with eigenvalue mu the 3n x 3n Jacobian reduces to a 3x3 block with
the F column scaled by mu.  mu = 1 is the uniform mode, mu = 0 the differential
(symmetry-breaking) mode under global coupling.
"""
import numpy as np
from scipy.optimize import brentq
from embryo.regulation import RegulatoryNetwork

ALPHA, K = 10., .9
GAIN_FROZEN = 1.15
# escape definition kept identical to the 19 Dec circuit study: growth of the
# differential amplitude from eps to 0.5, t = ln(0.5/eps)/lambda
ESCAPE_TARGET = .5
SPREAD_MEASURED = .17   # embryo ERK spread, docs/erk_spread_protocol.md
SPREAD_TINY = .003      # solver-level asymmetry

def fixed_point(gd):
    """Self-consistent uniform state with S = gd * N."""
    f = lambda x: ALPHA / (1 + (gd*gd*x*x/(K*K*(1+x*x)))**2) - x
    x = brentq(f, 1e-12, ALPHA)
    return x, gd*x/(1+x*x), x      # N, G, F

def jac_mode(gd, mu, tau_g, tau_f):
    N, G, F = fixed_point(gd)
    S = gd*N
    z = S*G/K**2
    slope = -2*ALPHA*z/(1+z*z)**2/K**2
    # d(S)/d(F_mode) = gd * mu
    return np.array([
        [-1.,                      slope*S,      slope*G*gd*mu],
        [-2*S*N/(1+N*N)**2/tau_g,  -1/tau_g,     gd*mu/((1+N*N)*tau_g)],
        [1/tau_f,                  0.,           -1/tau_f],
    ])

def growth(gd, mu, tau_g, tau_f):
    return float(np.linalg.eigvals(jac_mode(gd, mu, tau_g, tau_f)).real.max())

def cliff(tau_g, tau_f, mu=0.):
    return brentq(lambda gd: growth(gd, mu, tau_g, tau_f), .3, 1.5)

print('=== A. the circuit as frozen (tau_g = tau_f = 0.1) ===')
net = RegulatoryNetwork(np.full((1,1),1.))
print(f'uniform() fixed point            N={net.uniform()[0]:.4f} G={net.uniform()[1]:.5f}')
print(f'fixed_point(1.0) here            N={fixed_point(1.)[0]:.4f} G={fixed_point(1.)[1]:.5f}')
print(f'cliff, differential mode (mu=0)  gain*dose = {cliff(.1,.1):.4f}')
print(f'cliff, uniform mode (mu=1)       {"none below 1.5" if growth(1.5,1.,.1,.1)<0 else cliff(.1,.1,1.)}')
print(f'growth at frozen gain 1.15, mu=0 lambda = {growth(GAIN_FROZEN,0.,.1,.1):+.4f} / unit')

print()
print('=== B. is the cliff moved by slowing GATA6 / FGF4? ===')
print(' tau_g  tau_f   cliff(gd)   lambda at gain 1.15')
for tg, tf in [(.1,.1),(.25,.25),(.5,.5),(.87,.87),(1.,1.),(2.,2.),(.87,.1),(.1,.87),(1.,1.6)]:
    print(f' {tg:5.2f} {tf:6.2f}   {cliff(tg,tf):8.4f}   {growth(GAIN_FROZEN,0.,tg,tf):+10.4f}')

print()
print('=== C. measured NANOG turnover -> the model time unit ===')
HL_NANOG = 2.3                 # h, Abranches 2013 Fig 3A, cycloheximide, mESC
unit_from_nanog = HL_NANOG/np.log(2)
unit_project = 1.6             # h, from the division clock (12 h per doubling)
print(f'NANOG half-life measured          {HL_NANOG:.2f} h')
print(f'=> model unit (1/decay rate)      {unit_from_nanog:.2f} h')
print(f'project time map (division clock) {unit_project:.2f} h per unit')
print(f'=> circuit runs fast by           {unit_from_nanog/unit_project:.2f} x')
print(f'model NANOG half-life as frozen   {unit_project*np.log(2):.2f} h')
print(f'model GATA6 half-life as frozen   {unit_project*np.log(2)*.1:.3f} h  (tau_g = 0.1)')
print(f'units per 12 h doubling, project  {12/unit_project:.2f}')
print(f'units per 12 h doubling, measured {12/unit_from_nanog:.2f}')

print()
print('=== D. predicted progenitor stage ===')
STAGE_MEASURED_UNITS = 2.0     # grid study, reviews/2026-12-19-claude-coexpression-circuit
lam0 = growth(GAIN_FROZEN,0.,.1,.1)
lin0 = np.log(ESCAPE_TARGET/SPREAD_MEASURED)/lam0
print(f'grid-measured stage               {STAGE_MEASURED_UNITS:.1f} units = {STAGE_MEASURED_UNITS*unit_project:.1f} h at 1.6 h/unit')
print(f'linear escape estimate            {lin0:.2f} units  (factor {STAGE_MEASURED_UNITS/lin0:.2f} below measured)')
print(f'escape from {SPREAD_TINY:.3f} spread          {np.log(ESCAPE_TARGET/SPREAD_TINY)/lam0:.2f} units')
print()
print(' scenario                         tau_g  lambda   stage(units)  stage(h)  vs embryo 24 h')
rows = [('as frozen, project clock', .1, unit_project),
        ('as frozen, NANOG-matched clock', .1, unit_from_nanog),
        ('GATA6 as slow as NANOG', .87, unit_from_nanog),
        ('GATA6 2 h half-life', 2.0/HL_NANOG, unit_from_nanog),
        ('GATA6 3 h half-life', 3.0/HL_NANOG, unit_from_nanog),
        ('GATA6 7 h half-life', 7.0/HL_NANOG, unit_from_nanog)]
for name, tg, unit in rows:
    lam = growth(GAIN_FROZEN,0.,tg,tg)
    stage = STAGE_MEASURED_UNITS*lam0/lam
    print(f' {name:32s} {tg:5.2f} {lam:+7.3f}   {stage:10.2f}  {stage*unit:8.1f}  {stage*unit/24:10.2f} x')

print()
print('=== E. what would it take to reach 24 h? ===')
target_h = 24.
for unit, label in [(unit_project,'project clock 1.6 h'), (unit_from_nanog,'NANOG clock 3.32 h')]:
    need_lam = STAGE_MEASURED_UNITS*lam0/(target_h/unit)
    print(f' {label}: need lambda = {need_lam:+.4f} /unit (have {lam0:+.4f} at tau_g 0.1)')
    try:
        tg = brentq(lambda t: growth(GAIN_FROZEN,0.,t,t)-need_lam, .05, 500.)
        print(f'   -> tau_g = tau_f = {tg:.2f}  i.e. GATA6 half-life {tg*HL_NANOG:.1f} h')
    except ValueError:
        big = growth(GAIN_FROZEN,0.,500.,500.)
        print(f'   -> unreachable by slowing GATA6/FGF4 alone; lambda floors at {big:+.4f} as tau -> inf')
        tgl = brentq(lambda t: growth(GAIN_FROZEN,0.,t,t)-1.05*big, .05, 500.) if big>0 else None
        print(f'      (lambda within 5% of that floor already at tau_g = {tgl:.2f})' if tgl else '')
