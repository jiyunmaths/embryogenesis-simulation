"""Part 2: mode structure, the adiabatic limit, and the slow_genes retrodiction."""
import numpy as np
from predict import fixed_point, jac_mode, growth, cliff, GAIN_FROZEN, ALPHA, K
from scipy.optimize import brentq

print('=== F. which coupling mode is the unstable one? ===')
print('  mu    lambda(tau_f=0.1)  lambda(tau_f=1.6)   cliff(gd)')
for mu in [-1.,-.5,-.25,0.,.25,.5,.75,1.]:
    l1 = growth(GAIN_FROZEN, mu, .1, .1); l2 = growth(GAIN_FROZEN, mu, .1, 1.6)
    try: c = f'{cliff(.1,.1,mu):.4f}'
    except ValueError: c = 'none in [0.3,1.5]'
    print(f' {mu:+5.2f}   {l1:+12.4f}     {l2:+12.4f}   {c:>18s}')
print(' (mu = 0 is the differential mode under global coupling: the F column vanishes,')
print('  so FGF4 decouples and tau_f cannot affect it.  mu = 1 is the uniform mode.)')

print()
print('=== G. the adiabatic limit Saiz et al. 2020 actually publish (tau -> 0) ===')
for tg in [1e-3, 1e-2, .1, .5, 1., 2.]:
    print(f'  tau_g {tg:7.3f}   lambda {growth(GAIN_FROZEN,0.,tg,tg):+8.4f}   cliff {cliff(tg,tg):.4f}')
print(' lambda SATURATES near +1.49 as tau_g -> 0: the escape rate is bounded by')
print(' the NANOG rate itself, so tau_g = 0.1 already sits within 20% of the')
print(' published adiabatic limit: a numerical stand-in for it, not a measured rate.')

print()
print('=== H. retrodiction: the fate-timing screen slow_genes arm (gene_time_scale x 10) ===')
lam_base, lam_slow = growth(GAIN_FROZEN,0.,.1,.1), growth(GAIN_FROZEN,0.,1.,1.)
ratio = lam_base/lam_slow
base = np.array([11.6,11.8,12.0,12.4,15.1]); slow = np.array([18.9,19.0,19.3,24.8,25.1])
print(f' predicted stretch of the resolving phase, tau_g 0.1 -> 1.0:  x {ratio:.2f}  (no fitting)')
print(f' measured settling, base   median {np.median(base):5.2f}  range {np.ptp(base):.2f}')
print(f' measured settling, slow   median {np.median(slow):5.2f}  range {np.ptp(slow):.2f}')
t0 = (np.median(slow)-ratio*np.median(base))/(1-ratio)
print(f' => implied circuit start t0 = {t0:.2f}  (duration {np.median(base)-t0:.2f} -> {np.median(slow)-t0:.2f})')
print(f'    the seal completes at t ~ 7 and divisions start at t = 1.5, so t0 ~ {t0:.1f} is plausible')
print(f' spread check: base range {np.ptp(base):.2f} x {ratio:.2f} = {np.ptp(base)*ratio:.2f} vs measured {np.ptp(slow):.2f}')

print()
print('=== I. the three time-unit anchors, in hours per model unit ===')
print(f'  hydraulics  (time_unit_s = 400 s, assumed in code)        {400/3600:.3f} h')
print(f'  cleavage    (8 units per late round, 12 h per doubling)   {12/8:.3f} h')
print(f'  NANOG decay (1/delta_n, measured half-life 2.3 h)         {2.3/np.log(2):.3f} h')
print(f'  NANOG vs cleavage   x {(2.3/np.log(2))/(12/8):.2f}')
print(f'  NANOG vs hydraulics x {(2.3/np.log(2))/(400/3600):.1f}')

print()
print('=== J. what the frozen circuit asserts about each protein, in hours ===')
unit = 12/8.
print(f'  (at the cleavage anchor, 1 unit = {unit:.2f} h)')
print(f'  NANOG half-life  model {unit*np.log(2):6.3f} h   measured 2.3 h (mESC, CHX)        x {2.3/(unit*np.log(2)):.1f} too fast')
print(f'  GATA6 half-life  model {unit*np.log(2)*.1:6.3f} h   no measurement in ESC/XEN/embryo')
print(f'                                    nearest: 4-7 h gastric, HT-29 colon (unquantified)')
print(f'  FGF4  half-life  model {unit*np.log(2)*.1:6.3f} h   3.7 h fitted (Ramirez-Sierra 2024)  x {3.7/(unit*np.log(2)*.1):.0f} too fast')
