"""Does the prediction survive scaling ONLY the gene rows (N,G), leaving ligand transport alone?"""
import numpy as np
from predict import jac_mode, GAIN_FROZEN

def growth_scaled(gd, mu, tau_g, tau_f, f_genes, f_ligand):
    J = jac_mode(gd, mu, tau_g, tau_f).copy()
    J[:2, :] *= f_genes      # N and G rows: the measured protein decay rates
    J[2, :] *= f_ligand      # F row: extracellular ligand, physically calibrated
    return float(np.linalg.eigvals(J).real.max())

f = 1.6/(2.3/np.log(2))
print(f'gene rate factor f = {f:.4f}')
print()
print('  mu    all three x f   genes only x f    difference')
for mu in [-1.,-.5,0.,.25,.5,1.]:
    a = growth_scaled(GAIN_FROZEN, mu, .1, .1, f, f)
    b = growth_scaled(GAIN_FROZEN, mu, .1, .1, f, 1.)
    print(f' {mu:+5.2f}   {a:+12.4f}   {b:+13.4f}   {b-a:+12.4f}')
print()
print('At mu = 0 the F column of the Jacobian vanishes, so the two choices agree exactly;')
print('they differ only for modes with nonzero coupling, where leaving the ligand fast')
print('makes escape FASTER (a smaller gain in stage duration than the mu=0 figure).')
print()
print('cliff check, genes-only scaling at mu = 0:')
from scipy.optimize import brentq
print('  gain*dose =', round(brentq(lambda gd: growth_scaled(gd,0.,.1,.1,f,1.), .3, 1.5), 4))
