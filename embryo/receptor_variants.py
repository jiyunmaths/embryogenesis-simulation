"""Receptor-law variants of the De Mot tristable cell, matched at a reference state.

The published cell (embryo/tristable.py) makes one receptor R from two terms:

    dR/dt = vsfr2*G/(Kafr+G) + vsfr1*(1 - N/(Kifr+N)) - kdfr*R

The first term is GATA6-induced (FGFR2-like); the second is NANOG-repressed
(read here as FGFR1-like). Experiments show FGFR1 is expressed in all ICM cells
and is the receptor critical for primitive-endoderm identity, while FGFR2 is
PrE-biased only later and its loss delays rather than reduces PrE (Kang et al.
2017, doi:10.1016/j.devcel.2017.05.003; Molotkov et al. 2017,
doi:10.1016/j.devcel.2017.05.004). Neither paper reports NANOG repressing Fgfr1.

``ReceptorVariantCircuit`` replaces either feedback term by the constant value
it takes at a reference cell state (G*, N*). At that state every variant has
exactly the same right-hand side as the published cell, so a uniform
equilibrium of the population model at the reference is an equilibrium of every
variant. Only departures from the reference feel the change.

    g_feedback=True,  n_feedback=True   -> published law
    g_feedback=False                    -> FGFR2-like term fixed at vsfr2*G*/(Kafr+G*)
    n_feedback=False                    -> FGFR1-like term fixed at vsfr1*(1-N*/(Kifr+N*))
    both False                          -> receptor production constant

Optional ``erk_scale`` multiplies ERK activation (0 models complete FGFR/MEK
inhibition downstream of the ligand; it is a modelling choice, not a measured
drug effect).
"""
import numpy as np

from .tristable import TristableCircuit, _hill, _hill_derivative


class ReceptorVariantCircuit(TristableCircuit):
    def __init__(self, parameters, signal, reference, g_feedback=True, n_feedback=True,
                 autoactivation=True, erk_scale=1.):
        super().__init__(parameters, signal, autoactivation)
        G0, N0 = (float(v) for v in reference)
        if not (np.isfinite(G0) and np.isfinite(N0) and G0 >= 0 and N0 >= 0):
            raise ValueError('finite nonnegative reference (G*, N*) required')
        if not (np.isfinite(erk_scale) and erk_scale >= 0):
            raise ValueError('finite nonnegative erk_scale required')
        self.reference = (G0, N0)
        self.g_feedback, self.n_feedback = bool(g_feedback), bool(n_feedback)
        self.erk_scale = float(erk_scale)

    def _receptor_terms(self, G, N):
        p = self.parameters
        G0, N0 = self.reference
        r2 = p['vsfr2']*_hill(G if self.g_feedback else G0, p['Kafr'], 1)
        r1 = p['vsfr1']*(1-_hill(N if self.n_feedback else N0, p['Kifr'], 1))
        return r1, r2

    def receptor_production(self, G, N):
        r1, r2 = self._receptor_terms(G, N)
        return r1+r2

    def rhs(self, state, signal=None):
        G, N, R, E = self._state(state)
        out = super().rhs(state, signal)
        r1, r2 = self._receptor_terms(G, N)
        out[2] = r1+r2-self.parameters['kdfr']*R
        if self.erk_scale != 1.:
            p = self.parameters
            s = self.signal if signal is None else signal
            act = self.erk_scale*p['va']*R*s/(s+p['Kd'])
            out[3] = act*(1-E)/(p['Ka']+1-E)-p['vin']*E/(p['Ki']+E)
        return out

    def jacobian(self, state, signal=None):
        G, N, R, E = self._state(state)
        J = super().jacobian(state, signal)
        p = self.parameters
        J[2, 0] = p['vsfr2']*_hill_derivative(G, p['Kafr'], 1) if self.g_feedback else 0.
        J[2, 1] = -p['vsfr1']*_hill_derivative(N, p['Kifr'], 1) if self.n_feedback else 0.
        if self.erk_scale != 1.:
            s = self.signal if signal is None else signal
            k = self.erk_scale
            # rows for E scale with the activation term only; rebuild them
            act0 = p['va']*s/(s+p['Kd'])
            J[3, 2] = k*act0*(1-E)/(p['Ka']+1-E)
            dact = -k*act0*R*p['Ka']/(p['Ka']+1-E)**2
            J[3, 3] = dact-p['vin']*p['Ki']/(p['Ki']+E)**2
        return J

    def signal_derivative(self, state, signal=None):
        d = super().signal_derivative(state, signal)
        return self.erk_scale*d
