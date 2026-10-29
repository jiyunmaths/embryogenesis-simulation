"""Parameterized activator–inhibitor chemistry, independent of mechanics/backend.

The historical model is exactly rho=kappa=0. Basal production is added to
activator only; saturation modifies its autocatalysis, not inhibitor production.
"""
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Kinetics:
    rho: float = 0.0
    kappa: float = 0.0
    beta: float = 2.0

    def __post_init__(self):
        if not np.isfinite([self.rho, self.kappa, self.beta]).all():
            raise ValueError("Kinetic coefficients must be finite")
        if self.rho < 0 or self.kappa < 0 or self.beta <= 0:
            raise ValueError("Require rho,kappa >= 0 and beta > 0")

    def reaction(self, state):
        a, b = np.asarray(state)
        return np.array([self.rho + a*a/(b*(1+self.kappa*a*a)) - a,
                         self.beta*(a*a-b)])

    def local_jacobian(self, state):
        a, b = state
        h = 1+self.kappa*a*a
        return np.array([[2*a/(b*h*h)-1, -a*a/(b*b*h)],
                         [2*self.beta*a, -self.beta]])

    def network_rhs(self, state, delta, diffusion=(0.02, 0.55)):
        """State is (2,n); delta is the conservative volume-weighted operator."""
        state = np.asarray(state)
        return self.reaction(state) + np.asarray(diffusion)[:, None]*(state @ delta.T)
