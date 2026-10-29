"""Finite extracellular compartments coupled to continuously active regulators.

Only exchange conserves extracellular amount. Production and degradation are
explicit sources/sinks; no normalized reception average substitutes for flux.
"""
import numpy as np

from .regulation import RegulatoryNetwork


class ExtracellularNetwork(RegulatoryNetwork):
    def __init__(self, conductance, capacities, length_squared, **kwargs):
        g = np.asarray(conductance, float)
        e = np.asarray(capacities, float)
        n = len(e)
        if (e.shape != (n,) or np.any(e <= 0) or not np.isfinite(e).all()
                or g.shape != (n, n) or not np.isfinite(g).all() or np.any(g < 0)
                or not np.allclose(g, g.T, atol=1e-12, rtol=1e-12)
                or np.any(np.diag(g) != 0)):
            raise ValueError('Positive capacities and symmetric nonnegative edges required')
        if not np.isfinite(length_squared) or length_squared < 0:
            raise ValueError('Nonnegative finite transport length squared required')
        super().__init__(np.eye(n), **kwargs)
        self.capacities = e.copy()
        self.conductance = g.copy()
        self.length_squared = float(length_squared)
        self.delta = (g - np.diag(g.sum(1))) / e[:, None]

    def rhs(self, state):
        result = super().rhs(state)
        result[2*self.n:] += self.length_squared / self.tau_f * (self.delta @ state[2*self.n:])
        return result

    def jacobian(self, state):
        result = super().jacobian(state)
        result[2*self.n:, 2*self.n:] += self.length_squared / self.tau_f * self.delta
        return result

    def equilibrium_signal(self, N):
        return np.linalg.solve(np.eye(self.n) - self.length_squared*self.delta, N)

    def reduced_rhs(self, N):
        N = np.asarray(N)
        S = self.equilibrium_signal(N)
        h = (1 + N*N)**2
        return self.alpha*h / (h + (S/self.K)**4) - N

    def linear_stability(self):
        """Uniform-state growth on each generalized extracellular graph mode."""
        e = self.capacities
        K = np.diag(self.conductance.sum(1)) - self.conductance
        laplacian = np.linalg.eigvalsh(K / np.sqrt(e[:, None]*e[None, :]))
        local = RegulatoryNetwork(np.eye(1), alpha=self.alpha, K=self.K,
                                  tau_g=self.tau_g, tau_f=self.tau_f)
        J = local.jacobian(local.uniform())
        growth = []
        for value in laplacian:
            block = J.copy()
            block[2, 2] -= self.length_squared*value/self.tau_f
            growth.append(float(np.linalg.eigvals(block).real.max()))
        return dict(laplacian_eigenvalues=laplacian.tolist(), modal_growth=growth,
                    max_growth=max(growth), unstable_modes=int(np.sum(np.array(growth) > 0)),
                    length_squared=self.length_squared, tau_g=self.tau_g, tau_f=self.tau_f)
