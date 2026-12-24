"""Intracellular regulatory adapter for a prescribed extracellular signal.

This is the fixed-volume N/G subsystem, not a closed ligand-budget model.
It leaves the pinned autonomous frozen-assay solvers unchanged.
"""
from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator


class LigandInput:
    def __init__(self, times, values, kind='pchip'):
        self.times = np.asarray(times, dtype=float)
        self.values = np.asarray(values, dtype=float)
        if (self.times.ndim != 1 or self.values.shape != self.times.shape
                or len(self.times) < 2 or not np.isfinite(self.times).all()
                or np.any(np.diff(self.times) <= 0)
                or not np.isfinite(self.values).all() or np.any(self.values <= 0)):
            raise ValueError('Ordered finite times and positive ligand concentrations required')
        if kind not in ('pchip', 'linear'):
            raise ValueError('Unknown input reconstruction')
        self.kind = kind
        self.cubic = PchipInterpolator(self.times, self.values, extrapolate=False) if kind == 'pchip' else None

    def __call__(self, t):
        if not np.isfinite(t) or t < self.times[0] or t > self.times[-1]:
            raise ValueError('Input extrapolation is forbidden')
        value = float(self.cubic(t) if self.cubic is not None else np.interp(t, self.times, self.values))
        if not np.isfinite(value) or value <= 0:
            raise FloatingPointError('Nonpositive input; no clipping allowed')
        return value


@dataclass(frozen=True)
class ForcedRegulation:
    alpha: float = 10.
    K: float = .9
    tau_g: float = .1

    def __post_init__(self):
        if not all(np.isfinite(x) and x > 0 for x in (self.alpha, self.K, self.tau_g)):
            raise ValueError('Positive finite coefficients required')

    def rhs(self, state, ligand):
        N, G = state
        z = ligand*G/self.K**2
        return np.array([self.alpha/(1+z*z)-N, (ligand/(1+N*N)-G)/self.tau_g])

    def jacobian(self, state, ligand):
        N, G = state
        z = ligand*G/self.K**2
        return np.array([[-1., -2*self.alpha*z*ligand/self.K**2/(1+z*z)**2],
                         [-2*ligand*N/(1+N*N)**2/self.tau_g, -1/self.tau_g]])


def integrate(context, forcing, initial, times, method, rtol, atol, max_step):
    initial = np.asarray(initial, dtype=float)
    times = np.asarray(times, dtype=float)
    if initial.shape != (2,) or not np.isfinite(initial).all() or np.any(initial <= 0):
        raise ValueError('Positive finite initial N/G required')
    if (times.ndim != 1 or len(times) < 2 or np.any(np.diff(times) <= 0)
            or not np.isfinite(times).all() or times[0] < forcing.times[0]
            or times[-1] > forcing.times[-1]):
        raise ValueError('Invalid observation window')
    sol = solve_ivp(lambda t, y: context.rhs(y, forcing(t)), (times[0], times[-1]), initial,
                    method=method, jac=lambda t, y: context.jacobian(y, forcing(t)),
                    rtol=rtol, atol=atol, max_step=max_step, dense_output=True)
    if not sol.success:
        raise RuntimeError(sol.message)
    states = sol.sol(times).T
    for values in (states, sol.y.T):
        if not np.isfinite(values).all() or np.any(values <= 0):
            raise FloatingPointError('Nonpositive integration state; no clipping allowed')
    return states, dict(nfev=sol.nfev, nlu=sol.nlu, internal_steps=len(sol.t)-1,
                        minimum_internal=float(sol.y.min()), minimum_sampled=float(states.min()))
