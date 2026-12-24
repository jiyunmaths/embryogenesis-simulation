"""Fixed-circuit homogeneous modes and explicit ligand-source perturbations.

The source is an imposed ligand amount rate, not a calibrated embryo signal.
This research module does not change the production developmental backend.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import root

from .network_formation import MeanLigandCircuit, ring
from .spatial_ligand import SpatialLigandCircuit


def source(t, enabled, peak=.0015):
    t = float(t)
    if not enabled or t <= 0 or t >= 300: return 0.
    if t < 100: return peak*t/100
    if t < 200: return peak
    return peak*(300-t)/100


def source_integral(t, enabled, peak=.0015):
    t = max(0., float(t))
    if not enabled: return 0.
    if t <= 100: return peak*t*t/200
    if t <= 200: return peak*(t-50)
    if t <= 300: return peak*(150+(t-200)-(t-200)**2/200)
    return peak*200


def profile(name, n=16):
    i = np.arange(n)
    if name == 'uniform': return np.zeros(n)
    if name == 'common': return np.ones(n)
    if name.startswith('alternating_'): value = (-1.)**i
    elif name.startswith('long_'): value = np.cos(2*np.pi*i/n)
    else: raise ValueError('unknown profile')
    if name.endswith('_plus'): return value
    if name.endswith('_minus'): return -value
    raise ValueError('unknown profile sign')


def make_model(parent, context, n=16):
    p, l = parent['parameters'], parent['ligand_parameters']
    F0 = parent['common_signal']
    if context == 'shared':
        return MeanLigandCircuit(p, l, n, F0), None
    if context == 'ring':
        return SpatialLigandCircuit(p, l, np.ones(n), n, initial_ligand_amounts=np.full(n, F0)), ring(n, .0825)
    raise ValueError('unknown context')


def initial(parent, context, name, n=16, epsilon=1e-4):
    x = np.tile(parent['initial_cell'], (n, 1)).astype(float)
    x[:, 2] *= 1+epsilon*profile(name, n)
    f = np.full(1 if context == 'shared' else n, parent['common_signal'])
    return np.r_[x.ravel(), f, 0., 0.]


def functions(model, graph, context, enabled, n=16):
    def fun(t, y):
        out = model.augmented_rhs(t, y) if context == 'shared' else model.augmented_rhs(t, y, graph)
        if context == 'shared': out[4*n] += source(t, enabled)
        else: out[4*n:5*n] += source(t, enabled)
        return out
    def jac(t, y):
        return model.augmented_jacobian(t, y) if context == 'shared' else model.augmented_jacobian(t, y, graph)
    return fun, jac


def blocks(model, cell, F, lam=0.):
    """Uniform/one Laplacian mode using the one-cell shared-pool model."""
    A = model.cell.jacobian(cell, F)
    b = model.cell.signal_derivative(cell, F)
    C = np.zeros(4)
    C[1] = model.production_slope(cell[1])
    J = np.zeros((5, 5))
    J[:4, :4], J[:4, 4], J[4, :4] = A, b, C
    J[4, 4] = -model.ligand['kdf']-lam
    return J, A


def continue_branch(parent, step=.00025, low=.05, high=.08):
    """One F-parameterized branch; stop on solve, box or jump failure."""
    model, _ = make_model(parent, 'shared', 1)
    F0 = float(parent['common_signal'])
    x0 = np.asarray(parent['initial_cell'], dtype=float)
    rows, stops = [], []
    for sign in (-1, 1):
        previous = x0.copy()
        points = np.arange(0 if sign == -1 else 1, 10000)
        for k in points:
            F = F0+sign*k*step
            if not low <= F <= high: break
            sol = root(lambda x:model.cell.rhs(x, F), previous,
                       jac=lambda x:model.cell.jacobian(x, F), tol=1e-11)
            residual = float(np.max(abs(model.cell.rhs(sol.x, F))))
            jump = float(np.max(abs((sol.x-previous)/model.cell.upper_bounds)))
            if not sol.success or residual > 1e-10 or jump > .1 or np.any(sol.x < 0) or sol.x[3] > 1:
                stops.append(dict(direction=sign, F=F, success=bool(sol.success), residual=residual, jump=jump,
                                  reason='root_solve_residual_box_or_continuation_jump'))
                break
            previous = sol.x.copy()
            u = float(model.ligand['kdf']*F-model.production(np.r_[sol.x, F])[0])
            uniform, transverse = blocks(model, sol.x, F)
            row = dict(F=float(F), cell=sol.x.tolist(), external_source=u,
                       source_nonnegative=bool(u >= 0.), residual=residual, jump=jump,
                       uniform_max_real=float(np.max(np.linalg.eigvals(uniform).real)),
                       shared_transverse_max_real=float(np.max(np.linalg.eigvals(transverse).real)), ring={})
            for g in (0., .04125, .0825, .165):
                row['ring'][str(g)] = [float(np.max(np.linalg.eigvals(blocks(model, sol.x, F,
                    2*g*(1-np.cos(2*np.pi*k/16)))[0]).real)) for k in range(1, 9)]
            rows.append(row)
    rows.sort(key=lambda r:r['F'])
    return dict(rows=rows, stops=stops, scope='one fixed-F parameterized coexpressing branch; no exhaustive root enumeration')
