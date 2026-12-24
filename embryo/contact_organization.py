"""Exact endpoint attribution of a normalized contact/chemical association.

The two substitution orders have equal weight. This is an arithmetic
decomposition, not a dynamical intervention or causal mediation estimate.
"""
import numpy as np


COMPONENTS = ('weights', 'chemical_values', 'shared_edges', 'gained_edges', 'lost_edges')


def normalized_factors(weights, concentration):
    w = np.asarray(weights, dtype=float)
    x = np.asarray(concentration, dtype=float)
    if x.ndim != 1 or w.shape != (len(x), len(x)) or len(x) < 2:
        raise ValueError('Aligned square graph and concentration vector required')
    if not np.isfinite(w).all() or np.any(w < 0):
        raise ValueError('Finite nonnegative weights required')
    if not np.allclose(w, w.T, rtol=1e-14, atol=1e-14) or np.any(np.diag(w) != 0):
        raise ValueError('Symmetric graph with zero diagonal required')
    if not np.isfinite(x).all() or np.any(x <= 0):
        raise ValueError('Finite positive concentrations required')
    z = np.log(x); z -= z.mean()
    variance = z @ z
    if w.sum() <= 0 or variance <= 1e-24:
        raise ValueError('Moran association is undefined for this state')
    return w / w.sum(), len(x) * np.outer(z, z) / variance


def decompose(weights_off, values_off, weights_on, values_on):
    """Return hybrid metrics, exact contributions, and support diagnostics."""
    w0, w1 = np.asarray(weights_off), np.asarray(weights_on)
    p0, q0 = normalized_factors(w0, values_off)
    p1, q1 = normalized_factors(w1, values_on)
    if p0.shape != p1.shape:
        raise ValueError('The two states must have identical family alignment')
    i00, i10 = float(np.sum(p0*q0)), float(np.sum(p1*q0))
    i01, i11 = float(np.sum(p0*q1)), float(np.sum(p1*q1))
    cw = .5*((i10-i00)+(i11-i01))
    cx = .5*((i01-i00)+(i11-i10))
    edge = (p1-p0)*.5*(q0+q1)
    masks = dict(shared_edges=(w0 > 0) & (w1 > 0),
                 gained_edges=(w0 == 0) & (w1 > 0),
                 lost_edges=(w0 > 0) & (w1 == 0))
    parts = {k: float(edge[m].sum()) for k, m in masks.items()}
    counts = {k: int(np.count_nonzero(np.triu(m, 1))) for k, m in masks.items()}
    weights = dict(off=float(w0.sum()), on=float(w1.sum()))
    components = dict(weights=cw, chemical_values=cx, **parts)
    residuals = dict(total=cw+cx-(i11-i00), edges=sum(parts.values())-cw)
    if max(abs(v) for v in residuals.values()) > 1e-12:
        raise ArithmeticError('Attribution does not reconstruct the metric')
    return dict(hybrids=dict(off_weights_off_values=i00, on_weights_off_values=i10,
                            off_weights_on_values=i01, on_weights_on_values=i11),
        total_difference=i11-i00, components=components,
        joint_difference=i11-i10-i01+i00, residuals=residuals,
        support_counts=counts, total_weight=weights,
        normalized_mass={k: dict(off=float(p0[m].sum()), on=float(p1[m].sum()))
                         for k, m in masks.items()})
