"""Event-partitioned passive transport on a prescribed contact geometry.

The geometry callback supplies capacities and interface areas.  The last
compartment is a finite effective medium, not an infinite extracellular bath.
This module does not establish that contacts, gaps, event times or areas are
physically correct; those must be qualified by the geometry implementation.
"""
from __future__ import annotations

import math
import numpy as np
from scipy.integrate import solve_ivp

from .power_partition import exchange_amounts_with_flux


def _permeabilities(n_cells, cell_permeability, medium_permeability):
    if isinstance(n_cells, (bool, np.bool_)) or not isinstance(n_cells, (int, np.integer)) or n_cells < 1:
        raise ValueError('n_cells must be a positive integer')
    p = np.asarray([cell_permeability, medium_permeability], dtype=float)
    if p.shape != (2,) or not np.isfinite(p).all() or np.any(p < 0):
        raise ValueError('permeabilities must be finite and nonnegative')
    matrix = np.full((n_cells + 1, n_cells + 1), p[0])
    matrix[-1, :] = p[1]
    matrix[:, -1] = p[1]
    np.fill_diagonal(matrix, 0.)
    return matrix


def _geometry(geometry, time, permeability):
    capacities, areas = geometry(float(time))
    capacities = np.asarray(capacities, dtype=float)
    areas = np.asarray(areas, dtype=float)
    n = len(permeability)
    if capacities.shape != (n,) or not np.isfinite(capacities).all() or np.any(capacities <= 0):
        raise ValueError('geometry must give positive finite capacities including one finite medium')
    if (areas.shape != (n, n) or not np.isfinite(areas).all() or np.any(areas < 0)
            or not np.array_equal(areas, areas.T) or np.any(np.diag(areas) != 0)):
        raise ValueError('geometry must give exactly symmetric nonnegative areas with zero diagonal')
    return capacities, areas, areas * permeability


def _preflight(initial_amounts, t_span, max_step, event_times, n_cells, cell_permeability, medium_permeability):
    permeability = _permeabilities(n_cells, cell_permeability, medium_permeability)
    amounts = np.asarray(initial_amounts, dtype=float)
    if amounts.shape != (n_cells+1,) or not np.isfinite(amounts).all() or np.any(amounts < 0):
        raise ValueError('initial amounts must be finite and nonnegative, including the medium')
    span = np.asarray(t_span, dtype=float)
    if span.shape != (2,) or not np.isfinite(span).all() or span[1] <= span[0]:
        raise ValueError('t_span must give two finite increasing times')
    if not np.isscalar(max_step) or not np.isfinite(max_step) or max_step <= 0:
        raise ValueError('max_step must be positive and finite')
    events = np.asarray(event_times, dtype=float)
    if (events.ndim != 1 or not np.isfinite(events).all() or np.any(events <= span[0])
            or np.any(events >= span[1]) or np.any(np.diff(events) <= 0)):
        raise ValueError('event times must be strictly increasing and interior to t_span')
    return amounts.copy(), np.r_[span[0], events, span[1]], permeability


def integrate_midpoint(geometry, initial_amounts, t_span, max_step, event_times=(), *,
                       n_cells, cell_permeability, medium_permeability):
    """Integrate frozen-midpoint exchange, recording every segment and edge flux.

    The caller declares all event times. Each integration interval lies inside a
    single event segment; this prevents a frozen midpoint from straddling an event.
    It cannot correct inaccurate/missing event times or area estimates.
    ``transfers[k,i,j]`` is the signed amount transferred i -> j in interval k.
    """
    amounts, breaks, permeability = _preflight(initial_amounts, t_span, max_step,
        event_times, n_cells, cell_permeability, medium_permeability)
    times = [float(breaks[0])]
    states = [amounts.copy()]
    transfers, conductances, capacities, areas = [], [], [], []
    for start, end in zip(breaks[:-1], breaks[1:]):
        count = max(1, math.ceil((end-start)/max_step))
        grid = np.linspace(start, end, count+1)
        for lo, hi in zip(grid[:-1], grid[1:]):
            midpoint = lo+(hi-lo)/2
            volumes, area, conductance = _geometry(geometry, midpoint, permeability)
            amounts, transfer = exchange_amounts_with_flux(amounts, volumes, conductance, hi-lo)
            transfers.append(transfer)
            capacities.append(volumes.copy())
            areas.append(area.copy())
            conductances.append(conductance.copy())
            times.append(float(hi))
            states.append(amounts.copy())
    return dict(times=np.asarray(times), amounts=np.asarray(states),
                transfers=np.asarray(transfers), conductances=np.asarray(conductances),
                capacities=np.asarray(capacities), areas=np.asarray(areas), event_times=breaks[1:-1].copy())


def integrate_radau(geometry, initial_amounts, t_span, max_step, event_times=(), *,
                    n_cells, cell_permeability, medium_permeability, rtol=1e-11, atol=1e-13,
                    observation_times=None):
    """Independent continuous-time Radau reference on declared event segments.

    Pair transfers are integrated as augmented states. Endpoint evaluations are
    taken just inside each segment, avoiding ambiguity in discontinuous callbacks.
    Optional strictly increasing observation times may include event times. The
    observed amounts there are continuous; no contact status is inferred.
    """
    amounts, breaks, permeability = _preflight(initial_amounts, t_span, max_step,
        event_times, n_cells, cell_permeability, medium_permeability)
    if not np.isfinite(rtol) or not np.isfinite(atol) or rtol <= 0 or atol <= 0:
        raise ValueError('solver tolerances must be positive and finite')
    if observation_times is not None:
        observations = np.asarray(observation_times, dtype=float)
        if (observations.ndim != 1 or not np.isfinite(observations).all()
                or np.any(observations < breaks[0]) or np.any(observations > breaks[-1])
                or np.any(np.diff(observations) <= 0)):
            raise ValueError('observation times must be strictly increasing and within t_span')
        observed_amounts = np.empty((len(observations), len(amounts)))
        observed_amounts[observations == breaks[0]] = amounts
    n = len(amounts)
    y = np.r_[amounts, np.zeros(n*n)]
    states = [amounts.copy()]
    transfers = []
    for start, end in zip(breaks[:-1], breaks[1:]):
        # Map endpoints to their one-sided values; interior calls are unchanged.
        def rhs(time, state):
            probe = min(max(time, np.nextafter(start, end)), np.nextafter(end, start))
            volumes, _, conductance = _geometry(geometry, probe, permeability)
            concentration = state[:n]/volumes
            flux = conductance*(concentration[:, None]-concentration[None, :])
            return np.r_[-flux.sum(axis=1), flux.ravel()]
        prior = y[n:].copy()
        result = solve_ivp(rhs, (start, end), y, method='Radau', rtol=rtol, atol=atol,
                           max_step=max_step, dense_output=observation_times is not None)
        if not result.success or not np.isfinite(result.y).all():
            raise RuntimeError('Radau exchange integration failed: '+result.message)
        if observation_times is not None:
            selected = (observations > start) & (observations <= end)
            if np.any(selected):
                observed_amounts[selected] = result.sol(observations[selected])[:n].T
        y = result.y[:, -1].copy()
        states.append(y[:n].copy())
        transfers.append((y[n:]-prior).reshape(n, n))
    output = dict(times=breaks.copy(), amounts=np.asarray(states), transfers=np.asarray(transfers),
                  event_times=breaks[1:-1].copy())
    if observation_times is not None:
        output.update(observed_times=observations.copy(), observed_amounts=observed_amounts)
    return output
