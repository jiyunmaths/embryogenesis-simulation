"""Canonical dense-output batching for the retained common-input experiment.

SciPy dense interpolation can round cumulative budget channels differently when
the query matrix width changes. Evaluate the original observation grid in its
original batches; use denser queries only between those observations. This is
an output-sampling adapter, with no change to integration or source data.
"""
from pathlib import Path

import numpy as np

from . import regulatory_response as source
from .common_ligand import read, worker as original_worker
from .frozen_assays import write


def canonical_samples(interpolant, dense_times, original_times):
    dense_times = np.asarray(dense_times)
    original_times = np.asarray(original_times)
    stride = (len(dense_times)-1)//(len(original_times)-1)
    if stride < 1 or not np.array_equal(dense_times[::stride], original_times):
        raise ValueError('Original observations must be an exact subset')
    dense = interpolant(dense_times)
    canonical = interpolant(original_times)
    discrepancy = float(np.max(abs(dense[:, ::stride]-canonical)/np.maximum(1., abs(canonical))))
    if not np.isfinite(discrepancy) or discrepancy >= 1e-13:
        raise ValueError('Dense batching difference exceeds roundoff guard')
    # Both values are freshly evaluated from the same unchanged interpolant.
    # No stored trajectory is used to repair the output.
    dense[:, ::stride] = canonical
    return dense, discrepancy


def worker(arguments):
    root, job = arguments
    root = Path(root); protocol = read(root/'protocol.json')
    config = protocol['source_config']
    times = np.linspace(0., config['duration'], round(config['duration']/config['interval'])+1)
    original_solver = source.solve_ivp; batching = []
    def solver(*args, **kwargs):
        sol = original_solver(*args, **kwargs)
        interpolation = sol.sol
        def sample(queries):
            values, difference = canonical_samples(interpolation, queries, times)
            batching.append(dict(relative_roundoff=difference, method=kwargs['method'],
                                 rtol=kwargs['rtol'], original_samples=len(times), dense_samples=len(queries)))
            return values
        sol.sol = sample
        return sol
    source.solve_ivp = solver
    try:
        result = original_worker(arguments)
    finally:
        source.solve_ivp = original_solver
    result['canonical_sampling'] = batching
    write(root/'cases'/(job['key']+'.json'), result)
    return result
