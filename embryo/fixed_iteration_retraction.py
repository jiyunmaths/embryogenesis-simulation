"""Bounded two-update volume projection for near-constraint trial meshes.

This candidate is not used by the production solver and has no global basin
guarantee. In particular it makes no residual-based iteration decision.
"""
import numpy as np
from scipy.sparse.linalg import splu


def retract_two_updates(model, vertices):
    start = model._vertices(vertices).copy()
    if not np.isfinite(start).all() or not model.quality(start)['passed']:
        raise FloatingPointError('invalid input mesh')
    result = start.copy()
    corrections = []
    for _ in range(2):
        volumes, gradients = model.volumes_and_gradients(result)
        if not np.isfinite(volumes).all() or not np.isfinite(gradients).all():
            raise FloatingPointError('nonfinite volume or gradient')
        lu = splu(model.metric_matrix(result))
        inv_g = np.asarray([lu.solve(g) for g in gradients])
        gram = np.einsum('kij,lij->kl', gradients, inv_g)
        update = -np.einsum('k,kij->ij', np.linalg.solve(gram, volumes-model.target_volumes), inv_g)
        if not np.isfinite(update).all():
            raise FloatingPointError('nonfinite Newton update')
        result = result + update
        if not model.quality(result)['passed']:
            raise FloatingPointError('Newton update failed mesh quality')
        corrections.append(float(np.linalg.norm(update)))
    volumes, _ = model.volumes_and_gradients(result)
    error = float(np.max(np.abs(volumes-model.target_volumes)/model.target_volumes))
    if not np.isfinite(error) or error > model.volume_tolerance:
        raise FloatingPointError('fixed Newton updates did not reach volume tolerance')
    return result, {'iterations': 2, 'update_norms': corrections, 'volume_error': error}
