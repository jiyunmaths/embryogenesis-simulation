"""Conservative, explicitly timed perturbations of regulatory amounts."""
import numpy as np


def redistribute_first_daughters(state, ids, children, epsilon):
    """Move epsilon times the daughters' mean N amount from side 1 to side 0.

    State is [N amounts, G amounts, ligand amounts, three budget integrals].
    Apply once after the ordinary first-division map, never in place of it.
    """
    state = np.asarray(state)
    if (state.dtype != np.float64 or state.shape != (9,) or len(ids) != 2
            or len(set(ids)) != 2 or len(children) != 2 or set(ids) != set(children)
            or not np.isfinite(state).all() or np.any(state[:6] <= 0)
            or not np.isfinite(epsilon) or not 0 <= epsilon < 1):
        raise ValueError('Two positive first-daughter states and 0 <= epsilon < 1 required')
    plus, minus = ids.index(children[0]), ids.index(children[1])
    delta = float(epsilon * (state[plus] + state[minus]) / 2)
    if delta >= state[minus]:
        raise ValueError('Redistribution would exhaust the donor')
    after = state.copy()
    after[plus] += delta
    after[minus] -= delta
    error = float(abs(after[:2].sum() - state[:2].sum()) / max(1., state[:2].sum()))
    if error > 1e-14:
        raise FloatingPointError('Redistribution changed the total N amount')
    return after, dict(epsilon=float(epsilon), delta=delta, plus_id=int(children[0]),
        minus_id=int(children[1]), relative_N_changes=(after[:2]/state[:2]-1).tolist(),
        conservation_error=error, before=state.tolist(), after=after.tolist())
