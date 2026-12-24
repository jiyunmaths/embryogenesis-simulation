"""Fixed-phase volume-retracted projected explicit midpoint step."""
import numpy as np


def bonded_midpoint_step(model, x, t, h, load):
    """Return one bonded step and all information needed for reconstruction.

    This routine does not detect or cross phase events. The caller must reject
    a nonpositive or unclassifiable contact reaction; sampled positivity alone
    cannot exclude an event between the samples.
    """
    start = model.solve(x, 0., load(t), True)
    midpoint, half_retraction = model.model.retract_volumes(
        x + .5*h*start['velocity'][:-1].reshape(x.shape))
    mid = model.solve(midpoint, 0., load(t+.5*h), True)
    end, full_retraction = model.model.retract_volumes(
        x + h*mid['velocity'][:-1].reshape(x.shape))
    work = load(t+.5*h)*float(np.sum(model.b*(end-x)))
    dissipation = h*mid['dissipation']
    return end, midpoint, start, mid, half_retraction, full_retraction, work, dissipation
