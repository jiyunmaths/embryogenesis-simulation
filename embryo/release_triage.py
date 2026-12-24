"""Release-interval triage for bonded contact paths.

Policy (see docs/study_reporting_and_event_screening.md):

* Intervals whose sampled reactions all exceed a predeclared ``near`` margin
  are labelled ``empirical_positive``. This is a sampled screen, not a proof
  that no zero lies between the samples.
* Intervals with any sample at or below ``near`` are ``near_release``. Only
  these get the stronger treatment: the caller re-integrates the interval in
  finer substeps and, if a sign change appears, bisects the discrete step
  length to bracket the zero of the end-of-step reaction.
* A bracket found this way is a root of the *chosen discrete integrator*,
  labelled ``numerical_bracket``. Nothing here is labelled ``certified``,
  because no continuous-time enclosure of the reaction is available.
"""

from __future__ import annotations

import math

EMPIRICAL_POSITIVE = "empirical_positive"
NEAR_RELEASE = "near_release"
SAMPLED_SIGN_CHANGE = "sampled_sign_change"
NUMERICAL_BRACKET = "numerical_bracket"
UNRESOLVED = "unresolved"


def classify(samples, near):
    """Classify one interval from its sampled reactions (start, stages, end)."""
    values = [float(v) for v in samples]
    if not values or near <= 0 or not all(math.isfinite(v) for v in values):
        raise ValueError("finite samples and a positive near margin are required")
    if values[0] <= 0:
        raise ValueError("interval must start bonded with positive reaction")
    if min(values[1:], default=values[0]) <= 0:
        return SAMPLED_SIGN_CHANGE
    if min(values) <= near:
        return NEAR_RELEASE
    return EMPIRICAL_POSITIVE


def first_sign_change(step, state, h, substeps):
    """Re-integrate one interval in ``substeps`` equal pieces.

    ``step(state, s)`` must return ``(new_state, end_reaction)`` for one step
    of length ``s`` from ``state``. Returns ``(k, start_state, reactions)``
    where ``k`` is the index of the first substep whose end reaction is
    nonpositive, or ``None`` if every substep end stays positive.
    """
    if substeps < 1 or h <= 0:
        raise ValueError("positive step and at least one substep required")
    reactions = []
    current = state
    for k in range(substeps):
        nxt, reaction = step(current, h/substeps)
        reactions.append(float(reaction))
        if reaction <= 0:
            return k, current, reactions
        current = nxt
    return None, current, reactions


def bisect_step(step, state, h, tolerance, max_iterations=200):
    """Bracket the discrete step length where the end reaction reaches zero.

    Requires a positive reaction at step 0 (the caller's bonded state) and a
    nonpositive end reaction at ``h``. Returns ``(low, high, low_reaction,
    high_reaction, iterations)`` with ``high - low <= tolerance``. A
    non-monotone end reaction is not excluded; the result is a bracket of one
    sign change of the discrete map, labelled ``numerical_bracket``.
    """
    low, high = 0.0, float(h)
    _, r_high = step(state, high)
    if r_high > 0:
        raise ValueError("no sign change at the full step")
    r_low = math.nan
    iterations = 0
    while high - low > tolerance:
        if iterations >= max_iterations:
            raise RuntimeError("bisection budget exhausted")
        mid = 0.5*(low + high)
        _, r_mid = step(state, mid)
        if r_mid > 0:
            low, r_low = mid, float(r_mid)
        else:
            high, r_high = mid, float(r_mid)
        iterations += 1
    return low, high, r_low, float(r_high), iterations
