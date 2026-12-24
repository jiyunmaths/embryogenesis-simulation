"""Exact quadrant constraints, not a fitted classifier or activity calibration.

NANOG is column 0 and GATA6 column 1. A channel is high exactly when its
value exceeds its cut; equality is low. Bounds are represented without
midpoint arithmetic, including the two unbounded cut intervals.
"""
from collections import Counter
import math

import numpy as np


CLASSES = ("EPI", "PRE", "DP", "DN")
BITS = {"EPI": (True, False), "PRE": (False, True),
        "DP": (True, True), "DN": (False, False)}
LABEL = {value: key for key, value in BITS.items()}


def _points(points):
    try:
        array = np.asarray(points, dtype=float)
    except (TypeError, ValueError, OverflowError) as error:
        raise ValueError("Expected finite two-channel points") from error
    if array.ndim != 2 or array.shape[0] == 0 or array.shape[1] != 2:
        raise ValueError("Expected nonempty (n, 2) points")
    if not np.isfinite(array).all():
        raise ValueError("Expected finite points")
    return array


def _pair(values, name):
    try:
        pair = np.asarray(values, dtype=float)
    except (TypeError, ValueError, OverflowError) as error:
        raise ValueError(f"Expected finite {name}") from error
    if pair.shape != (2,) or not np.isfinite(pair).all():
        raise ValueError(f"Expected two finite {name}")
    return pair


def classify_quadrants(points, cuts):
    """Apply declared cuts without fitting them; high means strictly greater."""
    high = _points(points) > _pair(cuts, "cuts")
    return [LABEL[tuple(row)] for row in high]


def cut_feasibility(points, labels):
    """Reconstruct whether any common pair of cuts gives the supplied labels.

    Each channel requires max(low) <= cut < min(high). A two-sided signed
    margin is min(high)-max(low); zero is infeasible because the upper bound
    is excluded. Missing sides have null bounds and null margins, not a
    fabricated numerical cut. Witness indices address the input rows.
    """
    array = _points(points)
    try:
        labels = list(labels)
    except TypeError as error:
        raise ValueError("Expected one known label per point") from error
    if len(labels) != len(array) or any(not isinstance(x, str) or x not in BITS for x in labels):
        raise ValueError("Expected one known label per point")
    channels = []
    for channel, name in enumerate(("N", "G")):
        highs = [i for i, label in enumerate(labels) if BITS[label][channel]]
        lows = [i for i, label in enumerate(labels) if not BITS[label][channel]]
        low_row = max(lows, key=lambda i: array[i, channel]) if lows else None
        high_row = min(highs, key=lambda i: array[i, channel]) if highs else None
        lower = float(array[low_row, channel]) if lows else None
        upper = float(array[high_row, channel]) if highs else None
        feasible = lower is None or upper is None or lower < upper
        # Subtraction is diagnostic only: feasibility uses exact comparisons.
        margin = upper - lower if lower is not None and upper is not None else None
        if margin is not None and not math.isfinite(margin):
            margin = None
        witness = None if feasible else {"low_row": low_row, "high_row": high_row,
                                         "low_value": lower, "high_value": upper}
        channels.append(dict(channel=name, feasible=bool(feasible),
                             lower_inclusive=lower, upper_exclusive=upper,
                             signed_margin=margin, low_extremum_row=low_row,
                             high_extremum_row=high_row, conflict_witness=witness))
    return dict(feasible=all(x["feasible"] for x in channels), channels=channels,
                rows=len(array), interpretation="Fixed-label reconstruction only; no predictive or calibration claim")


rectangle_feasibility = cut_feasibility


def enumerate_quadrants(points):
    """Enumerate every finite-cut classification via exact unique-value ranks.

    For k=0 all observed points are high: cut < minimum. For k>0 the cut
    is at least unique[k-1] and below unique[k], or is unbounded above at
    k=len(unique). This includes equality-at-maximum, where all are low.
    No midpoint is formed; tied values can never be separated.
    """
    array = _points(points)
    unique = [np.unique(array[:, j]) for j in range(2)]
    rank = [np.searchsorted(unique[j], array[:, j]) for j in range(2)]
    groups = {}
    for npos in range(len(unique[0]) + 1):
        for gpos in range(len(unique[1]) + 1):
            counts = Counter(LABEL[(bool(n >= npos), bool(g >= gpos))]
                             for n, g in zip(rank[0], rank[1]))
            key = tuple(counts[label] for label in CLASSES)
            groups.setdefault(key, []).append([npos, gpos])
    intervals = []
    for values in unique:
        intervals.append([dict(position=k,
                               lower_inclusive=float(values[k-1]) if k else None,
                               upper_exclusive=float(values[k]) if k < len(values) else None)
                          for k in range(len(values) + 1)])
    combinations = [dict(counts=dict(zip(CLASSES, key)),
                         support=[label for label, count in zip(CLASSES, key) if count],
                         cut_positions=positions)
                    for key, positions in sorted(groups.items())]
    return dict(rows=len(array), channel_cut_intervals=intervals,
                channel_unique_counts=[len(values) for values in unique],
                cut_placement_count=(len(unique[0])+1)*(len(unique[1])+1),
                combinations=combinations,
                dp_dn_coexistence=any(x["counts"]["DP"] and x["counts"]["DN"] for x in combinations),
                interpretation="Attainable noiseless quadrants only; no model-unit calibration")


def reanchored_sigmoid_map(points, observed_cuts, latent_cuts, widths, alpha=10.):
    """Manufactured bounded maps preserving declared quadrant boundaries.

    Widths and latent cuts are supplied assumptions. They are never fitted
    or described as measured noise. Finite precision can saturate extreme
    values, so this helper is not an exact-arithmetic monotonicity theorem.
    """
    array = _points(points)
    observed = _pair(observed_cuts, "observed cuts")
    latent = _pair(latent_cuts, "latent cuts")
    widths = _pair(widths, "widths")
    if not math.isfinite(alpha) or alpha <= 0 or np.any(widths <= 0):
        raise ValueError("Positive finite alpha and widths required")
    if np.any(latent <= 0) or np.any(latent >= alpha):
        raise ValueError("Latent cuts must lie strictly inside (0, alpha)")
    argument = np.log(latent) - np.log(alpha-latent) + (array-observed)/widths
    mapped = np.empty_like(argument)
    positive = argument >= 0
    mapped[positive] = alpha/(1+np.exp(-argument[positive]))
    exp_argument = np.exp(argument[~positive])
    mapped[~positive] = alpha*exp_argument/(1+exp_argument)
    return mapped
