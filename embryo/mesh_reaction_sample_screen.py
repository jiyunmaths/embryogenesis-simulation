"""Sampled triage only: never a continuous event certificate."""
import numpy as np
from embryo.contact_event_certification import screen_downward_event


def screen_samples(t0, t1, start, stage, end, *, near=1e-6, monotonic_tol=1e-8):
    v = np.asarray([start, stage, end], dtype=float)
    if not np.isfinite(v).all() or not np.isfinite([t0, t1]).all() or t0 >= t1 or near < 0 or monotonic_tol < 0:
        raise ValueError('invalid sampled reaction')
    result = screen_downward_event(lambda _: float('nan'), float(t0), float(t1), None)
    return {'sampled_positive': bool(np.all(v > near)),
            'near_zero': bool(np.any(np.abs(v) <= near)),
            'negative': bool(np.any(v < -near)),
            'sign_change': bool(any((a > near and b < -near) or (a < -near and b > near)
                                    for a, b in zip(v[:-1], v[1:]))),
            'nonmonotone': bool(stage < min(start, end)-monotonic_tol or stage > max(start, end)+monotonic_tol),
            'status': result.status, 'reason': result.reason}
