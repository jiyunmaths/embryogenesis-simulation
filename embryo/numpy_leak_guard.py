"""Leak-free replacement for numpy.eye under numpy 2.4.0.

numpy 2.4.0 as installed here retains about 2.7 kB of Python heap for every
``a.flat[slice] = scalar`` assignment. ``numpy.eye`` uses exactly that
assignment, and the contact-path solvers call ``np.eye`` for their local mass
matrices on every solve, so long runs leak roughly 47 kB per step
(centroid-remesh-release-v3, F2 1/1024 died at the 6 GiB limit).

``install()`` replaces ``numpy.eye`` with a version that writes the diagonal
by integer-array indexing. The result is bitwise identical (same shape, dtype,
memory order and values) for every argument combination numpy accepts on the
CPU; ``like=`` or a non-CPU ``device`` fall back to the original. Every call
site in this project looks up ``np.eye`` at call time, so installing it at
process start reaches them without editing any module.

It patches only ``numpy.eye`` (``numpy.identity`` calls it). It does not patch
``numpy.fill_diagonal``, which uses the same flat assignment but is not on the
contact path.
"""
import operator

import numpy as np

_ORIGINAL_EYE = np.eye


def eye(N, M=None, k=0, dtype=float, order='C', *, device=None, like=None):
    if like is not None or device not in (None, 'cpu'):
        return _ORIGINAL_EYE(N, M, k, dtype, order, device=device, like=like)
    N = operator.index(N)
    M = N if M is None else operator.index(M)
    k = operator.index(k)
    m = np.zeros((N, M), dtype=dtype, order=order)
    r0, c0 = max(-k, 0), max(k, 0)
    n = min(N-r0, M-c0)
    if n > 0:
        i = np.arange(n)
        m[r0+i, c0+i] = 1
    return m


def install():
    """Replace numpy.eye process-wide. Idempotent; returns True if it was installed by this call."""
    if np.eye is eye:
        return False
    np.eye = eye
    return True


def installed():
    return np.eye is eye
