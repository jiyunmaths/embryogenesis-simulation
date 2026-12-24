import gc
import itertools
import tracemalloc

import numpy as np

from embryo import numpy_leak_guard as guard


def same(a, b):
    return (a.shape == b.shape and a.dtype == b.dtype and a.flags.c_contiguous == b.flags.c_contiguous
            and a.flags.f_contiguous == b.flags.f_contiguous and a.tobytes(order='A') == b.tobytes(order='A'))


def test_bitwise_identical_to_numpy_eye():
    for N, M, k, dtype, order in itertools.product((0, 1, 2, 3, 5), (None, 0, 1, 3, 4, 7), range(-8, 9),
                                                   (float, np.float32, int, bool, complex), ('C', 'F')):
        assert same(guard.eye(N, M, k, dtype, order), guard._ORIGINAL_EYE(N, M, k, dtype, order)), (N, M, k, dtype, order)


def test_keywords_and_numpy_integers():
    assert same(guard.eye(np.int64(3), k=np.int32(1), dtype=np.float64), guard._ORIGINAL_EYE(3, k=1))
    assert same(guard.eye(4, device='cpu'), guard._ORIGINAL_EYE(4, device='cpu'))


def test_install_reaches_np_eye_and_identity():
    was = np.eye
    try:
        guard.install()
        assert guard.installed() and np.eye is guard.eye
        assert not guard.install()
        assert same(np.identity(3), guard._ORIGINAL_EYE(3))
    finally:
        np.eye = was


def test_retains_no_memory():
    for f in (guard.eye,):
        f(3)
        gc.collect(); tracemalloc.start(); a = tracemalloc.get_traced_memory()[0]
        for _ in range(5000):
            f(3)
        gc.collect(); b = tracemalloc.get_traced_memory()[0]; tracemalloc.stop()
        assert (b-a)/5000 < 8
