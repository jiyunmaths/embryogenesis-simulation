import itertools
import json
from pathlib import Path

import numpy as np

from embryo.receptor_variants import ReceptorVariantCircuit
from embryo.tristable import TristableCircuit

ROOT = Path(__file__).resolve().parents[1]
P = json.loads((ROOT/'docs/fresh_identity_protocol.json').read_text())['parameters']
REF = (1.6747, 0.7509)
STATES = [np.array([1.6747, 0.7509, 3.0, 0.3]), np.array([2.0, 0.05, 4.8, 0.6]),
          np.array([0.1, 2.0, 0.6, 0.05]), np.array([1.0, 1.0, 2.0, 0.5])]
VARIANTS = list(itertools.product((True, False), (True, False)))


def fd_jacobian(c, x, s, h=1e-7):
    J = np.zeros((4, 4))
    for k in range(4):
        e = np.zeros(4); e[k] = h
        J[:, k] = (c.rhs(x+e, s)-c.rhs(x-e, s))/(2*h)
    return J


def test_published_law_is_reproduced():
    base = TristableCircuit(P, .066)
    v = ReceptorVariantCircuit(P, .066, REF)
    for x in STATES:
        assert np.array_equal(v.rhs(x), base.rhs(x))
        assert np.allclose(v.jacobian(x), base.jacobian(x), rtol=0, atol=1e-14)


def test_all_variants_agree_at_reference():
    base = TristableCircuit(P, .066)
    x = np.array([REF[0], REF[1], 3.1, 0.4])
    for g, n in VARIANTS:
        v = ReceptorVariantCircuit(P, .066, REF, g, n)
        assert np.allclose(v.rhs(x), base.rhs(x), rtol=0, atol=1e-15)


def test_jacobians_match_finite_differences():
    for (g, n), k in itertools.product(VARIANTS, (1., .3, 0.)):
        v = ReceptorVariantCircuit(P, .066, REF, g, n, erk_scale=k)
        for x in STATES:
            assert np.allclose(v.jacobian(x), fd_jacobian(v, x, .066), rtol=1e-6, atol=1e-7), (g, n, k, x)
            hs = 1e-7
            fd = (v.rhs(x, .066+hs)-v.rhs(x, .066-hs))/(2*hs)
            assert np.allclose(v.signal_derivative(x, .066), fd, rtol=1e-6, atol=1e-8)


def test_fixed_terms_ignore_state():
    v = ReceptorVariantCircuit(P, .066, REF, False, False)
    assert v.receptor_production(0.1, 2.0) == v.receptor_production(2.0, 0.05)
    w = ReceptorVariantCircuit(P, .066, REF, True, False)
    assert w.receptor_production(2.0, 0.05) == w.receptor_production(2.0, 1.5)
