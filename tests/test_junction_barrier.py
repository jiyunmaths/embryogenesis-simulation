from itertools import combinations, permutations
import numpy as np
import pytest
from embryo import junction_barrier as b
from embryo import junction_diagnostics as d
from embryo import interface_contact_reference as ref
from embryo import moving_junction as m


def mixed():
    rng = np.random.default_rng(4831)
    u = rng.uniform(.1, .9, (4, 7, 8))
    return u / u.sum(0)


def test_unconstrained_and_simplex_energy_derivatives():
    u = mixed(); rng = np.random.default_rng(905)
    for tangent in [False, True]:
        v = rng.normal(size=u.shape)
        if tangent:
            v -= v.mean(0)
        _, force = b.energy_force(u, m.tensions(), .02, .03, 3)
        eps = 1e-6
        numeric = (b.energy_force(u+eps*v, m.tensions(), .02, .03, 3)[0]
                   - b.energy_force(u-eps*v, m.tensions(), .02, .03, 3)[0])/(2*eps)
        assert numeric == pytest.approx(np.sum(v*force)*.02**2, abs=2e-8, rel=2e-8)


def test_permutation_invariance():
    u = mixed(); s = m.tensions()
    energy, force = b.energy_force(u, s, .02, .03, 3)
    for perm in permutations(range(4)):
        p = list(perm)
        ep, fp = b.energy_force(u[p], s[np.ix_(p,p)], .02, .03, 3)
        assert ep == pytest.approx(energy, abs=2e-13)
        np.testing.assert_allclose(fp, force[p], atol=2e-12, rtol=1e-13)


def test_binary_energy_and_all_forces_are_unchanged():
    for pair in combinations(range(4), 2):
        for dx in [.02, .01]:
            u = ref.planar(m.tensions(), pair, dx)
            e0, f0 = ref.energy_force(u, m.tensions(), dx, .03)
            for strength in [0, .1, .3, 1, 3, 10, 30]:
                e, f = b.energy_force(u, m.tensions(), dx, .03, strength)
                assert e == e0
                np.testing.assert_array_equal(f, f0)


def test_ternary_energy_and_active_motion_unchanged():
    u = mixed(); u[3] = 0; u[:3] /= u[:3].sum(0)
    e0, f0 = ref.energy_force(u, m.tensions(), .02, .03)
    e, f = b.energy_force(u, m.tensions(), .02, .03, 3)
    assert e == e0
    np.testing.assert_array_equal(f[:3], f0[:3])
    assert np.all(f[3] > f0[3])
    np.testing.assert_array_equal(ref.rate(u, f), ref.rate(u, f0))


def test_insertion_polynomial_and_one_sided_force():
    u = mixed(); u[3] = 0; u[:3] /= u[:3].sum(0)
    q = np.linspace(.1, .8, 56).reshape(7, 8)
    _, force = b.energy_force(u, m.tensions(), .02, .03, 3)
    slope, growth = b.local_response(u, force)
    e0 = b.energy_force(u, m.tensions(), .02, .03, 3)[0]
    eta = 1e-6
    v = d.insertion(u, q, eta)
    e, f = b.energy_force(v, m.tensions(), .02, .03, 3)
    e2 = b.energy_force(d.insertion(u, q, 2*eta), m.tensions(), .02, .03, 3)[0]
    assert (-3*e0+4*e-e2)/(2*eta) == pytest.approx(np.sum(q*slope)*.02**2, abs=2e-8)
    added = b.correction(v, m.tensions(), .02, .03, 3)[0]
    polynomial = b.insertion_polynomial(u, q, eta, m.tensions(), .02, .03, 3)
    assert added == pytest.approx(polynomial, rel=2e-15)
    np.testing.assert_allclose(ref.rate(v, f)[3]/eta, q*growth, atol=.01, rtol=1e-4)


def test_mobility_remains_dissipative_and_conservative():
    u = mixed(); _, force = b.energy_force(u, m.tensions(), .02, .03, 3)
    v = ref.rate(u, force)
    np.testing.assert_allclose(v.sum(0), 0, atol=2e-13)
    expected = 0.
    for i, j in combinations(range(4), 2):
        mobility = u[i]*u[j]/((1-u[i])*(1-u[j]))
        expected -= np.sum(mobility*(force[i]-force[j])**2)*.02**2
    actual = np.sum(force*v)*.02**2
    assert actual < 0
    assert actual == pytest.approx(expected, rel=1e-14)


def test_product_bound_and_invalid_parameters():
    u = np.full((4, 3), .25)
    e, _ = b.correction(u, m.tensions(), .02, .03, 1)
    assert e == pytest.approx(b.prefactor(m.tensions(), .03, 1)*3*.02/256)
    for strength in [-1, np.inf, np.nan]:
        with pytest.raises(ValueError):
            b.correction(u, m.tensions(), .02, .03, strength)
    with pytest.raises(ValueError):
        b.correction(u, np.ones((3,3))-np.eye(3), .02, .03, 1)


def test_screen_cannot_promote_broad_success_over_local_failure():
    import importlib.util
    from pathlib import Path
    path = Path(__file__).resolve().parents[1]/'archive/study-runs/2026-11-08-junction-barrier/run.py'
    spec = importlib.util.spec_from_file_location('barrier_screen', path)
    runner = importlib.util.module_from_spec(spec); spec.loader.exec_module(runner)
    broad = [dict(broad_pass=True) for _ in range(24)]
    removal = [dict(energy_change=-1e-4) for _ in range(4)]
    controls = [dict(exact_energy=True,exact_force=True) for _ in range(12)]
    local = [dict(probe=dict(derivative_verified=True,polynomial_verified=True),
                  minimum_slope_density=1.,localized_failure=False) for _ in range(12)]
    assert runner.decision(broad,removal,controls,local)['eligible_for_moving_registration']
    local[0]['minimum_slope_density']=-.1
    local[0]['localized_failure']=True
    result=runner.decision(broad,removal,controls,local)
    assert result['broad_probe_pass'] and not result['eligible_for_moving_registration']
    local[0]['localized_failure']=False  # An unresolved negative density still blocks.
    assert not runner.decision(broad,removal,controls,local)['eligible_for_moving_registration']
    local[0]['minimum_slope_density']=1.
    assert not runner.decision(broad[:-1],removal,controls,local)['eligible_for_moving_registration']
