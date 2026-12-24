"""Fast tests of pocket bodies (embryo/pocket_body.py): a pocket as an extra compartment of the geometry.

They build a small eight-cell geometry directly; no live run is made here.
"""
import numpy as np
import pytest

from embryo import live_cavity as lc
from embryo import pocket_body as pb

ref = lc.ref


def model(**changes):
    return pb.BodyCavity(lc.LiveCavityParams.lens(body_fraction=.8, **changes))


def eight():
    """Eight equal cells on a cube inside the unstrained envelope."""
    sites = .45*lc.R0*np.array([[x, y, z] for x in (-1, 1) for y in (-1, 1) for z in (-1., 1.)])
    sites = sites+1e-3*np.random.default_rng(3).normal(size=sites.shape)
    normals, offsets, _ = lc.envelope(np.zeros((3, 3)), 0.)
    vols = np.full(8, 1/8)
    fit = lc.solve_geometry(sites, vols, normals, offsets)
    assert fit is not None
    return sites, vols, (normals, offsets), fit


def test_names_and_dispatch():
    assert pb.is_body(pb.body_name(3)) and not pb.is_body("0101")
    with pytest.raises(ValueError):
        pb.BodyCavity(lc.LiveCavityParams.lens())
    with pytest.raises(ValueError):
        lc.LiveCavity(lc.LiveCavityParams(body_fraction=.8))


def test_shares_put_body_water_in_bodies():
    m = model()
    m.body_water = np.array([.2, .1])
    vols = np.array([1., 3.])
    s = m.shares(vols, .5)
    assert s[:2].sum() == pytest.approx(1+pb.VUNIT*.5) and s[1] == pytest.approx(3*s[0])
    assert s[2:] == pytest.approx(pb.VUNIT*np.array([.2, .1]))


def test_body_enters_geometry_with_its_own_volume():
    sites, vols, bounds, fit = eight()
    m = model()
    m.cell_vols, m.dry, m.cell_rho = vols, float(fit["volumes"].sum()), np.zeros(8)
    water = .3
    ok = m.add_body(sites, fit, bounds, np.zeros(3), water, 0., sites[[0, 7]], 0., "test", (0, 7))
    assert ok and m.nb == 1 and m.body_ids == [0]
    full = m.full_fit
    total = full["volumes"].sum()
    assert full["volumes"][8]/total == pytest.approx(pb.VUNIT*water/(1+pb.VUNIT*water), rel=1e-6)
    assert full["walls"][8] <= 0. and (full["areas"][8, :8] > 0).sum() >= 3      # enclosed, touching cells
    view = pb.cell_view(full, 8)
    assert view["volumes"].shape == (8,) and view["areas"].shape == (8, 8)
    assert view["volumes"] == pytest.approx(np.full(8, view["volumes"].mean()), rel=1e-6)
    assert m.lens_pressure(np.zeros(4), None)[0] == pytest.approx(m.ambient_pa(water*m.water))


def test_body_at_the_surface_is_moved_inward_or_refused():
    sites, vols, bounds, fit = eight()
    m = model()
    m.cell_vols, m.dry, m.cell_rho = vols, float(fit["volumes"].sum()), np.zeros(8)
    ok = m.add_body(sites, fit, bounds, np.array([.98*fit["r_env"], 0., 0.]), .3, 0., sites[[4, 6]], 0., "test", (4, 6))
    if ok:
        assert m.full_fit["walls"][8] <= 0. and m.body_log[-1]["inward_steps"] > 0
    else:
        assert m.nb == 0 and m.full_fit is None and m.failed_promotions == 1


def test_drop_bodies_keeps_the_rest():
    m = model()
    m.body_sites, m.body_water, m.body_birth, m.body_ids = np.eye(3), np.array([1., 2., 3.]), np.array([1., 1., 1.]), [4, 5, 9]
    m.drop_bodies([True, False, True])
    assert m.body_ids == [4, 9] and m.body_water.tolist() == [1., 3.] and m.body_sites.shape == (2, 3)


def test_shell_envelope_law():
    assert lc.shell_pressure(0., 40., 400., 40000.) == pytest.approx(20.)            # 2 T0 / R
    # blastocyst size: radius 55 um -> strain 0.89, tension 36 mN/m, pressure 1.3 kPa
    water = 4*np.pi*(55.**3-40.**3)/3
    assert lc.shell_pressure(water, 40., 400., 40000.) == pytest.approx(2*(400+40000*((55/40)**2-1))/55)
    m = pb.BodyCavity(lc.LiveCavityParams.lens(body_fraction=.8, envelope_law="shell"))
    assert 20. < m.ambient_pa(3000.) < 40.                                            # 3 pL of cavity water
    spring = pb.BodyCavity(lc.LiveCavityParams.lens(body_fraction=.8))
    assert spring.ambient_pa(3000.) > 10*m.ambient_pa(3000.)
