"""Unit tests for the axisymmetric Stokes solver and the opening-contact runner.

Solver tests use exact solutions without a lens.  Lens tests use a coarse grid and a film
thickness (1/4) that is not part of the registered study, and assert only conservation,
linearity and geometry, never a conductance value.  Scoring tests use synthetic rows."""
import numpy as np
import pytest

from benchmarks import blastocyst_opening_contact_stokes as oc


def test_pipe_flow_converges_at_second_order():
    e8, e16, e32 = (oc.verify_pipe(n)['relative_error'] for n in (8, 16, 32))
    assert e32 < 0.01
    assert 3.5 < e8 / e16 < 4.5 and 3.5 < e16 / e32 < 4.5


def test_disc_flow_matches_exact_solution():
    coarse, fine = oc.verify_discs(320), oc.verify_discs(640)
    assert coarse['cells_across_film'] == 10 and fine['cells_across_film'] == 20
    assert fine['relative_error'] < 0.01 and fine['pressure_profile_error'] < 0.01
    assert 3.0 < coarse['relative_error'] / fine['relative_error'] < 5.0
    assert fine['mass_balance'] < 1e-10 and fine['residual'] < 1e-10


def test_verification_gates_pass():
    v = oc.verification()
    assert v['passed'] and set(v['gates']) == {'V1', 'V2', 'V3', 'V4'}


def test_closed_box_with_no_drive_is_at_rest():
    fluid = np.ones((6, 5), bool)
    sol = oc.solve_stokes(fluid, 0.1, bottom='wall', top='wall', outer='port')
    assert np.allclose(sol['u'], 0.0) and np.allclose(sol['w'], 0.0) and np.allclose(sol['p'], 0.0)


def test_lens_geometry_volume_inflow_and_drive():
    a, film, theta, n = 0.5, 0.25, 60.0, 64
    fluid, cap, pu, pw, info = oc.lens_geometry(a, film, theta, n)
    d = info['d']
    r_c = (np.arange(fluid.shape[0]) + 0.5) * d
    r_f = np.arange(fluid.shape[0] + 1) * d
    height = a * np.tan(np.deg2rad(theta) / 2)
    cap_volume = 2 * np.pi * d * d * (r_c[:, None] * cap).sum()
    assert cap_volume == pytest.approx(np.pi * height * (3 * a * a + height * height) / 6, rel=0.05)
    assert info['lens_volume'] == pytest.approx(2 * np.pi * height * (3 * a * a + height * height) / 6)
    assert info['cells_across_film'] == 16
    assert fluid[:, :8].all() and not fluid[-1, 8:].any()          # film reaches the rim, cap does not
    inflow = -2 * np.pi * d * ((r_f[:, None] * pu).sum() + (r_c[:, None] * pw).sum())
    assert inflow == pytest.approx(np.pi * (a * a + height * height), rel=0.03)   # unit velocity x cap area
    _, _, pu_a, pw_a, _ = oc.lens_geometry(a, film, theta, n, drive='apex')
    assert np.count_nonzero(pw_a) < np.count_nonzero(pw) and np.count_nonzero(pw_a) > 0
    assert not pu_a[int(0.3 * a / d):].any()
    f_c, *_, info_c = oc.lens_geometry(a, film, theta, n, chamber=True)
    assert info_c['n_r'] == int(1.5 * n) and f_c[-1, :int(4 * film / d)].all() and not f_c[-1, int(4 * film / d):].any()


def test_lens_geometry_rejects_unaligned_film():
    with pytest.raises(ValueError):
        oc.lens_geometry(0.5, 1 / 32, 60.0, 40)
    with pytest.raises(ValueError):
        oc.lens_geometry(0.5, 0.25, 60.0, 64, drive='other')


def test_lens_solve_conserves_water_and_is_linear():
    a, film, theta, n = 0.5, 0.25, 60.0, 64
    fluid, cap, pu, pw, info = oc.lens_geometry(a, film, theta, n)
    one = oc.solve_stokes(fluid, info['d'], presc_u=pu, presc_w=pw)
    two = oc.solve_stokes(fluid, info['d'], presc_u=2 * pu, presc_w=2 * pw)
    q_out = oc.radial_flux(one, info['n_r'])
    q_mid = oc.radial_flux(one, int(0.75 * n))
    assert q_out > 0 and q_mid == pytest.approx(q_out, rel=1e-9)
    assert one['residual'] < 1e-9 and one['max_divergence'] < 1e-9 * q_out / info['d']
    assert np.allclose(two['p'][fluid], 2 * one['p'][fluid], rtol=1e-8)
    assert one['p'][cap].min() > 0 and np.nanmax(one['p'][-1]) < one['p'][cap].min()   # pressure falls to the rim
    r = oc.lens_conductance(a, film, theta, n)
    assert r['mass_balance'] < 1e-9 and r['conductance'] > 0 and np.isfinite(r['over_lubrication'])


def test_tasks_cover_the_protocol():
    t = oc.tasks()
    assert len(t) == 130 and len({oc.key(x[0], x[1], x[2], x[3]) for x in t}) == 130
    assert sum(x[0] == 'A' for x in t) == 90 and sum(x[0] == 'B' for x in t) == 30 and sum(x[0] == 'C' for x in t) == 10
    assert oc.PRIMARY == (1 / 32, 60.0) and oc.GRID_FINE == 2 * oc.GRID_PRIMARY
    for film in oc.FILMS:                                           # every film is a whole number of cells
        assert (film * oc.GRID_PRIMARY / 2) == int(film * oc.GRID_PRIMARY / 2)
    assert set(oc.FORECASTS) == {f'H{i}' for i in range(1, 10)}


def test_effective_exponent_of_the_lubrication_law():
    a = np.array(oc.FOOTPRINTS)
    m = oc.effective_exponents(dict(zip(a, 1 / np.log(1 / a))))
    assert set(m) == set(a[1:-1])
    assert m[0.5] == pytest.approx(1 / (3 * np.log(2)), rel=0.03)
    assert m[0.2] < m[0.5] < m[0.8]


def _rows(g_of, qualified=lambda k: True, nonuniformity=0.01, apex=1.0, rim=1.0):
    rows = {}
    for arm, a, film, theta, drive, chamber in oc.tasks():
        k = oc.key(arm, a, film, theta)
        g = g_of(a, film, theta) * (apex if arm == 'B' else rim if arm == 'C' else 1.0)
        lub = np.pi * film ** 3 / (6 * np.log(1 / a))
        rows[k] = dict(key=k, qualified=qualified(k),
                       fine_grid=dict(conductance=g, over_lubrication=g / lub, pressure_nonuniformity=nonuniformity))
    return rows


def _lub(a, film, theta):
    return np.pi * film ** 3 / (6 * np.log(1 / a))


def test_score_on_exact_lubrication_rows():
    sc = oc.score(_rows(_lub))
    out = {k: v['outcome'] for k, v in sc['forecasts'].items()}
    assert out == dict(H1=True, H2=True, H3=True, H4=True, H5=True, H6=False, H7=True, H8=True, H9=True)
    assert sc['n_scored'] == 9 and sc['n_qualified'] == 130
    assert all(v == pytest.approx(3.0) for v in sc['film_exponent_thin'].values())
    assert all(v == pytest.approx(np.log(10) / np.log(1 / 0.9)) for v in sc['total_gain'].values())


def test_score_misses_and_voids():
    steep = lambda a, film, theta: film ** 2.2 * a ** 7.0
    sc = oc.score(_rows(steep, nonuniformity=0.2, apex=1.2, rim=1.3))
    out = {k: v['outcome'] for k, v in sc['forecasts'].items()}
    assert out == dict(H1=False, H2=False, H3=False, H4=False, H5=False, H6=True, H7=False, H8=False, H9=False)
    bad = oc.key('A', 0.50, 1 / 32, 60.0)
    sc = oc.score(_rows(_lub, qualified=lambda k: k != bad))
    out = {k: v['outcome'] for k, v in sc['forecasts'].items()}
    assert out['H1'] is None and out['H2'] is None and out['H5'] is None and out['H7'] is None and out['H8'] is None
    assert out['H4'] is True and sc['n_qualified'] == 129
    sc = oc.score(_rows(_lub, qualified=lambda k: False))
    assert sc['n_scored'] == 0 and sc['brier'] is None
