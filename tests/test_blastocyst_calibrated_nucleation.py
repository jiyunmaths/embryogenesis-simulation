"""Fast tests of the calibrated-nucleation network solver and scoring (no model run)."""
import numpy as np
import pytest

from benchmarks import blastocyst_calibrated_nucleation as cn


def ring(n=12):
    edge = np.array([(i, (i + 1) % n) for i in range(n)])
    return edge


def test_uncoupled_limit_opens_by_threshold_over_source():
    n = 8
    rng = np.random.default_rng(1)
    k, source, theta = np.ones(n), rng.uniform(.4, 1., n), rng.uniform(.8, 1.2, n)
    events = cn.nucleate(k, np.full(n, 1e-12), ring(n), source, theta, phi=.1, pi_max=1e9)
    assert [e[1] for e in events] == list(np.argsort(theta / source))
    np.testing.assert_allclose([e[0] for e in events], np.sort(theta / source), rtol=1e-8)


def test_strong_coupling_opens_lowest_threshold_first_and_then_inhibits():
    n = 12
    k, source = np.ones(n), np.ones(n)
    theta = np.linspace(1., 1.1, n)
    events = cn.nucleate(k, np.full(n, 1e6), ring(n), source, theta, phi=.1, pi_max=4.)
    assert events[0][1] == 0 and events[0][0] == pytest.approx(1., rel=1e-4)
    assert len(events) == 1                                   # the sink holds every other contact down
    weak = cn.nucleate(k, np.full(n, 1e-9), ring(n), source, theta, phi=.1, pi_max=4.)
    assert len(weak) == n


def test_event_levels_match_a_direct_solve_and_conserve_water():
    n = 10
    rng = np.random.default_rng(3)
    k, g = rng.uniform(.5, 2., n), rng.uniform(.1, 3., n)
    source, theta = rng.uniform(.3, 1., n), rng.uniform(.8, 1.2, n)
    edge = ring(n)
    events = cn.nucleate(k, g, edge, source, theta, phi=.5, pi_max=50.)
    opened = np.zeros(n, bool)
    for level, i in events:
        p = cn.pressures(k, g, edge, source, theta, .5, opened, level)
        assert p[i] == pytest.approx(theta[i], rel=1e-7)      # the opener is exactly at threshold
        assert (p[~opened] <= theta[~opened] * (1 + 1e-7)).all()
        opened[i] = True
    level = events[-1][0]
    p = cn.pressures(k, g, edge, source, theta, .5, opened, level)
    a, b = edge.T
    net = np.zeros(n)
    np.add.at(net, a, g * (p[b] - p[a])); np.add.at(net, b, g * (p[a] - p[b]))
    residual = k * (source * level - p) + net
    np.testing.assert_allclose(residual[~opened], 0., atol=1e-9)
    assert [e[0] for e in events] == sorted(e[0] for e in events)


def test_conductances_units():
    snap = dict(area_um2=np.array([300., 300.]), xyz_um=np.array([[0., 0, 0], [10., 0, 0]]),
                edge=np.array([[0, 1]]), length_um=np.array([10.]))
    k, g = cn.conductances(snap, 50.)
    assert k[0] == pytest.approx(0.9e-12 * 300e-12)
    assert g[0] == pytest.approx((50e-9)**3 * 10e-6 / (12 * 1e-3 * 10e-6))
    assert g[0] / k[0] == pytest.approx(38.6, rel=.01)
    assert cn.conductances(snap, 5.)[1][0] == pytest.approx(g[0] / 1000.)


def fake(counts4, n=100, radius=.8, quantile=.1, ratio=1.5):
    return dict(n=n, counts={f'{x:g}': counts4 for x in cn.PI_GRID}, gap_nm=None, phi=None,
                first=dict(radius=radius, theta_quantile=quantile), spacing=dict(ratio=ratio))


def runs_from(table):
    """table[gap][phi] -> count at Pi = 4, the same for every history."""
    results = []
    for h in cn.GAPS_NM:
        for phi in cn.PHIS:
            r = fake(table[h][phi]); r.update(gap_nm=h, phi=phi); results.append(r)
    stage = {f'{cn.PRIMARY_STAGE:g}': dict(qualification=dict(passed=True), results=results)}
    return {s: dict(stages=stage) for s in cn.SEEDS}


def test_score_all_hold_and_unscored_when_too_few():
    table = {h: {phi: c for phi in cn.PHIS} for h, c in zip(cn.GAPS_NM, (90, 60, 30, 3, 2, 1))}
    table[50.][1.] = 40
    runs = runs_from(table)
    s = cn.score(runs)
    assert s['outcomes'] == dict(N1=True, N2=True, N3=True, N4=True, N5=True, N6=True, N7=True)
    runs[1311] = None
    assert cn.score(runs)['usable_histories'] == 4 and cn.score(runs)['outcomes']['N1'] is True
    runs[1312] = None
    assert all(v is None for v in cn.score(runs)['outcomes'].values())


def test_score_failures():
    table = {h: {phi: c for phi in cn.PHIS} for h, c in zip(cn.GAPS_NM, (40, 60, 30, 8, 2, 1))}
    s = cn.score(runs_from(table))
    assert s['outcomes']['N1'] is False and s['outcomes']['N2'] is False and s['outcomes']['N3'] is False
    assert s['outcomes']['N7'] is False


def test_physical_table():
    rows = cn.physical_table()
    row = next(r for r in rows if r['gamma_mN_m'] == pytest.approx(.5) and r['seed_um'] == pytest.approx(1.))
    assert row['p_open_pa'] == pytest.approx(573.6, rel=1e-3)
    assert row['holds 2 kPa'] == pytest.approx(1990. / 573.6, rel=1e-3)
