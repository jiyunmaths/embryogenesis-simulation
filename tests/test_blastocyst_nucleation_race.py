"""Fast tests of the nucleation-race integrator on small synthetic networks."""
import numpy as np
import pytest
from scipy.sparse import coo_matrix

from benchmarks import blastocyst_nucleation_race as nr


def ring(n, g):
    a = np.arange(n); b = (a + 1) % n
    return coo_matrix((np.r_[np.full(n, g), np.full(n, g)], (np.r_[a, b], np.r_[b, a])), shape=(n, n)).tocsr()


def race(n=6, g=1e-12, theta=None, source=None, ramp=100., pi_max=3., hold=200., k=None, marks=(1e9,)):
    theta = np.ones(n) if theta is None else theta
    source = np.ones(n) if source is None else source
    k = np.full(n, 1e-3) if k is None else k
    return nr.Race(k, ring(n, g), source, theta, 1., ramp, pi_max, hold, 1e-8, marks)


def test_seed_geometry():
    assert nr.opening_pressure(1.) == pytest.approx(573.6, rel=1e-3)
    h = np.tan(np.deg2rad(17.5))
    assert nr.seed_volume(1.) == pytest.approx(2 * np.pi * h * (3 + h * h) / 6)
    assert nr.seed_volume(.5) == pytest.approx(nr.seed_volume(1.) / 8)


def test_uncoupled_opening_times_and_isolated_growth():
    theta = np.array([.8, 1., 1.2, 1.4, 1.6, 2.5])
    r = race(theta=theta, hold=0.)
    out = r.run()
    opens = [(t, i) for t, kind, i in r.events if kind == 'open']
    assert [i for _, i in opens] == [0, 1, 2, 3, 4, 5]
    np.testing.assert_allclose([t for t, _ in opens], theta / 3. * 100., rtol=1e-5)
    assert out['ever_opened'] == 6 and out['closures'] == 0


def test_single_isolated_pocket_matches_quadrature():
    # one contact, constant pump after an instant ramp: dv/dt = K (Pi P0 - P0 (vs/v)^(1/3))
    r = race(n=3, theta=np.array([1., 50., 50.]), ramp=1e-6, pi_max=2., hold=50.)
    r.run()
    v = np.exp(r.logv[0])
    from scipy.integrate import solve_ivp
    p0, vs = r.p0, r.vseed
    ref = solve_ivp(lambda t, y: 1e-3 * (2 * p0 - p0 * (vs / y)**(1 / 3)), (0, 50.), [vs], rtol=1e-10, atol=1e-12)
    assert v == pytest.approx(ref.y[0, -1], rel=1e-4)


def test_strong_coupling_inhibits_and_conserves_water():
    n = 8
    theta = np.linspace(1., 1.07, n)
    r = race(n=n, g=10., theta=theta, ramp=1e4, pi_max=3., hold=0., marks=(1e12,))
    out = r.run()
    assert out['order'][0] == 0 and out['ever_opened'] < n
    # water balance at the end: total pocket growth equals total membrane inflow
    dv, pu, po = r.flow(out['t_end'], r.logv[r.o])
    level = r.level(out['t_end'])
    inflow = (r.k[r.o] * (level * r.p0 - po)).sum() + (r.k[r.u] * (level * r.p0 - pu)).sum()
    assert dv.sum() == pytest.approx(inflow, rel=1e-8)


def test_small_pocket_drains_into_large_one_and_closes():
    # two coupled pockets, pump off the small one's side: the smaller, higher-pressure pocket closes
    n = 2
    lap = coo_matrix(([5., 5.], ([0, 1], [1, 0])), shape=(2, 2)).tocsr()
    r = nr.Race(np.array([1e-3, 1e-3]), lap, np.array([1., 0.]), np.array([1., 1.]), 1., 1e-6, 1.2, 500., 1e-8, (1e12,))
    r.opened[:] = True
    r.logv[:] = np.log(r.vseed) + np.array([3., .5])
    r.prepare()
    r.first_opening = lambda: 1e-6
    out = r.run()
    assert out['closures'] >= 1 and ('close', 1) in [(k, i) for _, k, i in r.events]


def test_jobs_gate_and_score():
    js = nr.jobs()
    assert len(js) == 5 * 16 + 16 + 16 and len({nr.name(j) for j in js}) == len(js)
    def res(ever, peak=None, closures=1, share=.9, n=300):
        return dict(reason='volume reached', ever_opened=ever, peak_open=peak or ever, closures=closures, n=n,
                    marks={'3000': dict(leader_share=share)})
    counts = {5.: 200, 10.: 60, 20.: 12, 50.: 3}
    table = {}
    for j in js:
        ever = counts[j['gap']] * (2 if j['ramp'] == 60. else 1)
        table[(j['seed'], j['gap'], j['ramp'], j['a0'], j['rtol'])] = res(ever)
    assert nr.tolerance_gate(table)['passed']
    s = nr.score(table)
    assert s['outcomes'] == dict(D1=True, D2=True, D3=True, D4=True, D5=True, D6=True, D7=True)
    table[(1314, 50., 3600., 1., 1e-8)] = res(9)
    table[(1314, 20., 3600., 1., 1e-8)] = res(99)
    assert not nr.tolerance_gate(table)['passed']
    table[(1311, 5., 60., 1., 1e-6)] = dict(error='x')
    assert nr.score(table)['usable'] == [1312, 1313, 1314, 1315]
    table[(1312, 5., 60., 1., 1e-6)] = dict(reason='event limit')
    assert all(v is None for v in nr.score(table)['outcomes'].values())
