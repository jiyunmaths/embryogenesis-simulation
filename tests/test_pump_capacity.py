"""The pump-capacity option of the water solver: off by default, and a ceiling on total membrane inflow when on."""
import numpy as np
from embryo import lens_hydraulics as lens


def network():
    rng = np.random.default_rng(3)
    n = 6
    xyz = rng.normal(size=(n, 3))*10.
    edge = np.array([[i, (i+1) % n] for i in range(n)])
    return lens.LensNetwork.build(np.full(n, 300.), xyz, edge, np.full(n, 5.), np.ones(n), np.ones(n), lp=.9e-6, gap_um=.05,
                                  viscosity=1e-3, tension_pa_um=340., angle=np.deg2rad(35.), seed_radius_um=1.,
                                  seed_scale=1.+.05*rng.normal(size=n))


def run(capacity=None, seconds=20000.):
    solver = lens.LensHydraulics(network(), lambda t: 1990.*min(max(t/3600., 0.), 1.), None, 1e-9, capacity)
    volume, status = solver.advance(np.zeros(6), 0., seconds, breaks=(0., 3600.))
    return solver, volume, status


def test_off_and_unreachable_limit_agree():
    a, va, sa = run()
    b, vb, sb = run(lambda t: 1e12)
    assert sa == sb == 'completed' and np.array_equal(va > 0., vb > 0.)
    assert np.allclose(va, vb, rtol=1e-7) and b.capped == 0.


def test_limit_is_a_ceiling_on_inflow_and_water_is_conserved():
    free, vf, _ = run()
    cap = .2*vf.sum()/20000.
    s, v, status = run(lambda t: cap*min(max(t/3600., 0.), 1.))
    assert status == 'completed' and s.capped > 0.
    assert v.sum() <= cap*(20000.-1800.)*(1.+1e-6)+s.ledger['seed_filled']       # ramp removes half an hour of supply
    assert v.sum() < vf.sum()
    book = s.ledger
    assert abs(v.sum()-(book['influx']+book['efflux']+book['seed_filled']-book['closed_removed'])) < 1e-5*book['influx']
