"""Tests of the lens-law water model (embryo/lens_hydraulics.py) and its switch in the live cavity model.

The short live run (about 2 minutes, to just past the first opening) runs only with LIVE_CAVITY_SLOW=1.
"""
import os

import numpy as np
import pytest

from embryo import lens_hydraulics as lens
from embryo import live_cavity as lc

SLOW = os.environ.get("LIVE_CAVITY_SLOW") == "1" or os.environ.get("LIVE_CAVITY_FULL") == "1"
ANGLE = np.deg2rad(35.)


def ring(n, theta=None, source=None, scale=None, barrier=None, gap_um=.05):
    angle = 2*np.pi*np.arange(n)/n
    xyz = 20.*np.column_stack((np.cos(angle), np.sin(angle), np.zeros(n)))
    edge = np.column_stack((np.arange(n), (np.arange(n)+1) % n))
    return lens.LensNetwork.build(np.full(n, 300.), xyz, edge, np.full(n, 10.), np.ones(n) if source is None else source,
                                  np.ones(n) if theta is None else theta, lp=.9e-6, gap_um=gap_um, viscosity=1e-3,
                                  tension_pa_um=500., angle=ANGLE, seed_radius_um=1., seed_scale=scale, barrier=barrier)


def ramp(t):
    return 1990.*min(max(t/3600., 0.), 1.)


def test_lens_law_and_seed_are_consistent():
    net = ring(4, scale=np.array([1., 1.2, 1., 1.]), barrier=np.array([1., 1., 2., 1.]))
    p0 = 2*500.*np.sin(ANGLE)
    assert net.opening[0] == pytest.approx(p0) and net.opening[1] == pytest.approx(p0/1.2)
    assert net.opening[2] == pytest.approx(2*p0)
    assert net.seed[1] == pytest.approx(net.seed[0]*1.2**3)
    assert net.c/np.cbrt(net.seed[1]) == pytest.approx(net.opening[1])        # pressure continuous at opening


def test_kinds_gates_and_deviates():
    pairs = [("a", "b"), ("b", "c"), ("c", "d"), ("d", "e")]
    kinds = lens.contact_kinds(pairs, np.array([True, False, False, False]))
    assert kinds.tolist() == [2, 1, 0, 0]
    np.testing.assert_allclose(lens.pump_gate("polar", kinds), [1., .5, 0., 0.])
    np.testing.assert_allclose(lens.pump_gate("supply", kinds, np.array([.9, .8, .7, .6]), .5), [.45, .4, .35, .3])
    with pytest.raises(ValueError):
        lens.pump_gate("other", kinds)
    assert lens.seed_deviate(1, ("a", "b")) == lens.seed_deviate(1, ("a", "b")) != lens.seed_deviate(2, ("a", "b"))


def test_lowest_threshold_opens_first_and_nothing_opens_below_threshold():
    theta = np.array([1., .9, 1., 1., 1., 1.])
    solver = lens.LensHydraulics(ring(6, theta), ramp)
    v, status = solver.advance(np.zeros(6), 0., 600.)
    assert status == "completed" and not v.any() and not solver.events
    v, status = solver.advance(v, 600., 2400.)
    assert solver.events[0][1:] == ("open", 1) and v[1] > 0.
    unit_level = solver.events[0][0]/3600.*1990.
    assert unit_level == pytest.approx(.9*2*500.*np.sin(ANGLE), rel=1e-6)      # equal gates: seed pressure = level


def test_infinite_opening_threshold_excludes_the_seed():
    network = ring(4)
    network.opening[1:] = np.inf
    solver = lens.LensHydraulics(network, lambda time: 1990.)
    volume, status = solver.advance(np.zeros(4), 0., 600.)
    assert status == "completed" and volume[0] > 0. and not volume[1:].any()
    assert [(what, node) for _, what, node in solver.events] == [("open", 0)]


def test_split_interval_equals_one_interval():
    theta = np.array([1., .9, 1.05, .95, 1., 1.1, 1., .97])
    whole, _ = lens.LensHydraulics(ring(8, theta, gap_um=.01), ramp, rtol=1e-10).advance(np.zeros(8), 0., 3000., breaks=(3600.,))
    v = np.zeros(8)
    for a, b in zip(np.arange(0., 3000., 100.), np.arange(100., 3100., 100.)):
        v, status = lens.LensHydraulics(ring(8, theta, gap_um=.01), ramp, rtol=1e-10).advance(v, a, b, breaks=(3600.,))
        assert status == "completed"
    assert (v > 0).sum() == (whole > 0).sum() >= 1
    np.testing.assert_allclose(v, whole, rtol=1e-5)


def test_ambient_pressure_stalls_growth():
    net = ring(6, np.array([1., .9, 1., 1., 1., 1.]))
    free, _ = lens.LensHydraulics(net, ramp).advance(np.zeros(6), 0., 20000., breaks=(3600.,))
    capped, _ = lens.LensHydraulics(net, ramp, ambient=lambda total: 2.*max(total-500., 0.)).advance(
        np.zeros(6), 0., 20000., breaks=(3600.,))
    assert 500. < capped.sum() < 1600. < free.sum()


def test_pocket_with_no_pump_closes():
    net = ring(4, source=np.zeros(4))
    v0 = np.array([0., 3.*net.seed[1], 0., 0.])
    solver = lens.LensHydraulics(net, lambda t: 0.)
    v, status = solver.advance(v0, 0., 4000.)
    assert status == "completed" and not v.any() and solver.events[-1][1:] == ("close", 1)


def test_live_params_and_pressure():
    p = lc.LiveCavityParams.lens()
    assert p.hydraulic_model == "lens" and not p.persistent_compartments and not p.external_donor_supply
    assert lc.LiveCavityParams.archived().hydraulic_model == lc.LiveCavityParams.physical().hydraulic_model == "archived"
    with pytest.raises(ValueError):
        lc.LiveCavity(lc.LiveCavityParams.archived(hydraulic_model="lens"))
    with pytest.raises(ValueError):
        lc.LiveCavity(lc.LiveCavityParams.lens(hydraulic_model="other"))
    model = lc.LiveCavity(p)
    one_pl = 1000./p.water_um3
    pressure = model.lens_pressure(np.array([0., one_pl]), np.array([0., 0.]))
    assert pressure[0] == 0.
    assert pressure[1] == pytest.approx(lens.lens_coefficient(500., ANGLE)/10., rel=1e-12)   # 57 Pa at 1 pL
    full = model.lens_pressure(np.array([0., 1.]), np.zeros(2))                              # past the envelope slack
    assert full[0] == pytest.approx(50.*30.*.2) and full[1] > full[0]
    assert model.pump_level(-5.) == 0. and model.pump_level(1800.) == pytest.approx(995.) and model.pump_level(9e9) == 1990.
    assert model.driver(None, np.array([0., one_pl]), None, np.zeros(2))[1] == pytest.approx(pressure[1]/50.)


@pytest.mark.skipif(not SLOW, reason="set LIVE_CAVITY_SLOW=1 (about 2 min)")
def test_live_lens_run_opens_one_pocket_and_conserves_water():
    result = lc.run(lc.LiveCavityParams.lens(seed=1314, dt=.25, end=21.5))
    assert max(result["water_salt_error"]) < 1e-8 and not result["lens_status"]
    assert result["lens_events"] and result["lens_events"][0]["event"] == "open"
    assert result["snapshots"][-1]["wet"] >= 1 and result["snapshots"][-1]["water"] > 0.


def closes(h, v0, v1, tol):
    b = h.ledger
    miss = (v1.sum()-v0.sum())-(b["influx"]+b["efflux"]+b["seed_filled"]-b["closed_removed"])
    return abs(miss) <= tol*max(b["influx"]-b["efflux"], 1e-300), miss


def test_ledger_closes_and_names_seed_water():
    net = ring(6, scale=np.array([1.05, 1., 1., 1., 1., 1.]))
    h = lens.LensHydraulics(net, ramp, rtol=1e-10)
    v0 = np.zeros(6)
    v1, status = h.advance(v0, 0., 3000., breaks=(0., 3600.))
    assert status == "completed" and (v1 > 0).sum() >= 1
    opens = [i for _, what, i in h.events if what == "open"]
    assert h.ledger["seed_filled"] == pytest.approx(net.seed[opens].sum())
    assert h.ledger["influx"] > 100*h.ledger["seed_filled"] and h.ledger["exchange_residual"] < 1e-5   # rounding, largest at the instant of opening
    ok, miss = closes(h, v0, v1, 1e-6)
    assert ok, miss


def test_ledger_detects_a_wrong_volume_update():
    net = ring(6, scale=np.array([1.05, 1., 1., 1., 1., 1.]))
    h = lens.LensHydraulics(net, ramp, rtol=1e-10)
    v1, _ = h.advance(np.zeros(6), 0., 3000., breaks=(0., 3600.))
    tampered = v1.copy()
    tampered[np.argmax(v1)] *= 1.001                  # a 0.1% error in the update
    assert not closes(h, np.zeros(6), tampered, 1e-6)[0]


def test_ledger_counts_closure():
    net = ring(4)
    def level(t):
        return 1990.*max(1.-t/50., 0.)                # pump switched off: an open pocket drains and closes
    h = lens.LensHydraulics(net, level, rtol=1e-10)
    v0 = np.array([5., 0., 0., 0.])*net.seed
    v1, status = h.advance(v0, 0., 4e5)
    assert status == "completed"
    if any(what == "close" for _, what, _ in h.events):
        assert h.ledger["closed_removed"] > 0.
    ok, miss = closes(h, v0, v1, 1e-5)
    assert ok, miss


def test_rounding_goes_from_lens_to_sphere():
    ratio = lens.sphere_coefficient(500.)/lens.lens_coefficient(500., ANGLE)
    assert ratio == pytest.approx(2.79, abs=.02)
    v = np.array([.5, 1., 2., 1e6, 3.])
    f = lens.rounding(v, np.array([1., 1., 1., 1., 0.]), ratio)
    assert f[0] == 1. and f[1] == 1. and f[2] == pytest.approx(1+(ratio-1)/2) and f[3] == pytest.approx(ratio, rel=1e-5)
    assert f[4] == 1.                                                        # a lens is untouched
    assert 2*500./np.cbrt(3*1e3/(4*np.pi)) == pytest.approx(lens.sphere_coefficient(500.)*1e3**(-1/3))


def test_body_node_follows_the_blended_law_and_ledger_closes():
    plain = ring(4)
    v0 = np.array([200., 0., 0., 0.])
    out = {}
    for name, birth in (("lens", None), ("blend", np.array([200., 0., 0., 0.]))):
        net = ring(4)
        net.opening = np.r_[np.inf, np.full(3, 1e9)]         # only the body node is open; an open node may be inf
        net.birth, net.round_ratio = birth, 2.79
        h = lens.LensHydraulics(net, ramp, rtol=1e-10)
        v1, status = h.advance(v0, 0., 3000., breaks=(0., 3600.))
        assert status == "completed" and closes(h, v0, v1, 1e-6)[0]
        out[name] = v1[0]
    assert plain.c == pytest.approx(lens.lens_coefficient(500., ANGLE))
    assert 200. < out["blend"] < out["lens"]                                # the rounder body is harder to fill


def test_no_open_close_chatter_under_a_rising_ambient():
    net = ring(6, scale=np.array([1.05, 1., 1., 1., 1., 1.]))
    ambient = lambda total: 20.+5.*total                     # rises with volume from the first cubic micrometre
    h = lens.LensHydraulics(net, ramp, ambient, rtol=1e-10)
    v1, status = h.advance(np.zeros(6), 0., 3000., breaks=(0., 3600.))
    kinds = [what for _, what, _ in h.events]
    assert status == "completed" and kinds.count("close") == 0 and 1 <= kinds.count("open") <= 6
    assert closes(h, np.zeros(6), v1, 1e-6)[0]
