"""Unit tests for the pressure-law comparison runner.

Law tests use fixed volumes; scoring tests use synthetic rows.  No registered outcome is computed."""
import importlib.util
import math
from pathlib import Path

import numpy as np
import pytest

from benchmarks import blastocyst_pressure_law_comparison as plc

ROOT = Path(__file__).resolve().parents[1]


def _source_law():
    """The archived local_pressure, executed from its own source text."""
    src = (plc.SRC / 'run.py').read_text()
    start = src.index('def local_pressure')
    end = src.index('\ndef ', start + 10)
    ns = dict(np=np, FILM=plc.FILM)
    exec(src[start:end], ns)
    return ns['local_pressure']


def test_old_law_matches_archived_local_pressure():
    law = _source_law()
    rng = np.random.default_rng(0)
    for total in (0.3, 0.85, 1.2):
        v = rng.dirichlet(np.ones(12)) * total
        rho = rng.uniform(-1, 1, 12)
        assert np.array_equal(plc.old_law(v, rho), law(v, rho))


def test_arm_variants_remove_only_their_term():
    v = np.array([0.05, 0.3, 0.6])
    rho = np.array([0.0, 0.5, -0.5])
    local = 0.25 + plc.GAMMA * (1 + 0.22 * rho) * ((v + plc.FILM) ** (-1 / 3) - plc.FILM ** (-1 / 3))
    env = v.sum() - 0.8
    assert np.allclose(plc.old_law(v, rho), np.maximum(0, local + 1.5 * v + 30 * env))
    assert np.allclose(plc.old_law(v, rho, compliance=0.0), np.maximum(0, local + 30 * env))
    assert np.allclose(plc.old_law(v, rho, env_k=0.0), np.maximum(0, local + 1.5 * v))
    assert np.allclose(plc.old_law(v, rho, slack=0.4), np.maximum(0, local + 1.5 * v + 30 * (v.sum() - 0.4)))


def test_v_star_is_the_slope_zero():
    for rho in (-1.0, 0.0, 1.0):
        vs = plc.v_star(1.5, rho)
        h = 1e-6
        f = lambda x: plc.old_law(np.array([x]), np.array([rho]), env_k=0.0)[0] if False else \
            0.25 + 1.5 * x + plc.GAMMA * (1 + 0.22 * rho) * ((x + plc.FILM) ** (-1 / 3) - plc.FILM ** (-1 / 3))
        slope = (f(vs + h) - f(vs - h)) / (2 * h)
        assert abs(slope) < 1e-6
        assert (f(vs * 0.5 + h) - f(vs * 0.5 - h)) < 0 and (f(vs * 2 + h) - f(vs * 2 - h)) > 0
    assert plc.v_star(0.0) is None
    lo, hi = plc.v_star_bracket('L0')
    assert lo == pytest.approx(0.2084, abs=1e-3) and hi == pytest.approx(0.3014, abs=1e-3)
    assert plc.v_star_bracket('L1') is None and plc.v_star_bracket('L3') is None


def test_new_law_shape_and_constants():
    # Laplace coefficient matches the curvature study's own formula at 40 um and 0.5 mN/m.
    ang = math.radians(35.0)
    slope = math.tan(ang / 2)
    cap = math.pi * slope * (3 + slope * slope) / 3
    water = 0.01 * 4 * math.pi * 40.0 ** 3 / 3
    coeff = 2 * 1000 * 0.5 * math.sin(ang) * (cap / water) ** (1 / 3)
    assert coeff == pytest.approx(plc.LAPLACE_PA, rel=1e-12)
    v0 = 1e-4
    v = np.geomspace(1e-6, 1.0, 400)
    p = plc.new_law(v, np.zeros_like(v), v0)
    assert p[0] >= 0 and np.argmax(p) == pytest.approx(np.argmin(abs(v - 3 * v0)), abs=3)
    assert plc.new_law(np.array([0.0]), np.array([0.0]), v0)[0] == 0.0


def test_layer_volume_is_a_5nm_layer():
    # A contact of 50 um^2 physical area holds 0.25 um^3 in a 5 nm layer.
    r0, dry = 1.0, 4.0 / 3.0 * np.pi          # dry radius = r0  =>  scale = 40 um per unit
    area_units = 50.0 / 40.0 ** 2
    v0 = plc.layer_volume(np.array([area_units]), dry, r0)[0]
    assert v0 == pytest.approx(0.25 / plc.WATER_UM3, rel=1e-12)


def test_dominance_rule():
    def snap(t, share, lead, clear=0.2, crossing=0):
        return dict(t=t, share=share, lead=lead, lead_clearance=clear, crossing=crossing)
    good = [snap(t, 0.9, [['a', 'b']]) for t in np.arange(31, 36.5, 0.5)]
    assert plc.dominance(good, (31, 36)) is True
    switch = good[:5] + [snap(33.5, 0.9, [['c', 'd']])] + good[6:]
    assert plc.dominance(switch, (31, 36)) is False
    dip = good[:3] + [snap(32.5, 0.79, [['a', 'b']])] + good[4:]
    assert plc.dominance(dip, (31, 36)) is False
    assert plc.dominance(good, (43, 48)) is None


def _row(dom=False, wet=5, water=0.85, share=0.4, labels=(1, -1), fm=(True,)):
    return dict(qualified=True, dominant_primary=dom, families=[dict(final_match=x) for x in fm],
                reads={'T=36': dict(wet=wet, water=water, share=share, labels=list(labels))})


def test_score_all_true_and_all_false():
    rows = {}
    for a in plc.ARMS:
        for s in plc.SEEDS:
            for dt in plc.CLOCKS:
                dom = a in ('L3', 'L1', 'W40')
                rows[(a, s, dt)] = _row(dom=dom, wet=6 if a == 'L3' else 5,
                                        water=0.9 if a == 'L2' else 0.85, share=0.3 if a == 'L2' else 0.4)
    sc = plc.score(rows)
    assert sc['outcomes'] == {k: True for k in plc.FORECASTS}
    assert sc['brier'] == pytest.approx(np.mean([(p - 1) ** 2 for p in plc.FORECASTS.values()]))
    rows2 = {k: _row(dom=False, wet=2, labels=(1, 1)) if k[0] != 'L0' else _row() for k in rows}
    sc2 = plc.score(rows2)
    assert sc2['outcomes']['P1'] is False and sc2['outcomes']['P2'] is False and sc2['outcomes']['P6'] is False


def test_score_unresolved_and_missing():
    rows = {(a, s, dt): _row() for a in plc.ARMS for s in plc.SEEDS for dt in plc.CLOCKS}
    rows[('L3', 1314, 0.5)] = _row(dom=True)        # clocks disagree -> unresolved, not True
    assert plc.score(rows)['outcomes']['P1'] is False
    rows[('L3', 1315, 0.25)] = dict(qualified=False)
    assert plc.score(rows)['outcomes']['P1'] is None


def test_patch_reaches_both_call_sites(monkeypatch):
    mod = plc.load_model()

    class G:
        areas = np.array([0.01, 0.02])
        dry_volume = 4.0

    def stub_h(g, v, rho):
        return mod.local_pressure(v, rho)

    def stub_m(sites, volume, fit, affine, strain, contact, v, rho):
        return mod.local_pressure(v, rho)

    monkeypatch.setattr(mod, 'hydraulic', stub_h)
    monkeypatch.setattr(mod, 'move', stub_m)
    v, rho = np.array([0.1, 0.2]), np.array([0.0, 0.3])
    counter = {}
    with plc.pressure_arm(mod, 'L3', counter):
        ph = mod.hydraulic(G, v, rho)
        pm = mod.move(None, None, None, None, None, G, v, rho)
    expect = plc.new_law(v, rho, plc.layer_volume(G.areas, G.dry_volume, mod.R0))
    assert np.allclose(ph, expect) and np.allclose(pm, expect)
    assert counter == {'hydraulic': 1, 'move': 1}
    with plc.pressure_arm(mod, 'W40'):
        assert np.allclose(mod.hydraulic(G, v, rho), plc.old_law(v, rho, slack=0.4))
    assert mod.hydraulic is stub_h      # originals restored after the context
