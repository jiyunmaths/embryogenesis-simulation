"""Tests for the consolidated live cavity model (embryo/live_cavity.py).

The full exact-reproduction test (about 5 minutes) runs only with LIVE_CAVITY_FULL=1;
the short prefix test (about 70 seconds, to t = 20 past activation) runs with
LIVE_CAVITY_SLOW=1 or LIVE_CAVITY_FULL=1.
"""
import json
import os
from pathlib import Path

from types import SimpleNamespace

import numpy as np
import pytest

from embryo import live_cavity as lc

ROOT = Path(__file__).resolve().parents[1]
REFERENCE = ROOT/"archive/study-reviews/2026-12-05-persistent-cavity-compartments/qualified/persistent/branches/0.5-1.json"
KEYS = ("snapshots", "tail", "final_bulk", "liquid_end", "externally_added", "native_budget",
        "families", "all_families", "remap_error")
FULL = os.environ.get("LIVE_CAVITY_FULL") == "1"
SLOW = FULL or os.environ.get("LIVE_CAVITY_SLOW") == "1"


def test_no_archived_imports():
    source = Path(lc.__file__).read_text()
    code = [line for line in source.splitlines() if line.startswith(("import ", "from "))]
    assert not any("archive" in line or "spec_from_file_location" in line for line in code)
    assert "importlib" not in source and "patch.object" not in source


def test_presets_switch_scaffolding():
    archived, physical = lc.LiveCavityParams.archived(), lc.LiveCavityParams.physical()
    for name in ("external_donor_supply", "persistent_compartments", "adaptive_film_routes"):
        assert getattr(archived, name) and not getattr(physical, name)
    assert archived.pressure_law == physical.pressure_law == "local"
    assert archived.osmotic_pa == physical.osmotic_pa == 50.


def test_units_and_conversions():
    p = lc.LiveCavityParams.archived()
    assert p.water_pl == pytest.approx(2.6808, rel=1e-4)          # 0.01 x (4/3) pi 40^3 µm^3
    assert p.water_um3 == pytest.approx(.01*4/3*np.pi*40**3)
    assert p.time_unit_s == 400. and p.pressure_unit_pa == 50.
    assert p.tension_pa_um == 500.                                   # 0.5 mN/m
    # Laplace coefficient: about 0.83 native units (41.6 Pa) at 0.5 mN/m and 35 degrees.
    assert p.laplace_pa/p.pressure_unit_pa == pytest.approx(.8322, abs=1e-4)
    assert p.osmotic_ratio == 1.0                                     # exact: archived arithmetic unchanged
    dry = 4/3*np.pi*lc.R0**3
    assert p.length_um_per_unit(dry) == pytest.approx(40.)


def test_calibrated_changes_only_the_osmotic_coefficient():
    p = lc.LiveCavityParams.archived()
    q = p.calibrated()
    assert q.osmotic_pa == lc.CALIBRATED_OSMOTIC_PA == 7.0e5
    assert q.osmotic_ratio == pytest.approx(14000.)
    changed = {k for k, v in vars(p).items() if vars(q)[k] != v}
    assert changed == {"osmotic_pa"}
    assert len(lc.RETUNE_WITH_CALIBRATED_OSMOSIS) >= 5


def test_pressure_laws():
    model = lc.LiveCavity(lc.LiveCavityParams.archived())
    g = SimpleNamespace(areas=np.full(3, .01), dry_volume=4/3*np.pi*lc.R0**3)
    free = np.array([0., 1e-3, .5])
    rho = np.zeros(3)
    local = model.driver(g, free, free, rho)
    gamma = 45*(.05)**(4/3)
    expected = np.maximum(0., .25+1.5*free+gamma*((free+.025)**(-1/3)-.025**(-1/3)))
    np.testing.assert_array_equal(local, expected)
    cont = lc.LiveCavity(lc.LiveCavityParams.archived(pressure_law="continuous"))
    p = cont.driver(g, free, free, rho)
    assert p[0] == 0. and np.all(np.diff(p[1:]) < 0.)                 # zero at dryness, Laplace-like decay
    v0 = .01*40.**2*.005/cont.water
    assert p[2]*50. == pytest.approx(cont.laplace*.5/(.5+v0)**(4/3))
    with pytest.raises(ValueError):
        lc.LiveCavity(lc.LiveCavityParams(pressure_law="other"))


def test_cap_shape_switch():
    cap = lc.CapShape()
    cap.set_angle(35)
    assert cap.theta == np.deg2rad(35) and cap.height == np.tan(np.deg2rad(35)/2)
    assert cap.coeff == pytest.approx(lc.LiveCavityParams().cap_coefficient(35.))


def test_distribute_respects_capacity():
    assigned, left = lc.distribute(np.array([.1, 1., 0.]), np.array([1., 1., 1.]), .5)
    np.testing.assert_allclose(assigned, [.1, .4, 0.])
    assert left == 0.


@pytest.mark.skipif(not SLOW, reason="set LIVE_CAVITY_SLOW=1 (about 70 s)")
def test_reproduces_archived_prefix_past_activation():
    mine = json.loads(json.dumps(lc.run(lc.LiveCavityParams.archived(end=20.)), allow_nan=False))
    ref = json.loads(REFERENCE.read_text())
    assert mine["snapshots"] == ref["snapshots"][:len(mine["snapshots"])]


@pytest.mark.skipif(not SLOW, reason="set LIVE_CAVITY_SLOW=1 (about 70 s)")
def test_physical_preset_runs_past_activation():
    result = lc.run(lc.LiveCavityParams.physical(end=20.))
    assert result["snapshots"][-1]["t"] == 20. and result["externally_added"] == [0., 0.]
    assert result["independent_count"] == 0


@pytest.mark.skipif(not FULL, reason="set LIVE_CAVITY_FULL=1 (about 5 min)")
def test_reproduces_archived_reference_exactly():
    mine = json.loads(json.dumps(lc.run(lc.LiveCavityParams.archived()), allow_nan=False))
    ref = json.loads(REFERENCE.read_text())
    for key in KEYS:
        assert mine[key] == ref[key], key
