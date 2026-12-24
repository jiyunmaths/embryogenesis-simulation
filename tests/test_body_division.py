"""Cell division while a pocket body exists (pump started early, so the cavity grows during cleavage)."""
import numpy as np
import pytest

from embryo import live_cavity as lc
from embryo import pocket_body as pb


class Watched(pb.BodyCavity):
    def __init__(self, params):
        super().__init__(params)
        self.seen = []

    def divide(self, plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids):
        had = self.nb
        water, ligand, where = self.body_water.copy(), self.body_ligand.copy(), self.body_sites.copy()
        out = super().divide(plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids)
        if had:
            n, gm = len(out[0]), self.full_fit
            lens_water = float(fluids[:, 0].sum())
            share = self.shares(out[2], lens_water)
            self.seen.append(dict(
                cells=(len(addresses), n), batch=len(batch),
                kept=np.array_equal(water, self.body_water) and np.array_equal(ligand, self.body_ligand),
                moved=float(np.abs(where-self.body_sites).max()),
                volume_error=float(np.abs(gm["volumes"]/gm["volumes"].sum()-share/share.sum()).max()),
                amounts=np.allclose(out[3].sum(axis=0), amounts.sum(axis=0), rtol=1e-12, atol=1e-12),
                fit_cells=len(out[6]["weights"]), mother_first=all(a+"0" in out[0] and a+"1" in out[0] for a in batch),
                exposed=float(gm["walls"][n:].max())))
        return out


@pytest.fixture(scope="module")
def early():
    model = Watched(lc.LiveCavityParams.lens(seed=1316, dt=.5, end=17., seed_spread=.03, body_fraction=.8,
                                             envelope_law="shell", wall_tension_mN_m=.34, activate=10.))
    return model, model.run()


def test_divisions_happen_with_a_body(early):
    model, result = early
    assert model.seen and result["divisions_with_bodies"] == len(model.seen) >= 3
    events = [e["event"] for e in model.body_log]
    assert events.index("promoted") < events.index("division")
    assert result["snapshots"][-1]["n"] == 64


def test_division_keeps_bodies_and_amounts(early):
    model, _ = early
    for d in model.seen:
        assert d["cells"][1] == d["cells"][0]+d["batch"] == d["fit_cells"] and d["mother_first"]
        assert d["kept"] and d["amounts"]
        assert d["volume_error"] < 1e-8                 # every cell and body holds its share after the refit
        assert d["exposed"] == 0.                       # no body on the embryo surface


def test_run_is_conservative(early):
    _, result = early
    ledger = result["lens_ledger_pl"]
    assert result["lens_status"] == [] and result["envelope_vol_error"] < 1e-9
    assert ledger["residual_abs"] <= 1e-5*(ledger["influx"]-ledger["efflux"])
    assert result["max_ligand_error"] < 1e-7 and result["body_surface_area_max"] == 0.


def test_no_body_division_is_the_base_rule():
    """Without a body the hook is the base model's split and fit."""
    a = pb.BodyCavity(lc.LiveCavityParams.lens(seed=1316, dt=.5, end=8., body_fraction=.8)).run()
    b = lc.LiveCavity(lc.LiveCavityParams.lens(seed=1316, dt=.5, end=8.)).run()
    assert a["snapshots"][-1]["state"] == b["snapshots"][-1]["state"]
