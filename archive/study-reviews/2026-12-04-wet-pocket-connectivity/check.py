"""Check pressure-driven bridge eligibility and conservation on saved contacts."""
import json
import numpy as np

from run import BRIDGES, HERE, Network, Recorder, base, prior


def main():
    trial, screen, model, geo, neck = base.load()
    age = 17.5
    row = next(r for r in screen.screen.snapshots(geo, 1314) if r["t"] == age)
    g = row["g"]
    with np.load(prior.SCREEN/"checkpoint_1314.npz") as saved:
        pos = int(np.flatnonzero(saved["epochs"][:, 0] == age)[0])
        normals = saved[f"{pos:03d}:outer_normals"]
    offsets = (g.outer_base[0]+g.xyz[0]@normals.T)*geo.R0
    state = row["fluid"]
    args = (g, geo, neck, normals, offsets, 256, {}, set())
    results = []
    for strength in BRIDGES:
        net = Network(*args, strength=strength, record=Recorder())
        free, store, clear, width, area, mobility, rim, error = net.recover(state[:,0], age)
        wet_pairs = (free[g.edge]>=geo.WET).all(axis=1)
        eligible = wet_pairs & (clear[g.edge]>=base.MARGIN).all(axis=1)
        assert eligible.any() and not eligible.all()
        np.testing.assert_allclose(net.extra, strength*g.length*eligible/.1, rtol=1e-15, atol=1e-15)
        pressure = trial.radius_for_driver(model, g, state[:,0], free, row["rho"])
        dt = .00001
        delta, bath, q, limiter = base.rates(model, g, state, free, pressure, mobility, clear, row,
                                             row["stress"], row["seal"], dt)
        np.testing.assert_allclose(delta.sum(axis=0), bath, rtol=0., atol=1e-16)
        assert limiter == 1.
        pressure_drop = np.diff(pressure[g.edge][:,::-1], axis=1)[:,0]
        assert np.all(q*pressure_drop >= 0.)
        results.append(dict(strength=strength, eligible_edges=int(eligible.sum()), budget_error=float(abs(delta.sum(axis=0)-bath).max())))
    (HERE/"bridge_checks.json").write_text(json.dumps(results, indent=2)+"\n")
    print("Verified finite-edge eligibility, pressure-flow direction and finite-step budget")


if __name__ == "__main__":
    main()
