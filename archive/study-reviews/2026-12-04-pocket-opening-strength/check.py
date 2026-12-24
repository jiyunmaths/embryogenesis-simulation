"""Check that only the solid compliance changes under identical applied pressure."""
import json
import numpy as np

from run import ComplianceNetwork, FACTORS, HERE, base, prior


def main():
    _, pressure, _, geo, neck = base.load()
    t = 17.5
    row = next(r for r in pressure.screen.snapshots(geo, 1314) if r["t"] == t)
    g = row["g"]
    with np.load(prior.SCREEN/"checkpoint_1314.npz") as source:
        idx = int(np.flatnonzero(source["epochs"][:, 0] == t)[0])
        normals = source[f"{idx:03d}:outer_normals"]
    offsets = (g.outer_base[0]+g.xyz[0]@normals.T)*geo.R0
    args = (g, geo, neck, normals, offsets, 256, {}, set())
    free = np.full(len(g.pairs), .025)
    pressure = np.ones_like(free)
    area = np.zeros(len(g.edge))
    dt = .005
    reference = base.EdgeNetwork(*args)
    reference.advance(free, pressure, area, dt)
    assert reference.lift.max()>0.
    rows = []
    for factor in FACTORS:
        net = ComplianceNetwork(*args, factor=factor, observations=dict(peak_gap_to_length=0., peak_lift=0.))
        net.advance(free, pressure, area, dt)
        err = float(abs(net.lift-factor*reference.lift).max())
        assert err<1e-15
        first = net.lift.copy()
        net.advance(free, np.zeros_like(pressure), area, dt)
        unloading_err = float(abs(net.lift-first*np.exp(-dt/.25)).max())
        assert unloading_err<1e-15
        rows.append(dict(factor=factor, displacement_error=err, unloading_error=unloading_err))
    (HERE/"compliance_checks.json").write_text(json.dumps(rows, indent=2)+"\n")
    print("Verified linear pressure-to-displacement scaling and unchanged unloading time")


if __name__ == "__main__":
    main()
