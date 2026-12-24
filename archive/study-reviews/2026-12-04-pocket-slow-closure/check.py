"""Check the modified time law on actual eligible edges from a saved geometry."""
import json
from pathlib import Path

import numpy as np

from run import SCREEN, SlowClosure, TIMES, base


def main():
    _, pressure, _, geo, neck = base.load()
    t = 17.5
    row = next(r for r in pressure.screen.snapshots(geo, 1314) if r["t"] == t)
    g = row["g"]
    with np.load(SCREEN/"checkpoint_1314.npz") as source:
        i = int(np.flatnonzero(source["epochs"][:, 0] == t)[0])
        normals = source[f"{i:03d}:outer_normals"]
    offsets = (g.outer_base[0]+g.xyz[0]@normals.T)*geo.R0
    args = (g, geo, neck, normals, offsets, 256, {}, set())
    zero_area = np.zeros(len(g.edge))
    free = np.full(len(g.pairs), .025)
    dt = .005
    high = np.ones_like(free)
    low = np.zeros_like(free)
    reference = base.EdgeNetwork(*args)
    reference.advance(free, high, zero_area, dt)
    assert reference.lift.max()>0
    rows = []
    for tau in TIMES:
        net = SlowClosure(*args, close_time=tau)
        net.advance(free, high, zero_area, dt)
        np.testing.assert_array_equal(net.lift, reference.lift)
        initial = net.lift.copy()
        for _ in range(20):
            net.advance(free, low, zero_area, dt)
        target = initial*np.exp(-20*dt/tau)
        err = abs(net.lift-target).max()
        assert err < 1e-14
        net.advance(low, low, zero_area, dt)
        assert not net.engaged.any() and not net.lift.any()
        rows.append(dict(close_time=tau, unloading_absolute_error=float(err), same_opening=True, dry_reset=True))
    Path(__file__).with_name("rate_checks.json").write_text(json.dumps(rows, indent=2)+"\n")
    print("Unchanged opening, exponential unloading and exact dry resets verified for all four rates")


if __name__=="__main__":
    main()
