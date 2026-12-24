"""Check onset timing and zero-elasticity recovery on saved pre-motion contacts."""
import json

import numpy as np

from run import HERE, TimingMotion, base


def audit(seed, t):
    trial, pressure, model, geo, neck = base.load()
    row = next(row for row in pressure.screen.snapshots(geo, seed) if row["t"] == t)
    g = row["g"]
    with np.load(pressure.SCREEN/f"checkpoint_{seed}.npz") as source:
        idx = int(np.flatnonzero(source["epochs"][:, 0] == t)[0])
        normals = source[f"{idx:03d}:outer_normals"]
    offsets = (g.outer_base[0] + g.xyz[0] @ normals.T) * geo.R0
    dt = row["dt"]
    state = row["fluid"]
    dt_args = (row["supply"], row["load"], row["rho"], row["seal"], dt, dt*.01, model.ARMS["full"])
    early = TimingMotion(seed, dt, "first_wet", trial, pressure, model, geo, neck)
    late = TimingMotion(seed, dt, "delayed", trial, pressure, model, geo, neck)
    raw = model.hydraulic(g, state.copy(), row["stress"].copy(), *dt_args)
    before = late.hydraulics(g, state.copy(), row["stress"].copy(), *dt_args)
    opened = early.hydraulics(g, state.copy(), row["stress"].copy(), *dt_args)
    assert not late.modes
    for observed, expected in zip(before, raw, strict=True):
        np.testing.assert_allclose(observed, expected, rtol=0., atol=2e-12)
    for result in (before, opened):
        np.testing.assert_allclose((result[0]-state).sum(axis=0), result[2], rtol=0., atol=2e-12)
    if early.record.first_wet_pair is None:
        assert not early.modes
        np.testing.assert_allclose(opened[0], before[0], rtol=0., atol=2e-12)
    return dict(history=seed, time=t, first_wet_pair=early.record.first_wet_pair,
                delayed_engaged_edges=len(late.modes), early_engaged_edges=len(early.modes),
                native_state_error=float(np.max(abs(before[0]-raw[0]))),
                budget_error=float(np.max(abs((opened[0]-state).sum(axis=0)-opened[2]))))


if __name__ == "__main__":
    result = [audit(seed, t) for seed in base.SEEDS for t in (12., 17.5)]
    assert any(row["early_engaged_edges"] for row in result)
    (HERE/"frozen_checks.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))
