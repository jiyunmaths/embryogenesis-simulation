"""Replay the primary 1311 aperture and independently voxelize its two lobes."""
import json
from unittest.mock import patch

import numpy as np

import run
from verify import voxel_union


def main():
    seed = 1311
    resource = run.load_resources()
    steps, _ = run.pack_history(seed)
    last = steps[-1]
    g = last["geom"]
    prior = json.loads((run.HERE / f"history_{seed}.json").read_text())["records"]
    audits = []
    for dt in run.CLOCKS:
        t = last["t"]
        expected = prior[f"core:{dt:g}"]["events"][0]
        pair = np.array(expected["edges"]).ravel()
        expected_time = expected["t"]
        phases = {}

        def visit(geometry, arm, state, active, supply, labels, step):
            nonlocal t
            if geometry is g:
                if abs(t - 16.0) < 1e-9:
                    phases["before"] = state[pair, 0].copy()
                if abs(t - expected_time) < 1e-9:
                    assert labels[pair[0]] == labels[pair[1]]
                    phases["aperture"] = state[pair, 0].copy()
                t += step
            return original(geometry, arm, state, active, supply, labels, step)

        original = run.increments
        with patch.object(run, "END", 17.0), patch.object(run, "increments", visit):
            result, _ = run.simulate(resource, steps, run.ARMS["core"], dt)
        assert result["events"] == [expected]
        for name, v in phases.items():
            radii = g.radii(v)
            assert v.min() > run.WET
            audits.append(dict(dt=dt, phase=name, time=16.0 if name == "before" else expected_time,
                               contacts=[g.pairs[k] for k in pair], volume_percent=v.tolist(),
                               hull_clearance=expected["minimum_clearance"] if name == "aperture" else None,
                               voxels=[voxel_union(g.x[pair], g.normal[pair], radii, h) for h in
                                       (0.00625, 0.003125, 0.0015625)]))
        assert set(phases) == {"before", "aperture"}
    (run.HERE / "merger_audit.json").write_text(json.dumps(audits, indent=2) + "\n")


if __name__ == "__main__":
    main()
