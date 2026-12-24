"""Recover the full t=16 water, salt, and activation state from the locked replay."""
import importlib.util
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
PRE = HERE.parent / "2026-12-04-zygote-cavity-merger"


def earlier():
    spec = importlib.util.spec_from_file_location("zygote_cavitation", PRE / "run.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    for name, sha in {
        "run.py": "7e8d2295452bba28ec16c3b6cd272c7e886be5d98ebefacefd7fca9843f6207a",
        "geometry_1311.npz": "c590be1990d684b5400ee4146e04704106eff92318f4ebb2de39af02d56a0dc1",
        "history_1311.json": "1d4cd99f096b50bc5c9805a059fbe90bfe7be84c3a14eb1a10b7a3ee540d6117",
        "merger_audit.json": "27b4545cccef4a627ccca14a1b7e6ddb4db2e1f79e7011069389b2292237e875",
    }.items():
        if module.digest(PRE / name) != sha:
            raise ValueError(f"Source changed: {name}")
    return module


def main():
    import inspect

    ref = earlier()
    resource = ref.load_resources()
    steps, _ = ref.pack_history(1311)
    last = steps[-1]
    g = last["geom"]
    assert last["t"] == 15 and last["n"] == 64
    with np.load(PRE / "geometry_1311.npz") as data:
        for name in g.__dataclass_fields__:
            np.testing.assert_allclose(getattr(g, name), data[name], atol=1e-11) if name != "pairs" else (
                np.testing.assert_array_equal(g.pairs, data[name]))
    checkpoint = {}
    original = ref.increments

    def visit(geometry, arm, state, active, supply, labels, step):
        if geometry is g:
            frame = inspect.currentframe().f_back
            t = frame.f_locals["t"]
            if abs(t - 16.0) < 1e-10:
                checkpoint.update(state=state.copy(), supply=supply.copy(),
                                  stress=frame.f_locals["stress"].copy(),
                                  load=frame.f_locals["load"].copy(),
                                  old_labels=frame.f_locals["old_labels"].copy())
        return original(geometry, arm, state, active, supply, labels, step)

    with patch.object(ref, "END", 16.5), patch.object(ref, "increments", visit):
        result, _ = ref.simulate(resource, steps, ref.ARMS["core"], .02)
    event = json.loads((PRE / "history_1311.json").read_text())["records"]["core:0.02"]["events"][0]
    assert result["events"] == [event]
    audit = json.loads((PRE / "merger_audit.json").read_text())
    pair = np.array(event["edges"]).ravel()
    expected = next(r["volume_percent"] for r in audit if r["dt"] == .02 and r["phase"] == "before")
    np.testing.assert_allclose(checkpoint["state"][pair, 0], expected, atol=1e-13)
    np.savez_compressed(HERE / "checkpoint_t16.npz", pair=pair, **checkpoint)


if __name__ == "__main__":
    main()
