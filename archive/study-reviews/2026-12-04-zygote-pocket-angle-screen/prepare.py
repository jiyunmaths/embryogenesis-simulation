"""Reproduce the previously published histories and export live hydraulic inputs."""
from concurrent.futures import ProcessPoolExecutor
from dataclasses import fields
import hashlib
import importlib.util
import inspect
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "2026-12-04-zygote-closed-loop"
SEEDS = (1314, 1315)
PINS = {
    "run.py": "d1f17865dbbcacce99ec737336c839fcb23b7f30c5b78ef7ef22e2325cb827e6",
    "geometry.py": "e79e0d4726f92fdd6e304701b8f3ff18161dc00167562d9497e13b580a6928d3",
    "branches/1314-full-0.5.json": "9b341865ab768aa51e5f8b78c765bd1448243a94d43e9b560e358d98f8c19af8",
    "branches/1315-full-0.5.json": "336b4f229d723cd54aedf8268eba71676d1808793f8c0c50045ed156b9984d13",
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load():
    for name, expected in PINS.items():
        if digest(SOURCE / name) != expected:
            raise ValueError(f"Archived source mismatch: {name}")
    if str(SOURCE) not in sys.path:
        sys.path.insert(0, str(SOURCE))
    spec = importlib.util.spec_from_file_location("zygote_closed_loop", SOURCE / "run.py")
    model = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = model
    spec.loader.exec_module(model)
    return model, sys.modules["geometry"]


def prepare(seed):
    model, _ = load()
    recorded = []
    arrays = {}
    native = model.hydraulic

    def observe(g, state, stress, supply, load, rho, seal, dt, small, arm):
        frame = inspect.currentframe().f_back
        t, normals = (frame.f_locals[name] for name in ("t", "normals"))
        tag = f"{len(recorded):03d}:"
        recorded.append([float(t), float(dt), float(seal)])
        for item in fields(g):
            arrays[tag+item.name] = np.asarray(getattr(g, item.name))
        for key, val in (("fluid", state), ("stress", stress), ("supply", supply),
                         ("load", load), ("rho", rho), ("outer_normals", normals)):
            arrays[tag+key] = val.copy()
        return native(g, state, stress, supply, load, rho, seal, dt, small, arm)

    with patch.object(model, "hydraulic", observe):
        result, *_ = model.run(seed, "full", .5)
    expected = json.loads((SOURCE / f"branches/{seed}-full-0.5.json").read_text())
    assert result["division"] == expected["division"]
    for a, b in zip(result["snapshots"], expected["snapshots"], strict=True):
        assert (a["t"], a["addresses"], a["labels"], a["wet"], a["apertures"]) == (
            b["t"], b["addresses"], b["labels"], b["wet"], b["apertures"])
        np.testing.assert_allclose([a["water"], a["env_axis"]], [b["water"], b["env_axis"]], rtol=0, atol=1e-10)
        np.testing.assert_allclose(a["state"], b["state"], rtol=0, atol=1e-10)
    assert {18.,24.} <= {t for t,_,_ in recorded}
    path = HERE / f"checkpoint_{seed}.npz"
    np.savez_compressed(path, epochs=np.array(recorded), **arrays)
    print(seed, len(recorded), "verified checkpoints", digest(path), flush=True)


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=2) as pool:
        list(pool.map(prepare, SEEDS))
