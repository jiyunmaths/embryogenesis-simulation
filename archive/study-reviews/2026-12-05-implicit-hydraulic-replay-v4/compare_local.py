"""Compare the independent cold restarts at the tighter failure-window state."""
import hashlib
import json
from pathlib import Path

import numpy as np

P = Path(__file__).resolve().parent
digest = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
reports = [json.loads((P / f"local-{method}.json").read_text()) for method in ("BDF", "Radau")]
assert all(x["complete"] and x["factor"] == .1 for x in reports)
assert all(x["runner_sha256"] == digest(P / "run.py") for x in reports)
assert all(x["checkpoint"] == "restart-tight-44.5.pkl" for x in reports)
with np.load(P / "local-BDF.npz") as a, np.load(P / "local-Radau.npz") as b:
    np.testing.assert_array_equal(a["time"], b["time"])
    error = float(abs(a["state"] - b["state"]).max())
    endpoint_error = float(abs(a["endpoint"] - b["endpoint"]).max())
    interval = [float(a["time"][0]), float(a["time"][-1])]
    observations = len(a["time"])
result = dict(
    passed=bool(max(error, endpoint_error) <= 1e-6
                and all(x["native_storage"] == 0. for x in reports)),
    maximum_full_state_difference=error,
    endpoint_difference=endpoint_error,
    interval=interval,
    observations=observations,
    factor=.1,
    checkpoint_sha256=digest(P / "restart-tight-44.5.pkl"),
    source_sha256=digest(P / "run.py"),
    scope="Cold failure-window restart; not the full replay",
)
(P / "local-comparison.json").write_text(json.dumps(result, indent=2) + "\n")
print(json.dumps(result, indent=2))
assert result["passed"], "Independent cold restarts do not agree"
