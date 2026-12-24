"""Post hoc check (Claude review, 30 Nov): half-embryo polar asymmetry in zygote-to-tissue-v2.

Read-only. Loads each branch's t = 27 phase fields, splits cells by founder (first address bit),
and measures along the first spindle axis:
  - founder-centroid separation,
  - tissue occupancy skewness (third moment) along the axis,
  - each half's mean transverse radius (sqrt of mean squared distance from the axis).
The registered axis-ratio readout is reflection-symmetric and cannot see these.
This analysis was chosen after the outcomes were seen.
"""
import json
import sys

import numpy as np

root = sys.argv[1]
axis = np.array(json.load(open(f"{root}/cue.json"))["axis"])
axis /= np.linalg.norm(axis)
n = 120
grid = (np.arange(n) + 0.5) / n - 0.5
X, Y, Z = np.meshgrid(grid, grid, grid, indexing="ij")
P = np.stack([X, Y, Z], -1).reshape(-1, 3)

for branch in ["control", "zero", "plus", "minus"]:
    z = np.load(f"{root}/{branch}/latest.npz", allow_pickle=True)
    addr = json.loads(str(z["addresses"]))
    ids = z["ids"]
    phi = z["phi"]
    founder = np.array([int(addr[str(i)][0]) for i in ids])
    fate = z["fate"]
    w = {f: phi[founder == f].sum(0).reshape(-1).astype(float) for f in (0, 1)}
    tot = w[0] + w[1]
    c = (tot[:, None] * P).sum(0) / tot.sum()
    s = (P - c) @ axis
    var = (tot * s**2).sum() / tot.sum()
    skew = (tot * s**3).sum() / tot.sum() / var**1.5
    out = {"branch": branch, "skew": round(float(skew), 5)}
    for f in (0, 1):
        m = w[f].sum()
        sf = (w[f] * s).sum() / m
        perp = (P - c) - np.outer(s, axis)
        r2 = (w[f] * (perp**2).sum(1)).sum() / m
        out[f"f{f}_centroid"] = round(float(sf), 5)
        out[f"f{f}_vol"] = round(float(m / n**3), 5)
        out[f"f{f}_transverse_r"] = round(float(np.sqrt(r2)), 5)
    out["separation"] = round(out["f1_centroid"] - out["f0_centroid"], 5)
    print(json.dumps(out))
    del phi, z
