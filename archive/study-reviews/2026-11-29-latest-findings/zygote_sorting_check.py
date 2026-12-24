"""Post hoc check (Claude review, 30 Nov): do N-high and G-high cells move apart (physical sorting)
in zygote-to-tissue-v2? Read-only; chosen after outcomes. Per-cell phase-weighted centroids at t = 27.
Reports, per branch and cue labels from comparison.json: mean radial distance from the tissue centre
by profile, and mean nearest-unlike-neighbour centroid distance relative to nearest-like distance."""
import json, sys
import numpy as np
root = sys.argv[1]
comp = json.load(open(f"{root}/comparison.json"))
n = 120
g = (np.arange(n) + 0.5) / n - 0.5
pairs = {"control": ["zero", "plus", "minus"], "zero": ["zero"], "plus": ["plus"], "minus": ["minus"]}
for branch, cues in pairs.items():
    z = np.load(f"{root}/{branch}/latest.npz", allow_pickle=True)
    addr = json.loads(str(z["addresses"])); ids = z["ids"]; phi = z["phi"]
    cent = []
    for k in range(len(ids)):
        p = phi[k].astype(float); m = p.sum()
        cent.append([(p.sum((1, 2)) * g).sum() / m, (p.sum((0, 2)) * g).sum() / m, (p.sum((0, 1)) * g).sum() / m])
    cent = np.array(cent); c0 = cent.mean(0); rad = np.linalg.norm(cent - c0, axis=1)
    D = np.linalg.norm(cent[:, None] - cent[None], axis=2); np.fill_diagonal(D, np.inf)
    for cue in cues:
        lab = np.array([comp["branches"][branch]["profiles"][cue]["addresses"][addr[str(i)]] for i in ids])
        like = np.array([D[i][lab == lab[i]].min() for i in range(len(ids))])
        unl = np.array([D[i][lab != lab[i]].min() for i in range(len(ids))])
        print(json.dumps({"branch": branch, "cue": cue, "N_radius": round(rad[lab == 1].mean(), 5),
              "G_radius": round(rad[lab == -1].mean(), 5), "unlike_over_like_nn": round(float(unl.mean() / like.mean()), 4)}))
    del phi, z
