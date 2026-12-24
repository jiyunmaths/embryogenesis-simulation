"""Claude review, 1 Dec 2026 (post hoc, read-only, CPU). In 1307 zero: where are the 88 minimum-tension (G-G) pockets,
and how far apart are the NG winners at different tension gains and the uniform winner?"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, '.')
import benchmarks.blastocyst_power_network as pn  # noqa: E402

p = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-to-tissue-v2/zero/latest.npz')
emb = pn.reconstruct_power_embryo(p)
with np.load(p) as z:
    addr = json.loads(str(z['addresses']))
ids = emb['ids']
founder = np.array([int(addr[str(int(i))][0]) for i in ids])
fb = emb['feedback_spec']
rho = np.tanh(np.log(emb['n_conc'] / fb['n_star']))
g = np.array([2.0 + fb['cg'] * (rho[i] + rho[j]) for i, j in emb['pairs']])
tied = np.where(g < g.min() + 1e-3)[0]
pos = emb['positions']
R = emb['r_env']
key = {tuple(sorted((int(ids[i]), int(ids[j])))): k for k, (i, j) in enumerate(emb['pairs'])}
f_t = np.array([[founder[i], founder[j]] for i, j in (emb["pairs"][k] for k in tied)])
print(f"G-G (min tension) pockets: {len(tied)}; both cells founder 0: {int(np.sum((f_t == 0).all(1)))},"
      f" both founder 1: {int(np.sum((f_t == 1).all(1)))}, mixed: {int(np.sum(f_t[:, 0] != f_t[:, 1]))}")
c = pos[tied].mean(0)
print(f"G-G pocket centroid offset from envelope centre {np.linalg.norm(c - emb['center0']) / R:.3f} R_env;"
      f" RMS spread about it {np.sqrt(((pos[tied] - c) ** 2).sum(1).mean()) / R:.3f} R_env;"
      f" all-contact RMS spread {np.sqrt(((pos - pos.mean(0)) ** 2).sum(1).mean()) / R:.3f} R_env")
w = {n: key[k] for n, k in (('NG x1 [83,84]', (83, 84)), ('NG x0.01-0.03 [67,114]', (67, 114)), ('uniform +1 [98,113]', (98, 113)))}
names = list(w)
for a in range(3):
    for b in range(a + 1, 3):
        print(f"{names[a]} to {names[b]}: {np.linalg.norm(pos[w[names[a]]] - pos[w[names[b]]]) / R:.3f} R_env")
d = np.linalg.norm(pos[tied][:, None] - pos[tied][None], axis=-1) / R
print(f"pairwise distance among G-G pockets: median {np.median(d[np.triu_indices(len(tied), 1)]):.3f}, max {d.max():.3f} R_env")
