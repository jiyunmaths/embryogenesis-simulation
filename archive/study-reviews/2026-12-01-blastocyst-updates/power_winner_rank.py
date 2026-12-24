"""Post hoc (Claude review, 1 Dec 2026): area and connectivity rank of each reported winner in blastocyst-power-network-v3.
Read-only, CPU. Connectivity = number of foam vertices on the contact polygon (port count, B_pv row sum) and the
diagonal of the Schur-complement conductance K_eff, both computed with the study's own reconstruction."""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, '.')
import benchmarks.blastocyst_power_network as pn  # noqa: E402

ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
S = json.load(open(ROOT / 'blastocyst-power-network-v3/summary.json'))['whole_embryo']
ckpts = {f'h{h}': ROOT / 'fresh-spatial-cue-inheritance-v1' / f'h{h}' / 'latest.npz' for h in range(1301, 1307)}
ckpts['h1307_zero'] = ROOT / 'zygote-to-tissue-v2' / 'zero' / 'latest.npz'


def rank_desc(x, k):
    return int(np.sum(x > x[k]))  # 0 = largest


for tag, path in ckpts.items():
    emb = pn.reconstruct_power_embryo(path)
    ids = emb['ids']
    n_p = emb['n_contacts']
    key = {tuple(sorted((int(ids[i]), int(ids[j])))): k for k, (i, j) in enumerate(emb['pairs'])}
    a = emb['areas_p']
    ports = np.asarray(emb['B_pv'].sum(axis=1)).ravel()
    A_v = emb['L_pj'].copy()
    A_v[np.diag_indices(emb['n_foam_vertices'])] += pn.G_PORT * (emb['B_pv'].T @ np.ones(n_p))
    M = np.linalg.solve(A_v, emb['B_pv'].T * pn.G_PORT)
    K = pn.G_PORT * (np.eye(n_p) - emb['B_pv'] @ M)
    kd = np.diag(K)
    buried = ~emb['exposed']
    for run in (f'{tag}_backbone_sealed_unif_+1', f'{tag}_backbone_sealed_NG_0'):
        if run not in S:
            continue
        w = tuple(sorted(S[run]['fine']['winner_cell_ids']))
        k = key[w]
        line = (f"{run}: winner {list(w)} area rank {rank_desc(a, k)}/{n_p}, ports {int(ports[k])} (rank {rank_desc(ports, k)}),"
                f" K_diag rank {rank_desc(kd, k)}, buried {bool(buried[k])}")
        if 'NG' in run:
            fb = emb['feedback_spec']
            rho = np.tanh(np.log(emb['n_conc'] / fb['n_star']))
            g = np.array([2.0 + fb['cg'] * (rho[i] + rho[j]) for i, j in emb['pairs']])
            tied = np.where(g < g.min() + 1e-3)[0]
            line += (f"; among {len(tied)} min-tension pockets: area rank {int(np.sum(a[tied] > a[k]))},"
                     f" ports rank {int(np.sum(ports[tied] > ports[k]))}, K_diag rank {int(np.sum(kd[tied] > kd[k]))}")
        print(line)
    sys.stdout.flush()
