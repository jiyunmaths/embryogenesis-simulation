"""Post hoc check (Claude review, 1 Dec 2026) of blastocyst-power-network-v3. Read-only; CPU.

Chosen after the outcomes were seen. For each reconstructed embryo it asks:
  1. Uniform tension, +1% area seed: is the winner simply the largest-area (largest initial volume) contact?
  2. N/G tension (1307): where does the winner [83, 84] rank by pocket tension gamma_p? How many pockets tie near the minimum?
  3. Null for 'off-centre': eccentricity of every contact position (and buried ones) relative to the envelope centre.
  4. Equal start, uniform tension, with 1e-9 random volume noise (3 seeds): is the equal state unstable, and which pocket wins?
  5. N/G tension contrast scaled by 0.1 and 0.01 (+1% seed): at what contrast does the geometric seed win back?
Uses the study's own reconstruction and solver (imported, unmodified). Writes nothing outside stdout.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, '.')
import benchmarks.blastocyst_power_network as pn  # noqa: E402

ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
ckpts = {f'h{h}': ROOT / 'fresh-spatial-cue-inheritance-v1' / f'h{h}' / 'latest.npz' for h in range(1301, 1307)}
ckpts['h1307_zero'] = ROOT / 'zygote-to-tissue-v2' / 'zero' / 'latest.npz'

mode = sys.argv[1] if len(sys.argv) > 1 else 'static'


def ecc_of(emb, idx):
    return np.linalg.norm(emb['positions'][idx] - emb['center0'], axis=-1) / emb['r_env']


def static(tag, emb):
    a = emb['areas_p']
    order = np.argsort(-a)
    ids = emb['ids']
    pair = lambda k: [int(ids[emb['pairs'][k][0]]), int(ids[emb['pairs'][k][1]])]
    e_all = ecc_of(emb, np.arange(emb['n_contacts']))
    buried = ~emb['exposed']
    print(f"{tag}: n={emb['n_contacts']} largest-area pockets {[pair(k) for k in order[:3]]}"
          f" area z-top {a[order[0]] / a.mean():.3f}x mean, next {a[order[1]] / a.mean():.3f}x")
    print(f"   contact ecc: median {np.median(e_all):.3f}, frac>=0.22 {np.mean(e_all >= 0.22):.3f},"
          f" buried median {np.median(e_all[buried]):.3f}, buried frac>=0.22 {np.mean(e_all[buried] >= 0.22):.3f};"
          f" largest-area contact ecc {e_all[order[0]]:.3f} buried {bool(buried[order[0]])}")
    if emb['n_conc'] is not None:
        fb = emb['feedback_spec']
        rho = np.tanh(np.log(emb['n_conc'] / fb['n_star']))
        g = np.array([2.0 + fb['cg'] * (rho[i] + rho[j]) for i, j in emb['pairs']])
        og = np.argsort(g)
        k83 = [k for k in range(len(g)) if sorted(pair(k)) == [83, 84]][0]
        rank = int(np.where(og == k83)[0][0])
        print(f"   gamma_p range {g.min():.4f}-{g.max():.4f}; [83,84] gamma_p {g[k83]:.5f} rank {rank} of {len(g)};"
              f" pockets within 0.001 of min: {int(np.sum(g < g.min() + 1e-3))}; within 0.01: {int(np.sum(g < g.min() + 1e-2))}")
        print(f"   lowest-gamma pockets: {[(pair(k), round(float(g[k]), 5), round(float(a[k] / a.mean()), 3), bool(buried[k])) for k in og[:6]]}")
        print(f"   [83,84] area {a[k83] / a.mean():.3f}x mean, ecc {e_all[k83]:.3f}, buried {bool(buried[k83])}")


def run_variant(emb, gamma_p, v_init, n_p):
    """Same rhs/jac as pn.solve_whole_embryo backbone sealed, but with supplied gamma_p and initial volumes."""
    n_v = emb['n_foam_vertices']
    A_v = emb['L_pj'].copy()
    A_v[np.diag_indices(n_v)] += pn.G_PORT * (emb['B_pv'].T @ np.ones(n_p))
    M = np.linalg.solve(A_v, emb['B_pv'].T * pn.G_PORT)
    K = pn.G_PORT * (np.eye(n_p) - emb['B_pv'] @ M)
    K = 0.5 * (K + K.T)
    np.fill_diagonal(K, 0.0)
    K[np.diag_indices(n_p)] = -K.sum(axis=1)
    from scipy.integrate import solve_ivp

    def rhs(t, v):
        p, _, pf, _ = pn.pv_laws(v, gamma_p)
        return pf * pn.J_PUMP - K @ (p - p[0])

    def jac(t, v):
        _, dp, _, dpf = pn.pv_laws(v, gamma_p)
        J = -K * dp[None, :]
        J[np.diag_indices(n_p)] += dpf * pn.J_PUMP
        return J

    s = solve_ivp(rhs, (0, pn.HORIZON), v_init, method='BDF', jac=jac, rtol=1e-8, atol=1e-10)
    v = s.y[:, -1]
    return int(np.argmax(v)), float(v.max() / v.sum())


def dynamic(tag, emb):
    n_p = emb['n_contacts']
    ids = emb['ids']
    pair = lambda k: [int(ids[emb['pairs'][k][0]]), int(ids[emb['pairs'][k][1]])]
    a = emb['areas_p']
    z = (a - a.mean()) / a.std()
    z /= np.max(np.abs(z))
    for seed in (1, 2, 3):
        rng = np.random.default_rng(seed)
        v0 = pn.VSTAR * (1 + 1e-9 * rng.standard_normal(n_p))
        k, sh = run_variant(emb, np.full(n_p, 2.0), v0, n_p)
        print(f"{tag} uniform equal+1e-9 noise seed {seed}: winner {pair(k)} share {sh:.4f} ecc {ecc_of(emb, k):.3f}")
    if emb['n_conc'] is not None:
        fb = emb['feedback_spec']
        rho = np.tanh(np.log(emb['n_conc'] / fb['n_star']))
        r0 = 1 + 0.01 * z
        v0 = n_p * pn.VSTAR * r0 ** 3 / np.sum(r0 ** 3)
        for scale in (1.0, 0.1, 0.03, 0.01):
            g = np.array([2.0 + scale * fb['cg'] * (rho[i] + rho[j]) for i, j in emb['pairs']])
            k, sh = run_variant(emb, g, v0, n_p)
            print(f"{tag} NG tension x{scale} (+1% seed): winner {pair(k)} share {sh:.4f}")


for tag, path in ckpts.items():
    if mode == 'dynamic' and tag != 'h1307_zero':
        continue
    emb = pn.reconstruct_power_embryo(path)
    (static if mode == 'static' else dynamic)(tag, emb)
    sys.stdout.flush()
