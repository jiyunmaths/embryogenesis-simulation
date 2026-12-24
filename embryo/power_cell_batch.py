"""Batched power cells and the batched energy gradient (CPU or GPU, float64).

A drop-in alternative to `adjoint_site_gradient` of
`benchmarks/blastocyst_moving_lumen_icm.py`.  The reference rebuilds each perturbed
cell with Qhull (one halfspace intersection and one hull per cell).  Here every
perturbed cell of one gradient is built at once from its bounding planes:

* each pair of planes meets in a line, which is clipped against the cell's other
  planes; what is left is the shared edge and its length;
* a face area is half the sum of (edge length x signed in-plane distance from a
  point of the plane to the edge), and the volume a third of the sum of
  (face area x plane distance from an interior point).

No vertex list, hull or sort is needed, so the work is a few dense tensor
operations.  The perturbations, plane sets and energy bookkeeping follow the
reference exactly; only the polyhedron arithmetic differs.
"""
from __future__ import annotations

import numpy as np
import torch

TOL = 1e-12


def cell_measures(normals, offsets, valid):
    """Volume and face areas of cells {x : normals @ x <= offsets}; the origin must be interior.

    normals (B, K, 3) unit, offsets (B, K), valid (B, K) bool.  Returns volume (B,), areas (B, K).
    """
    B, K, _ = normals.shape
    normals = torch.where(valid[..., None], normals, torch.zeros_like(normals))
    offsets = torch.where(valid, offsets, torch.ones_like(offsets))
    k, j = torch.triu_indices(K, K, 1, device=normals.device)
    nk, nj = normals[:, k], normals[:, j]                                   # (B, P, 3)
    bk, bj = offsets[:, k], offsets[:, j]
    c = (nk*nj).sum(-1)
    s2 = 1. - c*c
    ok = valid[:, k] & valid[:, j] & (s2 > 1e-18)
    s2 = torch.where(ok, s2, torch.ones_like(s2))
    s = s2.sqrt()
    direction = torch.linalg.cross(nk, nj)/s[..., None]
    point = ((bk - c*bj)/s2)[..., None]*nk + ((bj - c*bk)/s2)[..., None]*nj
    a = direction @ normals.transpose(1, 2)                                 # (B, P, K)
    r = offsets[:, None, :] - point @ normals.transpose(1, 2)
    own = (torch.arange(K, device=normals.device)[None, :] == k[:, None]) | \
          (torch.arange(K, device=normals.device)[None, :] == j[:, None])
    live = valid[:, None, :] & ~own[None]
    inf = torch.full_like(a, float('inf'))
    ratio = r/torch.where(a.abs() > TOL, a, torch.ones_like(a))
    upper = torch.where(live & (a > TOL), ratio, inf).amin(-1)
    lower = torch.where(live & (a < -TOL), ratio, -inf).amax(-1)
    outside = (live & (a.abs() <= TOL) & (r < -1e-10)).any(-1)
    length = torch.where(ok & ~outside, (upper - lower).clamp_min(0.), torch.zeros_like(upper))
    length = torch.where(torch.isfinite(length), length, torch.zeros_like(length))
    areas = torch.zeros_like(offsets)
    areas.index_add_(1, k, .5*length*(bj - c*bk)/s)
    areas.index_add_(1, j, .5*length*(bk - c*bj)/s)
    return (areas*offsets).sum(-1)/3., areas


def _plan(n, near_o, near_e):
    """Rows (perturbed cell, rebuilt cell) with padded neighbour and envelope plane lists."""
    rows = []
    for i in range(n):
        for idx in np.unique(np.r_[i, near_o[i]]).astype(int):
            ko = np.unique(np.r_[near_o[idx], i]).astype(int)
            rows.append((i, idx, ko[ko != idx], np.asarray(near_e[idx], dtype=int)))
    ko_max = max(len(r[2]) for r in rows)
    ke_max = max(max(len(r[3]) for r in rows), 1)
    who = np.array([(r[0], r[1]) for r in rows])
    others = np.zeros((len(rows), ko_max), dtype=int)
    env = np.zeros((len(rows), ke_max), dtype=int)
    has_o = np.zeros(others.shape, dtype=bool)
    has_e = np.zeros(env.shape, dtype=bool)
    for q, (_, _, ko, ke) in enumerate(rows):
        others[q, :len(ko)], has_o[q, :len(ko)] = ko, True
        env[q, :len(ke)], has_e[q, :len(ke)] = ke, True
    return who, others, has_o, env, has_e


def gradient(sites, geom, env_normals, T_mat, W_vec, eps=1e-6, device='cpu', budget=8e6, info=None):
    """Energy gradient with respect to the sites at fixed cell volumes (same contract as the reference)."""
    n = len(sites)
    who, others, has_o, env, has_e = _plan(n, geom['near_o'], geom['near_e'])
    dev = torch.device(device)
    as_t = lambda x, kind=torch.float64: torch.as_tensor(np.asarray(x), dtype=kind, device=dev)
    s, w, hints = as_t(sites), as_t(geom['weights']), as_t(np.asarray(geom['hints']))
    en, eo = as_t(env_normals), as_t(geom['env_offsets'])
    T, W = as_t(T_mat), as_t(W_vec)
    moved, cell = as_t(who[:, 0], torch.long), as_t(who[:, 1], torch.long)
    oth, mo = as_t(others, torch.long), as_t(has_o, torch.bool)
    ev, me = as_t(env, torch.long), as_t(has_e, torch.bool)
    R = len(who)

    # pair tension counted once: from the rebuilt cell p to q unless q is rebuilt too and has the smaller index
    rebuilt = torch.zeros((n, n), dtype=torch.bool, device=dev)
    rebuilt[moved, cell] = True
    both = rebuilt[moved][torch.arange(R, device=dev)[:, None], oth]
    tension = torch.where(mo & ~(both & (cell[:, None] > oth)), T[cell[:, None], oth], torch.zeros((), dtype=torch.float64, device=dev))

    # eight perturbations per row: weight +-, then x, y, z +-
    shift = torch.zeros((8, 4), dtype=torch.float64, device=dev)
    for q in range(4):
        shift[2*q, q], shift[2*q + 1, q] = eps, -eps
    energy = torch.empty((8, R), dtype=torch.float64, device=dev)
    volume = torch.empty((8, R), dtype=torch.float64, device=dev)
    K = others.shape[1] + env.shape[1]
    step = max(1, int(budget/(4*K*K*(K - 1))))                 # rows per pass: 8 cells x K(K-1)/2 lines x K planes
    for start in range(0, R, step):
        sl = slice(start, start + step)
        m, c, o = moved[sl], cell[sl], oth[sl]
        hit_o = (o == m[:, None])[None, :, :, None]                         # neighbour is the perturbed cell
        hit_c = (c == m)[None, :, None]
        so = s[o][None] + hit_o*shift[:, None, None, 1:]                    # (8, r, Ko, 3)
        wo = w[o][None] + hit_o[..., 0]*shift[:, None, None, 0]
        sc = s[c][None] + hit_c*shift[:, None, 1:]                          # (8, r, 3)
        wc = w[c][None] + hit_c[..., 0]*shift[:, None, 0]
        raw = 2.*(so - sc[:, :, None])
        lens = torch.linalg.norm(raw, dim=-1).clamp_min(1e-300)
        un = raw/lens[..., None]
        off = ((so*so).sum(-1) - (sc*sc).sum(-1)[..., None] - wo + wc[..., None])/lens
        origin = hints[c][None].expand(8, -1, -1)
        off = off - (un*origin[:, :, None]).sum(-1)
        e_n = en[ev[sl]][None].expand(8, -1, -1, -1)
        e_o = eo[ev[sl]][None] - (e_n*origin[:, :, None]).sum(-1)
        normals = torch.cat((un, e_n), 2).flatten(0, 1)
        offsets = torch.cat((off, e_o), 2).flatten(0, 1)
        valid = torch.cat((mo[sl], me[sl]), 1)[None].expand(8, -1, -1).flatten(0, 1)
        vol, areas = cell_measures(normals, offsets, valid)
        ko = o.shape[1]
        areas = areas.view(8, -1, areas.shape[-1])
        energy[:, sl] = W[c][None]*areas[:, :, ko:].sum(-1) + (tension[sl][None]*areas[:, :, :ko]).sum(-1)
        volume[:, sl] = vol.view(8, -1)
    if info is not None:
        info.update(rows=R, cells=8*R, planes=others.shape[1] + env.shape[1], empty=int((volume <= 0.).sum()))

    dE = torch.zeros((8, n), dtype=torch.float64, device=dev).index_add_(1, moved, energy)
    dV = torch.zeros((8, n, n), dtype=torch.float64, device=dev)
    dV[:, moved, cell] = volume
    dE_dw = ((dE[0] - dE[1])/(2.*eps))[:-1]
    d = torch.cdist(s, s)
    d.fill_diagonal_(1.)
    cond = as_t(geom['areas'])/(2.*d)
    cond.fill_diagonal_(0.)
    J = (torch.diag(cond.sum(1)) - cond)[:-1, :-1]
    lam = torch.cat((torch.linalg.solve(J.T, dE_dw), torch.zeros(1, dtype=torch.float64, device=dev)))
    grad = torch.stack([(dE[2*q] - dE[2*q + 1])/(2.*eps) - ((dV[2*q] - dV[2*q + 1])/(2.*eps)) @ lam for q in (1, 2, 3)], 1)
    return grad.cpu().numpy()
