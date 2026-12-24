"""Static, pre-registered nested FE force/metric diagnostic; no dynamics."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.spatial import ConvexHull
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import splu

from embryo.rim_force_balance import topology, area_gradient, volume_gradient
from benchmarks.rim_uniform_refinement import PARENT, uniform_refine

PROTOCOL = Path('docs/rim_force_metric_protocol.md')
MOBILITY = .05
SCALE = np.array([1., 1.25, .8])


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def orient_hull(x):
    faces = ConvexHull(x).simplices.copy()
    for f in faces:
        a, b, c = x[f]
        if np.cross(b-a, c-a) @ (a+b+c) < 0:
            f[1], f[2] = f[2], f[1]
    return faces


def shell(x, faces):
    return [np.asarray(faces, dtype=int)], np.empty((0, 3), dtype=int)


def octahedron():
    x = np.vstack((np.eye(3), -np.eye(3))) * SCALE
    return x, *shell(x, orient_hull(x))


def icosahedron():
    p = (1+np.sqrt(5))/2
    raw = np.array([(0, a, b*p) for a in (-1, 1) for b in (-1, 1)] +
                   [(a, b*p, 0) for a in (-1, 1) for b in (-1, 1)] +
                   [(b*p, 0, a) for a in (-1, 1) for b in (-1, 1)], float)
    x = raw/np.linalg.norm(raw, axis=1)[:, None]*SCALE
    return x, *shell(x, orient_hull(x))


def refine(x, cells, interface, projected=False):
    y, cc, ii, edges = uniform_refine(x, cells, interface)
    if projected:
        unit = y / SCALE
        unit /= np.linalg.norm(unit, axis=1)[:, None]
        y = unit*SCALE
    return y, cc, ii, edges


def prolongation(n, nf, edges):
    rows = list(range(n)); cols = list(range(n)); values = [1.] * n
    for (i, j), k in edges.items():
        rows.extend((k, k)); cols.extend((i, j)); values.extend((.5, .5))
    return coo_matrix((values, (rows, cols)), shape=(nf, n)).tocsr()


def assemble(x, cells):
    patches = topology(cells)
    energy = 0.; gradient = np.zeros_like(x); weights = np.zeros(len(x))
    for key, faces in patches.items():
        gamma = 1. if key[0] == 'free' else 2.4
        areas, g = area_gradient(x, faces)
        energy += gamma*areas.sum(); gradient += gamma*g
        np.add.at(weights, faces.ravel(), np.repeat(areas/3, 3))
    volumes, vgradient = zip(*(volume_gradient(x, f) for f in cells))
    if np.any(weights <= 0):
        raise ValueError('Non-positive physical area weight')
    return dict(E=float(energy), V=np.array(volumes), g=gradient,
                v=np.array(vgradient), m=weights)


def constrained(g, v, solve):
    # A generic scalar mass matrix acts independently on the three coordinates.
    sg = solve(g)
    sv = np.array([solve(row) for row in v])
    gram = np.einsum('kij,lij->kl', v, sv)
    load = np.einsum('kij,ij->k', v, sg)
    pressure = np.linalg.solve(gram, load)
    residual = g - np.einsum('k,kij->ij', pressure, v)
    velocity = -MOBILITY * solve(residual)
    rate = float(-np.sum(residual*velocity))
    return dict(rate=rate, pressure=pressure, velocity=velocity,
                constraint=np.einsum('kij,ij->k', v, velocity))


def full(a):
    return constrained(a['g'], a['v'], lambda b: b/a['m'][:, None])


def normerr(a, b):
    return float(np.linalg.norm(a-b)/max(np.linalg.norm(a), np.linalg.norm(b), 1e-30))


def finite_difference(x, cells, a, seed):
    rng = np.random.default_rng(seed); d = rng.normal(size=x.shape)
    d /= np.linalg.norm(d)
    step = 1e-6
    plus, minus = assemble(x+step*d, cells), assemble(x-step*d, cells)
    observed = np.r_[(plus['E']-minus['E'])/(2*step), (plus['V']-minus['V'])/(2*step)]
    predicted = np.r_[np.sum(a['g']*d), np.einsum('kij,ij->k', a['v'], d)]
    return dict(analytic=predicted.tolist(), finite_difference=observed.tolist(), relative_error=normerr(observed, predicted))


def record(a):
    result = full(a)
    return dict(energy=a['E'], volumes=a['V'].tolist(), rate=result['rate'],
                pressures=result['pressure'].tolist(),
                max_speed=float(np.linalg.norm(result['velocity'], axis=1).max()),
                constraint_max=float(np.abs(result['constraint']).max()), vertices=len(a['m']))


def exact_pair(x, cells, ii):
    y, cc, jj, edges = refine(x, cells, ii)
    p = prolongation(len(x), len(y), edges)
    a, b = assemble(x, cells), assemble(y, cc)
    geometry_error = float(np.max(np.abs(p @ x-y)))
    grad_err = normerr(a['g'], p.T @ b['g'])
    volume_err = max(normerr(v, p.T @ w) for v, w in zip(a['v'], b['v']))
    mass_err = normerr(a['m'], p.T @ b['m'])
    matrix = (p.T @ diags(b['m']) @ p).tocsc()
    factor = splu(matrix)
    restricted = constrained(p.T @ b['g'], np.array([p.T @ v for v in b['v']]), factor.solve)
    ca, fb = full(a), full(b)
    # Supplementary exact-subspace Jensen check, separate from registered gates.
    # diag(m_c)-P.T diag(m_f) P is a weighted graph Laplacian when the
    # prolongation is nonnegative and every row sums to one.
    difference = diags(a['m']).tocsc()-matrix
    offdiag = difference-diags(difference.diagonal()).tocsc()
    max_offdiag = max(0., float(offdiag.data.max())) if offdiag.nnz else 0.
    metric_check = dict(minimum_diagonal=float(difference.diagonal().min()),
                        maximum_positive_offdiagonal=max_offdiag,
                        max_absolute_row_sum=float(np.abs(np.asarray(difference.sum(axis=1))).max()),
                        rate_order_holds=bool(ca['rate'] <= restricted['rate']+1e-10*max(abs(restricted['rate']), 1e-30)))
    scale = max(abs(fb['rate']), 1e-30)
    gates = dict(vertices_from_prolongation=geometry_error <= 1e-13,
                 energy=normerr(np.array([a['E']]), np.array([b['E']])) <= 1e-12,
                 volume=normerr(a['V'], b['V']) <= 1e-12,
                 energy_gradient=grad_err <= 1e-11,
                 volume_gradient=volume_err <= 1e-11,
                 weights=mass_err <= 1e-11,
                 subspace_bound=restricted['rate'] <= fb['rate']+1e-10*scale)
    return (dict(gates=gates, maximum_vertex_error=geometry_error,
                 signed_volume_differences=(b['V']-a['V']).tolist(),
                 gradient_relative_error=grad_err, volume_gradient_relative_error=volume_err,
                 weight_relative_error=mass_err, coarse=record(a), fine=record(b),
                 restricted_rate=restricted['rate'],
                 coarse_to_restricted_metric_change=restricted['rate']-ca['rate'],
                 unrestricted_new_dof_gap=fb['rate']-restricted['rate'],
                 supplementary_metric_jensen=metric_check,
                 restricted_constraint_max=float(np.max(np.abs(restricted['constraint'])))),
            (y, cc, jj, edges))


def run(out):
    out = Path(out); out.mkdir(parents=True, exist_ok=False)
    paths = [PROTOCOL, Path(__file__), PARENT, Path('benchmarks/rim_uniform_refinement.py'),
             Path('embryo/rim_force_balance.py'), Path('tests/test_rim_force_metric_diagnostic.py')]
    pins = {str(p): sha(p) for p in paths}
    with np.load(PARENT, allow_pickle=False) as z:
        x = z['vertices'].copy(); cells = [z['cell_faces_0'].copy(), z['cell_faces_1'].copy()]
        ii = z['interface_faces'].copy()
    result = dict(protocol=str(PROTOCOL), pins=pins, cases={}, derivative_checks={}, arrays={})
    pair, (fine, fcells, fi, _) = exact_pair(x, cells, ii)
    result['cases']['doublet'] = pair
    for name, v, c in [('doublet_coarse', x, cells), ('doublet_fine', fine, fcells)]:
        result['derivative_checks'][name] = finite_difference(v, c, assemble(v, c), 20261115)
    # NPZ files allow an independent reader to reconstruct all fixtures.
    for name, v, c, interface in [('doublet_coarse', x, cells, ii), ('doublet_fine', fine, fcells, fi)]:
        path = out/(name+'.npz')
        with path.open('xb') as f:
            np.savez_compressed(f, vertices=v, interface=interface, **{f'cell_{k}': a for k, a in enumerate(c)})
        result['arrays'][name] = sha(path)
    for shape in ('faceted', 'smooth'):
        x, cells, ii = octahedron() if shape == 'faceted' else icosahedron()
        if shape == 'smooth':
            x, cells, ii, _ = refine(x, cells, ii, projected=True)
        result['derivative_checks'][shape] = finite_difference(x, cells, assemble(x, cells), 20261115)
        seq = []; pairs = []
        for level in range(4):
            seq.append(record(assemble(x, cells)))
            path = out/(shape+f'_{level}.npz')
            with path.open('xb') as f: np.savez_compressed(f, vertices=x, interface=ii, cell_0=cells[0])
            result['arrays'][shape+f'_{level}'] = sha(path)
            if level < 3:
                if shape == 'faceted':
                    p, next_mesh = exact_pair(x, cells, ii); pairs.append(p)
                    x, cells, ii, _ = next_mesh
                else:
                    x, cells, ii, _ = refine(x, cells, ii, projected=True)
        case = dict(levels=seq, exact_pairs=pairs)
        if shape == 'smooth':
            rates = [v['rate'] for v in seq]
            changes = [abs(rates[i+1]-rates[i]) for i in range(3)]
            case['final_change_smaller'] = bool(changes[2] < changes[1])
            case['changes'] = changes
            case['finite_nonnegative'] = bool(np.all(np.isfinite(rates)) and min(rates) >= 0)
        result['cases'][shape] = case
    result['derivative_gate'] = all(v['relative_error'] <= 1e-7 for v in result['derivative_checks'].values())
    result['exact_pair_gates'] = all(all(p['gates'].values()) for p in [result['cases']['doublet'], *result['cases']['faceted']['exact_pairs']])
    result['pins_unchanged'] = pins == {str(p): sha(p) for p in paths}
    with (out/'result.json').open('x') as f:
        json.dump(result, f, indent=2, sort_keys=True, allow_nan=False); f.write('\n')
    print(json.dumps(result, indent=2), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(); parser.add_argument('--output', required=True)
    run(parser.parse_args().output)
