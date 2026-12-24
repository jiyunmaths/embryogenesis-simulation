"""Independent finite-element metric and saved-trajectory reconstruction.

The auditor builds the physical face set and rim directly from saved cell
surfaces, assembles integrals independently of the candidate implementation,
and reconstructs constrained velocities from those integrals.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix, csc_matrix
from scipy.sparse.linalg import eigsh, splu


def independent_geometry(x, cells, interface, gamma=1.2):
    keys = {tuple(sorted(map(int, f))) for f in interface}
    patches = [np.asarray([f for f in c if tuple(sorted(map(int, f))) not in keys], dtype=int)
               for c in cells] + [np.asarray(interface, dtype=int)]
    energy, gradient = 0., np.zeros_like(x)
    for faces, tension in zip(patches, (1., 1., gamma)):
        tri = x[faces]
        a, b, c = tri[:, 0], tri[:, 1], tri[:, 2]
        cross = np.cross(b-a, c-a)
        lengths = np.linalg.norm(cross, axis=1)
        if not np.all(np.isfinite(lengths)) or np.any(lengths <= 0.):
            raise ValueError('degenerate triangle')
        normal = cross / lengths[:, None]
        energy += tension * lengths.sum() / 2
        gradients = np.stack((np.cross(normal, c-b), np.cross(normal, a-c),
                              np.cross(normal, b-a)), axis=1) / 2
        np.add.at(gradient, faces.ravel(), (tension * gradients).reshape(-1, 3))
    vols, vgs = [], []
    for faces in cells:
        p = x[faces]
        a, b, c = p[:, 0], p[:, 1], p[:, 2]
        vols.append(np.einsum('ij,ij->', a, np.cross(b, c))/6)
        vg = np.zeros_like(x)
        for k, term in enumerate((np.cross(b, c), np.cross(c, a), np.cross(a, b))):
            np.add.at(vg, faces[:, k], term/6)
        vgs.append(vg)
    return float(energy), gradient, np.asarray(vols), np.asarray(vgs), patches


def independent_metric(x, patches, ell=0.2):
    triangles = np.vstack(patches)
    p = x[triangles]
    areas = np.linalg.norm(np.cross(p[:, 1]-p[:, 0], p[:, 2]-p[:, 0]), axis=1)/2
    tri_template = np.array([[2., 1., 1.], [1., 2., 1.], [1., 1., 2.]])/12
    rows = np.repeat(triangles, 3, axis=1).ravel()
    cols = np.tile(triangles, (1, 3)).ravel()
    surface = coo_matrix(((areas[:, None, None]*tri_template).ravel(), (rows, cols)),
                         shape=(len(x), len(x))).tocsr()
    f = patches[-1]
    edges = np.sort(np.concatenate((f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]])), axis=1)
    edges, counts = np.unique(edges, axis=0, return_counts=True)
    if np.any(counts > 2):
        raise ValueError('nonmanifold interface edge')
    edges = edges[counts == 1]
    length = np.linalg.norm(x[edges[:, 0]] - x[edges[:, 1]], axis=1)
    edge_template = np.array([[2., 1.], [1., 2.]])/6
    rows = np.repeat(edges, 2, axis=1).ravel()
    cols = np.tile(edges, (1, 2)).ravel()
    line = coo_matrix(((length[:, None, None]*edge_template).ravel(), (rows, cols)),
                      shape=(len(x), len(x))).tocsr()
    return surface, line, surface + ell * line, float(areas.sum()), float(length.sum())


def independent_fields(x, cells, interface, ell=0.2, gamma=1.2, mobility=0.05):
    energy, gradient, volumes, vg, patches = independent_geometry(x, cells, interface, gamma)
    surface, line, matrix, total_area, rim_length = independent_metric(x, patches, ell)
    factor = splu(matrix.tocsc())
    rhs = np.concatenate((gradient, vg[0], vg[1]), axis=1)
    solution = factor.solve(rhs)
    ig, iv = solution[:, :3], np.array((solution[:, 3:6], solution[:, 6:9]))
    multipliers = np.linalg.solve(np.einsum('kij,lij->kl', vg, iv),
                                  np.einsum('kij,ij->k', vg, ig))
    constrained = -gradient + np.einsum('k,kij->ij', multipliers, vg)
    velocity = mobility * factor.solve(constrained)
    rate = float(np.sum(velocity * (matrix @ velocity))/mobility)
    return dict(energy=energy, gradient=gradient, volumes=volumes, volume_gradients=vg,
                surface=surface, line=line, matrix=matrix, multipliers=multipliers,
                constrained_force=constrained, velocity=velocity, dissipation=rate,
                total_area=total_area, rim_length=rim_length)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def rel(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return float(np.linalg.norm(a-b) / max(np.linalg.norm(a), np.linalg.norm(b), 1e-30))


def refine(x, cells, interface):
    """Split each physical triangle and deduplicate shared edge midpoints."""
    points = list(x.copy()); lookup = {}; rows = list(range(len(x))); cols = list(range(len(x)))
    weights = [1.] * len(x)
    def midpoint(i, j):
        key = tuple(sorted((int(i), int(j))))
        if key not in lookup:
            idx = len(points); lookup[key] = idx
            points.append((x[key[0]] + x[key[1]]) / 2)
            rows.extend((idx, idx)); cols.extend(key); weights.extend((.5, .5))
        return lookup[key]
    def subdivide(faces):
        result = []
        for i, j, k in faces:
            a, b, c = midpoint(i, j), midpoint(j, k), midpoint(k, i)
            result.extend(((i, a, c), (a, j, b), (c, b, k), (a, b, c)))
        return np.asarray(result, dtype=int)
    refined_cells = [subdivide(c) for c in cells]
    refined_interface = subdivide(interface)
    p = coo_matrix((weights, (rows, cols)), shape=(len(points), len(x))).tocsr()
    return np.asarray(points), refined_cells, refined_interface, p


def audit_static(root, output):
    data = (root/'result.json').read_bytes(); src = json.loads(data)
    checks = {'pins_current_and_unchanged': src['pins_before'] == src['pins_after'] and
              all(sha(p) == h for p, h in src['pins_before'].items())}
    rows = {}; nested = {}
    for name, item in src['cases'].items():
        path = root/(name+'.npz')
        with np.load(path, allow_pickle=False) as z:
            d = {k: z[k] for k in z.files}
        x = d['vertices']; cells = [d['cell_faces_0'], d['cell_faces_1']]
        ii = d['interface_faces']; result = independent_fields(x, cells, ii)
        startpath = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-cap-shape-volume-v1')/(name+'_dt1024.npz')
        with np.load(startpath, allow_pickle=False) as z:
            start_matches = (np.array_equal(x, z['states'][0]) and
                all(np.array_equal(d[k], z[k]) for k in ('cell_faces_0', 'cell_faces_1', 'interface_faces', 'target_volumes')))
        saved = csc_matrix((d['metric_data'], d['metric_indices'], d['metric_indptr']),
                           shape=tuple(d['metric_shape']))
        delta = result['matrix']-saved
        metric_error = float(np.linalg.norm(delta.data)/max(np.linalg.norm(saved.data), 1e-30))
        field_error = max(rel(result[k], d[k]) for k in
                          ('gradient', 'volume_gradients', 'velocity', 'multipliers'))
        min_eigen = float(eigsh(result['matrix'], k=1, which='SA', return_eigenvectors=False)[0])
        mass_error = abs(float(result['matrix'].sum())-result['total_area']-.2*result['rim_length'])
        kkt_error = float(np.max(np.abs(result['matrix'] @ result['velocity']/.05
                                         - result['constrained_force'])))
        tangency = float(np.max(np.abs(np.einsum('kij,ij->k', result['volume_gradients'], result['velocity']))))
        energy_error = abs(float(np.sum(result['gradient']*result['velocity']))+result['dissipation'])
        passed = (sha(path) == item['arrays_sha'] and start_matches and min_eigen > 0 and
                  metric_error < 1e-12 and field_error < 1e-10 and mass_error < 1e-10
                  and kkt_error < 1e-10 and tangency < 1e-10 and energy_error < 1e-10
                  and all(item['gates'].values()))
        rows[name] = dict(passed=bool(passed), min_eigenvalue=min_eigen, metric_error=metric_error,
                          field_error=field_error, mass_error=mass_error, kkt_error=kkt_error,
                          tangency=tangency, energy_error=energy_error, start_matches=start_matches, sha256=sha(path))
        if name.endswith('_n16'):
            y, fc, fi, p = refine(x, cells, ii)
            fine = independent_fields(y, fc, fi)
            errors = {k:rel(result[k].toarray(), (p.T@fine[k]@p).toarray())
                      for k in ('surface', 'line', 'matrix')}
            errors['gradient'] = rel(result['gradient'], p.T@fine['gradient'])
            errors['volume_gradients'] = max(rel(a, p.T@b) for a, b in
                                              zip(result['volume_gradients'], fine['volume_gradients']))
            nested[name] = dict(errors=errors, passed=all(errors[k] < 1e-12 for k in ('surface', 'line', 'matrix'))
                and errors['gradient'] < 1e-10 and errors['volume_gradients'] < 1e-10)
    checks['all_six_independent_cases'] = len(rows) == 6 and all(r['passed'] for r in rows.values())
    checks['both_independent_galerkin_checks'] = len(nested) == 2 and all(r['passed'] for r in nested.values())
    checks['producer_static_passed'] = bool(src['static_passed'])
    result = dict(producer_sha256=hashlib.sha256(data).hexdigest(), auditor_sha256=sha(__file__),
                  passed=all(checks.values()), checks=checks, cases=rows, nested=nested)
    with output.open('x') as f:
        json.dump(result, f, indent=2, allow_nan=False); f.write('\n')
    print(json.dumps(checks), flush=True)
    return all(checks.values())


if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('--root', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True); args = p.parse_args()
    raise SystemExit(0 if audit_static(args.root, args.output) else 1)
