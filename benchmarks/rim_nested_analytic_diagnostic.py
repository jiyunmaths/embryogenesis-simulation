"""Exploratory instantaneous checks on exact subdivision of one saved doublet.

This deliberately adds no integration and does not qualify a mechanics model.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from benchmarks.rim_uniform_refinement import PARENT, uniform_refine
from embryo.vertex_doublet import VertexDoublet, signed_volume_gradient


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def pullback(array, edges, count):
    result = array[:count].copy()
    for (a, b), child in edges.items():
        result[a] += .5 * array[child]
        result[b] += .5 * array[child]
    return result


def relative_error(a, b):
    return float(np.linalg.norm(a - b) / np.linalg.norm(b))


def edge_loads(x, model, edges, count):
    result = np.zeros((count, 3))
    for faces, gamma in [(model.free_faces[0], 1.),
                         (model.free_faces[1], 1.),
                         (model.interface_faces, 2.4)]:
        for tri in faces:
            for k in range(3):
                a, b, opposite = map(int, (tri[k], tri[(k+1) % 3], tri[(k+2) % 3]))
                edge = x[b] - x[a]
                length = np.linalg.norm(edge)
                tangent = edge / length
                inward = x[opposite] - x[a]
                inward -= np.dot(inward, tangent) * tangent
                inward /= np.linalg.norm(inward)
                result[edges[tuple(sorted((a, b)))]] -= .5 * gamma * length * inward
    return result


def run():
    with np.load(PARENT, allow_pickle=False) as z:
        x = z['vertices'].copy()
        cells = [z['cell_faces_0'].copy(), z['cell_faces_1'].copy()]
        interface = z['interface_faces'].copy()
    targets = np.array([signed_volume_gradient(x, f)[0] for f in cells])
    levels = []
    first = None
    for level in range(4):
        m = VertexDoublet(x, cells, interface, gamma_medium=1., gamma_contact=2.4,
                          mobility=.05, target_volumes=targets, minimum_triangle_quality=.05,
                          minimum_area_scaled=1e-13, minimum_edge_scaled=1e-9)
        energy, gradient = m.energy_gradient(x)
        volume, volume_gradient = m.volumes_and_gradients(x)
        mass = m.metric_weights(x)
        _, info = m.velocity(x)
        unrestricted = .05 * np.sum(np.sum(gradient**2, axis=1) / mass)
        levels.append(dict(level=level, vertices=len(x), energy=energy,
                           volumes=volume.tolist(), dissipation=info['dissipation_rate'],
                           unconstrained_dissipation=float(unrestricted),
                           maximum_speed=info['maximum_speed'],
                           multipliers=info['multipliers'].tolist()))
        if level < 3:
            y, next_cells, next_interface, edges = uniform_refine(x, cells, interface)
            if level == 0:
                f = VertexDoublet(y, next_cells, next_interface, gamma_medium=1.,
                                  gamma_contact=2.4, mobility=.05, target_volumes=targets,
                                  minimum_triangle_quality=.05, minimum_area_scaled=1e-13,
                                  minimum_edge_scaled=1e-9)
                _, fg = f.energy_gradient(y)
                _, fv = f.volumes_and_gradients(y)
                edge_gradient = edge_loads(x, m, edges, len(y))
                first = dict(energy_pullback_relative_error=relative_error(pullback(fg, edges, len(x)), gradient),
                             volume_pullback_relative_error=[relative_error(pullback(fv[j], edges, len(x)), volume_gradient[j]) for j in range(2)],
                             midpoint_conormal_relative_error=relative_error(edge_gradient[len(x):], fg[len(x):]),
                             midpoint_count=len(y)-len(x),
                             midpoint_nonzero_force_count=int(np.sum(np.linalg.norm(fg[len(x):], axis=1)>1e-10)))
            x, cells, interface = y, next_cells, next_interface
    return dict(scope='post-result exploratory instantaneous checks; one fixed polyhedron; no integration or continuum convergence claim',
                inputs_sha256={str(p): sha(p) for p in [PARENT, Path(__file__),
                    Path('benchmarks/rim_uniform_refinement.py'), Path('embryo/vertex_doublet.py')]},
                first_refinement=first, levels=levels)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    report = run()
    with open(args.output, 'x') as file:
        json.dump(report, file, indent=2, sort_keys=True, allow_nan=False)
        file.write('\n')
    print(json.dumps(report, indent=2))
