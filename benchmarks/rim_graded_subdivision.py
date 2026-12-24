"""Static, conforming graded subdivision; never advances mechanics."""
from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

import numpy as np

from embryo.curved_contact_mesh_audit import audit_mesh

ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/curved-contact-force-extension-v1')
FRACTIONS = (.025, .05, .1, .2, .4)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def quality(x, faces):
    p = x[np.asarray(faces, dtype=int)]
    twice = np.linalg.norm(np.cross(p[:, 1]-p[:, 0], p[:, 2]-p[:, 0]), axis=1)
    denom = sum(np.sum((p[:, i]-p[:, (i+1)%3])**2, axis=1) for i in range(3))
    return 2*np.sqrt(3)*twice/denom


def subdivide(vertices, cells, interface, t):
    """Split free radial edges consistently; every new face is inside its parent."""
    if not 0 < t < 1:
        raise ValueError('fraction must be strictly between zero and one')
    interface = np.asarray(interface, dtype=int)
    keys = {tuple(sorted(map(int, f))) for f in interface}
    edges = Counter(tuple(sorted((int(f[i]), int(f[(i+1)%3]))))
                    for f in interface for i in range(3))
    rim = {v for e, count in edges.items() if count == 1 for v in e}
    interface_vertices = set(interface.ravel())
    if not rim:
        raise ValueError('interface has no rim')
    points = [p.copy() for p in vertices]
    added = {}
    for cell in cells:
        for face in cell:
            if tuple(sorted(map(int, face))) in keys:
                continue
            for a, b in zip(face, np.roll(face, -1)):
                a, b = int(a), int(b)
                if (a in rim) == (b in rim):
                    continue
                inner, outer = (a, b) if a in rim else (b, a)
                if outer in interface_vertices:
                    raise ValueError('free edge reaches interface interior')
                edge = (inner, outer)
                if edge not in added:
                    added[edge] = len(points)
                    points.append((1-t)*vertices[inner]+t*vertices[outer])
    x = np.asarray(points)
    result = []
    for cell in cells:
        out = []
        for f0 in cell:
            f = list(map(int, f0))
            count = sum(v in rim for v in f)
            if tuple(sorted(f)) in keys or count == 0:
                out.append(f); continue
            if count not in (1, 2):
                raise ValueError('unhandled free face touching rim')
            # Cyclic rotations preserve the parent orientation.
            for _ in range(3):
                if (f[0] in rim and ((f[1] in rim) == (count == 2))):
                    break
                f = f[1:]+f[:1]
            a, b, c = f
            if count == 1:
                p, q = added[(a,b)], added[(a,c)]
                fixed = [[a,p,q]]
                variants = [[[p,b,c],[p,c,q]], [[p,b,q],[b,c,q]]]
            else:
                p, q = added[(a,c)], added[(b,c)]
                fixed = [[p,q,c]]
                variants = [[[a,b,q],[a,q,p]], [[a,b,p],[b,q,p]]]
            scores = [float(np.min(quality(x, v))) for v in variants]
            out.extend(fixed+variants[int(scores[1] > scores[0])])
        result.append(np.asarray(out, dtype=int))
    return x, result, added


def audit(x, cells, interface):
    result = audit_mesh(dict(status='resolved', vertices=x, cell_faces=cells,
                             interface_faces={(0,1): interface}))
    result['interface_areas'] = {str(k): v for k, v in result['interface_areas'].items()}
    return result


def run(root, output):
    root, output = Path(root), Path(output)
    output.mkdir(parents=True, exist_ok=False)
    result_path = root/'result.json'
    parent = json.loads(result_path.read_text())
    inputs = [result_path, *(root/(n+'.npz') for n in ('high_dt010','high_dt020'))]
    sources = [Path(__file__).resolve(), Path('docs/rim_graded_subdivision_protocol.md').resolve(),
               Path('embryo/curved_contact_mesh_audit.py').resolve(),
               Path('embryo/vertex_intersection.py').resolve()]
    pins = {str(p):sha(p) for p in inputs+sources}
    report = dict(scope='static, fixed-bond and post-result; no forces or evolution', pins_before=pins, cases={})
    for name in ('high_dt010','high_dt020'):
        path = root/(name+'.npz')
        if pins[str(path)] != parent['cases'][name]['sha256']:
            raise ValueError('input does not match parent result')
        with np.load(path, allow_pickle=False) as z:
            x = z['final_vertices'].copy()
            cells = [z['cell_faces_0'].copy(), z['cell_faces_1'].copy()]
            interface = z['interface_faces'].copy()
        base = audit(x,cells,interface)
        base_q = float(min(np.min(quality(x,f)) for f in cells))
        trials, proposals = [], []
        for t in FRACTIONS:
            y, new_cells, inserted = subdivide(x,cells,interface,t)
            q = float(min(np.min(quality(y,f)) for f in new_cells))
            trial = dict(fraction=t, minimum_quality=q, inserted_vertices=len(inserted))
            trials.append(trial)
            proposals.append((q,y,new_cells,inserted))
        best = max(range(len(proposals)), key=lambda i:(proposals[i][0],-FRACTIONS[i]))
        q, y, new_cells, inserted = proposals[best]
        checked = audit(y,new_cells,interface)
        old_vol, new_vol = np.asarray(base['volumes']), np.asarray(checked['volumes'])
        if len(old_vol) != 2 or len(new_vol) != 2:
            raise ValueError('failed to evaluate volumes')
        old_energy = sum(base['free_areas']) + 2.4*sum(base['interface_areas'].values())
        new_energy = sum(checked['free_areas']) + 2.4*sum(checked['interface_areas'].values())
        volume_relative = np.max(np.abs((new_vol-old_vol)/old_vol))
        energy_relative = abs(new_energy-old_energy)/abs(old_energy)
        max_edge_error = max((float(np.linalg.norm(y[idx]-((1-FRACTIONS[best])*x[a]+FRACTIONS[best]*x[b])))
                              for (a,b),idx in inserted.items()), default=0.)
        gates = dict(base_embedded=base['passed'], candidate_embedded=checked['passed'],
                     minimum_quality=q >= .055, quality_improvement=q-base_q >= .005,
                     volume=volume_relative <= 1e-10, energy=energy_relative <= 1e-10,
                     inserted_edge_error=max_edge_error <= 1e-12,
                     interface_fixed=np.array_equal(x[np.unique(interface)],y[np.unique(interface)]))
        gates = {key: bool(value) for key, value in gates.items()}
        meshpath=output/(name+'_candidate.npz')
        with meshpath.open('xb') as stream:
            np.savez_compressed(stream, vertices=y, cell_faces_0=new_cells[0], cell_faces_1=new_cells[1],
                                interface_faces=interface, old_vertices=x)
        report['cases'][name] = dict(base_minimum_quality=base_q, selected_fraction=FRACTIONS[best],
            trials=trials, candidate_audit=checked, base_audit=base, maximum_relative_volume_change=float(volume_relative),
            signed_energy_jump=float(new_energy-old_energy), relative_energy_jump=float(energy_relative),
            maximum_edge_error=max_edge_error, gates=gates, passed=all(gates.values()), candidate_sha256=sha(meshpath))
        print(name, json.dumps(gates), 'quality', q, flush=True)
    report['pins_after'] = {p:sha(p) for p in pins}
    report['pins_unchanged'] = report['pins_after'] == pins
    report['all_passed'] = report['pins_unchanged'] and all(c['passed'] for c in report['cases'].values())
    with (output/'result.json').open('x') as f:
        json.dump(report,f,indent=2,sort_keys=True,allow_nan=False); f.write('\n')
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--root', default=str(ROOT))
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    run(args.root, args.output)
