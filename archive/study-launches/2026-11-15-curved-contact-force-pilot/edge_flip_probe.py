"""Post-result local free-triangle flip proposals; no motion or mesh mutation.

This screens possible orientation-preserving diagonal flips at a saved frame.
It does not perform remeshing, collision checks, constrained correction or a
physical time step, and it is not an accepted mechanics improvement.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import hashlib
import json
import math
from pathlib import Path

import numpy as np

BASE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/curved-contact-force-extension-v1')


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def quality(x, face):
    p = x[np.asarray(face)]
    lengths = sum(float(np.dot(p[(i+1)%3]-p[i],p[(i+1)%3]-p[i])) for i in range(3))
    cross = np.cross(p[1]-p[0],p[2]-p[0])
    norm = float(np.linalg.norm(cross))
    if not np.isfinite(lengths) or not np.isfinite(norm) or lengths <= 0 or norm <= 0:
        return 0.
    return 2*math.sqrt(3)*norm/lengths


def face_area(x, f):
    p = x[np.asarray(f)]
    return float(np.linalg.norm(np.cross(p[1]-p[0],p[2]-p[0]))/2)


def signed_volume_term(x, f):
    a,b,c = x[np.asarray(f)]
    return float(np.dot(a,np.cross(b,c))/6)


def edge_flip(x, first, second, occupied_edges):
    """Return one oriented proposal, or a reason for rejecting it."""
    first, second = tuple(map(int,first)), tuple(map(int,second))
    common = set(first) & set(second)
    if len(set(first)) != 3 or len(set(second)) != 3 or len(common) != 2:
        return {'accepted': False, 'reason': 'faces_do_not_share_one_edge'}
    for i in range(3):
        a,b,c = first[i], first[(i+1)%3], first[(i+2)%3]
        if {a,b} == common:
            break
    if not any(second[i] == b and second[(i+1)%3] == a for i in range(3)):
        return {'accepted': False, 'reason': 'shared_edge_not_oppositely_oriented'}
    d = next(iter(set(second)-common))
    if tuple(sorted((c,d))) in occupied_edges:
        return {'accepted': False, 'reason': 'opposite_diagonal_already_present'}
    new = ((c,a,d), (c,d,b))
    if any(quality(x, face) == 0 for face in new):
        return {'accepted': False, 'reason': 'degenerate_proposed_triangle'}
    def normal(f):
        p = x[np.asarray(f)]
        return np.cross(p[1]-p[0],p[2]-p[0])
    old_normals = [normal(first), normal(second)]
    new_normals = [normal(f) for f in new]
    # Conservative orientation test: every new normal must have positive dot
    # product with both old normals. This is not a collision or convexity proof.
    if any(np.dot(old,new_normal) <= 0 for old in old_normals for new_normal in new_normals):
        return {'accepted': False, 'reason': 'orientation_test_failed'}
    old_q, new_q = [quality(x, f) for f in (first,second)], [quality(x, f) for f in new]
    return {'accepted': True, 'old_faces': [first,second], 'new_faces': new,
            'old_local_min_quality': min(old_q), 'new_local_min_quality': min(new_q),
            'free_area_energy_difference': sum(face_area(x, f) for f in new)-sum(face_area(x, f) for f in (first,second)),
            'signed_cell_volume_difference': sum(signed_volume_term(x, f) for f in new)-sum(signed_volume_term(x, f) for f in (first,second))}


def screen(vertices, cells, interfaces):
    x = np.asarray(vertices, dtype=float)
    patch = {tuple(sorted(int(v) for v in f)) for f in interfaces}
    iface_edges = Counter(tuple(sorted((int(f[i]),int(f[(i+1)%3])))) for f in interfaces for i in range(3))
    rim = set(v for edge,count in iface_edges.items() if count == 1 for v in edge)
    free = [[tuple(int(v) for v in f) for f in cell if tuple(sorted(int(v) for v in f)) not in patch] for cell in cells]
    all_faces = [f for group in free for f in group] + [tuple(int(v) for v in f) for f in interfaces]
    global_min = min(quality(x,f) for f in all_faces)
    rim_faces = sorted((quality(x,f), owner, index) for owner,group in enumerate(free)
                       for index,f in enumerate(group) if set(f)&rim)
    if not rim_faces:
        raise ValueError('mesh has no free faces incident to the interface rim')
    # 'Worst' has a fixed numerical definition and does not imply all of these
    # triangles are exactly tied: within 1e-6 absolute of the worst rim face.
    cutoff = rim_faces[0][0]+1e-6
    worst = {(owner,index) for q,owner,index in rim_faces if q <= cutoff}
    top24 = {(owner,index) for _,owner,index in rim_faces[:24]}
    physical_edges = {tuple(sorted((f[i],f[(i+1)%3]))) for f in all_faces for i in range(3)}
    interface_quality = [quality(x,f) for f in interfaces]
    q_by_cell = [[quality(x,f) for f in group] for group in free]
    evaluated, rejects = [], Counter()
    improved_worst, improved_top24 = set(), set()
    for owner, group in enumerate(free):
        by_edge = defaultdict(list)
        for i, face in enumerate(group):
            for j in range(3):
                by_edge[tuple(sorted((face[j],face[(j+1)%3])))].append(i)
        for edge, indices in by_edge.items():
            if len(indices) != 2:
                continue
            i,j = indices
            result = edge_flip(x, group[i], group[j], physical_edges)
            if not result['accepted']:
                rejects[result['reason']] += 1
                continue
            others = interface_quality + [q for k,qs in enumerate(q_by_cell) for l,q in enumerate(qs)
                                           if k != owner or l not in (i,j)]
            new_global = min(min(others), result['new_local_min_quality'])
            improve = result['new_local_min_quality'] > result['old_local_min_quality']+1e-12
            if improve:
                improved_worst |= {(owner,i),(owner,j)} & worst
                improved_top24 |= {(owner,i),(owner,j)} & top24
            evaluated.append(dict(owner=owner, old_edge=edge, free_face_indices=[i,j],
                                  new_global_min_quality=new_global, improves_local_min=bool(improve), **result))
    useful = [r for r in evaluated if r['improves_local_min']]
    return dict(global_min_quality=global_min, minimum_rim_free_quality=rim_faces[0][0],
        worst_definition='rim-touching free triangles within 1e-6 absolute of worst rim-free quality',
        worst_count=len(worst), worst_improvable_by_local_min=len(improved_worst),
        top24_count=len(top24), top24_improvable_by_local_min=len(improved_top24),
        tested_same_cell_free_edges=len(evaluated)+sum(rejects.values()),
        admissible_proposals=len(evaluated), local_min_improving=len(useful), rejected_reasons=dict(rejects),
        single_flip_improves_global_min=any(r['new_global_min_quality'] > global_min+1e-12 for r in evaluated),
        proposals=evaluated)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--root', default=str(BASE))
    p.add_argument('--output', required=True)
    args = p.parse_args()
    root = Path(args.root)
    result_path, mesh_path = root/'result.json', root/'high_dt010.npz'
    result_hash, mesh_hash, source_hash = sha(result_path), sha(mesh_path), sha(__file__)
    result = json.loads(result_path.read_text())
    case = result['cases']['high_dt010']
    if case['sha256'] != mesh_hash or case['collision_checked'] or case['topology_changed']:
        raise ValueError('unexpected parent data or hash')
    with np.load(mesh_path, allow_pickle=False) as data:
        readout = screen(data['final_vertices'], [data['cell_faces_0'],data['cell_faces_1']], data['interface_faces'])
    if sha(result_path) != result_hash or sha(mesh_path) != mesh_hash or sha(__file__) != source_hash:
        raise ValueError('source or input changed during probe')
    output = dict(version='post-result-free-edge-flip-probe-v1', source_sha256=source_hash,
        result_path=str(result_path), result_sha256=result_hash, input_path=str(mesh_path), input_sha256=mesh_hash,
        final_time=case['final_time'], result=readout,
        scope='static proposal screen only; no mutation, correction, dynamics, collision or topology claim')
    with Path(args.output).open('x') as f:
        json.dump(output,f,indent=2,sort_keys=True,allow_nan=False)
        f.write('\n')
    print(json.dumps({k:v for k,v in readout.items() if k != 'proposals'},indent=2))


if __name__ == '__main__':
    main()
