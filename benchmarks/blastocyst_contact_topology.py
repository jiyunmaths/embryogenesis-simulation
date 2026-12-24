"""Measure potential pocket sites and triple junctions in archived phase fields."""
from collections import deque
import hashlib
from itertools import combinations, product
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy import ndimage

from embryo.reporting import write_json


def read_geometry(path):
    # Only the running tissue union and the largest contributor are needed.
    with np.load(path, allow_pickle=False) as z:
        ids = z['ids']
        meta = json.loads(str(z['metadata']))
    with ZipFile(path) as z, z.open('phi.npy') as phi, z.open('phase_carry.npy') as carry:
        streams = [phi, carry]
        dtypes = []
        for stream in streams:
            if np.lib.format.read_magic(stream) != (1, 0):
                raise ValueError('Unknown checkpoint array format')
            shape, fortran, dtype = np.lib.format.read_array_header_1_0(stream)
            if shape != (len(ids),) + (meta['config']['grid'],)*3 or fortran:
                raise ValueError('Unexpected phase-field layout')
            dtypes.append(dtype)
        union = np.zeros(shape[1:])
        largest = np.zeros_like(union)
        owners = np.full(union.shape, -1, dtype=np.int32)
        digests = [hashlib.sha256(), hashlib.sha256()]
        for cell_id in ids:
            fields = []
            for stream, dtype, digest in zip(streams, dtypes, digests):
                block = stream.read(union.size*dtype.itemsize)
                digest.update(block)
                fields.append(np.frombuffer(block, dtype).reshape(union.shape))
            phase = fields[0]+fields[1]
            occ = phase*phase*(3-2*phase)
            if not np.isfinite(occ).all():
                raise ValueError('Nonfinite phase field')
            union += occ
            owners[occ > largest] = cell_id
            np.maximum(largest, occ, out=largest)
        if any(stream.read(1) for stream in streams):
            raise ValueError('Trailing array data')
    bounds = ndimage.find_objects((union>.4).astype(np.uint8))[0]
    crop = tuple(slice(s.start-2,s.stop+2) for s in bounds)
    if any(s.start < 0 or s.stop > n for s,n in zip(crop,union.shape)):
        raise ValueError('Tissue touches box edge')
    meta_small = dict(time=meta['time'], seed=meta['config']['seed'], cells=len(ids),
                      grid_size=union.shape, source=str(path),
                      phi_data_sha256=digests[0].hexdigest(), carry_data_sha256=digests[1].hexdigest())
    return union[crop].copy(), owners[crop].copy(), np.array([s.start for s in crop]), meta_small


def contact_faces(labels, shell, offset):
    pairs, centers, touches = [], [], []
    for axis in range(3):
        left, right = [slice(None)]*3, [slice(None)]*3
        left[axis], right[axis] = slice(None,-1), slice(1,None)
        a, b = labels[tuple(left)], labels[tuple(right)]
        valid = (a != b) & (a >= 0) & (b >= 0)
        if not valid.any():
            continue
        pairs.append(np.sort(np.column_stack((a[valid], b[valid])),axis=1))
        pos = np.argwhere(valid).astype(float)+offset
        pos[:,axis] += .5
        centers.append(pos)
        touches.append((shell[tuple(left)] | shell[tuple(right)])[valid])
    if not pairs:
        return {}, {}
    keys, group, count = np.unique(np.concatenate(pairs), axis=0, return_inverse=True, return_counts=True)
    exposed = np.bincount(group, weights=np.concatenate(touches)) > 0
    coords = np.array([np.bincount(group, weights=v)/count for v in np.concatenate(centers).T]).T
    status, xyz = {}, {}
    for pair, n, bath, center in zip(keys, count, exposed, coords):
        if n >= 4:
            site = tuple(pair.tolist())
            status[site], xyz[site] = bool(bath), center
    return status, xyz


def triple_junctions(labels, sites):
    corners = [labels[tuple(slice(b, b+n-1) for b,n in zip(bits,labels.shape))]
               for bits in product(range(2),repeat=3)]
    patterns = np.sort(np.stack(corners,axis=-1),axis=-1)
    first_new = np.ones(patterns.shape, dtype=bool)
    first_new[...,1:] = patterns[...,1:] != patterns[...,:-1]
    rows = np.unique(patterns[(first_new & (patterns >= 0)).sum(axis=-1) >= 3], axis=0)
    triples = set()
    for row in rows:
        for triple in combinations(sorted(set(row[row>=0].tolist())), 3):
            if all(pair in sites for pair in combinations(triple,2)):
                triples.add(triple)
    return triples


def topology(union, owners, offset):
    stable_status, stable_triples = None, None
    settings = []
    for threshold in (.4,.5,.6):
        occupied = union > threshold
        labels = np.where(occupied, owners,-1)
        for degree in (1,3):
            filled = ndimage.binary_fill_holes(occupied, structure=ndimage.generate_binary_structure(3,degree))
            shell = ndimage.binary_dilation(~filled) & occupied
            status, xyz = contact_faces(labels, shell, offset)
            triples = triple_junctions(labels, status)
            if stable_status is None:
                stable_status, stable_triples = status, triples
            else:
                stable_status = {k:v for k,v in stable_status.items() if status.get(k) == v}
                stable_triples = stable_triples & triples
            if threshold == .5 and degree == 1:
                positions = xyz
            settings.append(dict(threshold=threshold, bath_neighbors=6 if degree==1 else 26,
                                 contacts=len(status), exposed=sum(status.values()),
                                 buried=len(status)-sum(status.values()), junctions=len(triples),
                                 enclosed_void_voxels=int(np.count_nonzero(filled & ~occupied))))
    adjacency = {p:set() for p in stable_status}
    consistent_triples = [t for t in sorted(stable_triples)
                          if all(p in stable_status for p in combinations(t,2))]
    for t in consistent_triples:
        sites = list(combinations(t,2))
        for a,b in combinations(sites,2):
            adjacency[a].add(b)
            adjacency[b].add(a)
    candidates = sorted((p, q) for p in adjacency if not stable_status[p]
                        for q in adjacency[p] if stable_status[q])
    patch = None
    if candidates:
        seed, vent = candidates[0]
        ordered = [seed,vent]
        queue = deque(ordered)
        while queue and len(ordered)<6:
            cur = queue.popleft()
            for site in sorted(adjacency[cur]):
                if site not in ordered and len(ordered)<6:
                    ordered.append(site)
                    queue.append(site)
        if len(ordered) >= 3:
            patch = dict(sites=ordered, positions=[positions[p] for p in ordered], vent=1,
                         edges=[(i,j) for i,j in combinations(range(len(ordered)),2)
                                if ordered[j] in adjacency[ordered[i]]])
    return dict(settings=settings, stable_contacts=len(stable_status), stable_exposed=sum(stable_status.values()),
                stable_buried=len(stable_status)-sum(stable_status.values()),
                stable_triples=len(consistent_triples), eligible_mixed_edges=len(candidates),
                stable_sites=[dict(pair=p, exposed=v, grid_position=positions[p]) for p,v in sorted(stable_status.items())],
                junction_cell_ids=consistent_triples, patch=patch)


def run(root, output):
    output.mkdir(parents=True,exist_ok=True)
    for history in range(1301,1308):
        folder = (root/'fresh-spatial-cue-inheritance-v1'/f'h{history}' if history<1307
                  else root/'zygote-to-tissue-v2'/'zero')
        dest = output/f'h{history}.json'
        if dest.exists():
            raise FileExistsError(dest)
        union, owners, offset, meta = read_geometry(folder/'latest.npz')
        if meta['seed'] != history or meta['cells'] != 64:
            raise ValueError('Unexpected developmental endpoint')
        info = topology(union,owners,offset)
        write_json(dest, dict(**meta, **info))
        print(history, meta['time'], info['stable_buried'], info['stable_exposed'],
              info['eligible_mixed_edges'], flush=True)


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('benchmark_root',type=Path)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    run(args.benchmark_root,args.output)
