"""Post-result localization of triangle quality in saved fixed-bond doublets.

This is descriptive, not a collision audit or evidence of the cause of the
solver's rejected predictor. No candidate vertices from rejected steps exist.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import hashlib
import json
import math
from pathlib import Path

import numpy as np

REGIONS = ('interface', 'free_rim', 'free_other')
CASES = ('high_dt010', 'high_dt020')


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def classify_faces(cells, interface):
    """Partition physical faces; free_rim means incident to a rim vertex."""
    if len(cells) != 2:
        raise ValueError('exactly two cell face sets required')
    owner = defaultdict(list)
    for cell, raw in enumerate(cells):
        f = np.asarray(raw)
        if f.ndim != 2 or f.shape[1] != 3 or f.dtype.kind not in 'iu' or not len(f):
            raise ValueError('invalid cell faces')
        seen = set()
        for face in f:
            key = tuple(sorted(map(int, face)))
            if len(set(key)) != 3 or key[0] < 0 or key in seen:
                raise ValueError('invalid or duplicated triangle')
            seen.add(key)
            owner[key].append(cell)
    interface = np.asarray(interface)
    if interface.ndim != 2 or interface.shape[1] != 3 or interface.dtype.kind not in 'iu' or not len(interface):
        raise ValueError('invalid interface faces')
    keys = [tuple(sorted(map(int, f))) for f in interface]
    if len(set(keys)) != len(keys) or any(owner.get(k) != [0, 1] for k in keys):
        raise ValueError('shared interface ownership mismatch')
    shared = {k for k, v in owner.items() if len(v) == 2}
    if shared != set(keys) or any(len(v) not in (1, 2) for v in owner.values()):
        raise ValueError('undeclared shared face')
    edges = Counter()
    for a, b, c in keys:
        edges.update((tuple(sorted((a, b))), tuple(sorted((b, c))), tuple(sorted((c, a)))))
    if any(v not in (1, 2) for v in edges.values()):
        raise ValueError('interface edge is not manifold')
    rim = {v for e, count in edges.items() if count == 1 for v in e}
    if not rim:
        raise ValueError('interface has no boundary rim')
    out = {key: [] for key in REGIONS}
    for key, owners in owner.items():
        if len(owners) == 2:
            region = 'interface'
        else:
            region = 'free_rim' if rim.intersection(key) else 'free_other'
        out[region].append(key)
    if any(not out[key] for key in REGIONS):
        raise ValueError('empty triangle region')
    return {k: np.asarray(sorted(v), dtype=int) for k, v in out.items()}, sorted(rim)


def region_metrics(vertices, faces):
    x = np.asarray(vertices, dtype=float)
    if x.ndim != 2 or x.shape[1] != 3 or not np.isfinite(x).all():
        raise ValueError('invalid saved vertices')
    report = {}
    for region in REGIONS:
        ids = faces[region]
        if np.min(ids) < 0 or np.max(ids) >= len(x):
            raise ValueError('triangle vertex outside saved mesh')
        p = x[ids]
        area = np.linalg.norm(np.cross(p[:, 1]-p[:, 0], p[:, 2]-p[:, 0]), axis=1)/2
        edges = sum(np.sum((p[:, i]-p[:, (i+1) % 3])**2, axis=1) for i in range(3))
        if np.any(area <= 0) or np.any(edges <= 0):
            raise ValueError('degenerate saved triangle')
        quality = 4*math.sqrt(3)*area/edges
        i = int(np.argmin(quality))
        report[region] = {'face_count': len(ids), 'minimum_quality': float(quality[i]),
                          'minimum_face': ids[i].tolist(),
                          'minimum_face_vertices': x[ids[i]].tolist(),
                          'minimum_triangle_area': float(np.min(area)),
                          'total_area': float(np.sum(area))}
    lowest = min(REGIONS, key=lambda key: report[key]['minimum_quality'])
    return {'regions': report, 'lowest_quality_region': lowest,
            'interface_area': report['interface']['total_area']}


def verify_pins(result):
    for before, after, same in (('sources_before', 'sources_after', 'sources_unchanged'),
                                ('parent_before', 'parent_after', 'parent_unchanged')):
        pins = result.get(before)
        if not result.get(same) or not isinstance(pins, dict) or not pins or pins != result.get(after):
            raise ValueError('missing or changed input pins: '+before)
        for path, expected in pins.items():
            if sha(path) != expected:
                raise ValueError('input hash mismatch: '+path)


def analyze_case(root, name, item):
    path = root/item['filename']
    before = sha(path)
    if before != item['sha256']:
        raise ValueError('case output hash mismatch: '+name)
    with np.load(path, allow_pickle=False) as z:
        cells = [z['cell_faces_0'].copy(), z['cell_faces_1'].copy()]
        interface = z['interface_faces'].copy()
        faces, rim = classify_faces(cells, interface)
        times = z['times'].copy()
        match = np.flatnonzero(times == 40.)
        if len(match) != 1 or times[0] != 0.:
            raise ValueError('initial or t=40 observation missing')
        initial, at40, last = z['initial_vertices'].copy(), z['states'][match[0]].copy(), z['final_vertices'].copy()
        if not np.array_equal(initial, z['states'][0]) or not np.array_equal(last, z['internal_states'][-1]):
            raise ValueError('initial or final saved state mismatch')
        if not np.isclose(z['internal_times'][-1], item['final_time'], atol=0., rtol=0.):
            raise ValueError('final time mismatch')
        count = item['accepted_steps']
        step, accepted = z['attempt_diagnostics__step'], z['attempt_diagnostics__accepted']
        selected = np.flatnonzero((step == count) & ~accepted)
        rejected = [{'dt': float(z['attempt_diagnostics__dt'][i]),
                     'reason': str(z['attempt_diagnostics__reason'][i]),
                     'minimum_triangle_quality': float(z['attempt_diagnostics__minimum_triangle_quality'][i])}
                    for i in selected]
        stages = {'initial': region_metrics(initial, faces), 't40': region_metrics(at40, faces),
                  'last_accepted': region_metrics(last, faces)}
    if sha(path) != before:
        raise ValueError('case file changed during analysis')
    return {'case_sha256': before, 'final_time': item['final_time'], 'accepted_steps': count,
            'rim_vertex_count': len(rim), 'stages': stages,
            'final_rejected_attempts': rejected,
            'global_rejection_error': item.get('error'),
            'rejected_trial_vertices_saved': False, 'collision_audit_performed': False}


def analyze(root):
    root = Path(root)
    result_path, manifest_path = root/'result.json', root/'manifest.json'
    result_sha, manifest_sha = sha(result_path), sha(manifest_path)
    result = json.loads(result_path.read_text())
    manifest = json.loads(manifest_path.read_text())
    if (result.get('version') != 'curved-contact-force-extension-v1' or
            manifest.get('version') != result['version'] or set(result.get('cases', {})) != set(CASES) or
            result.get('operational_errors') or not result.get('all_paths_recorded')):
        raise ValueError('wrong or incomplete extension')
    verify_pins(result)
    if manifest['source_hashes'] != result['sources_before'] or manifest['parent_hashes'] != result['parent_before']:
        raise ValueError('manifest and result pins differ')
    cases = {name: analyze_case(root, name, result['cases'][name]) for name in CASES}
    verify_pins(result)
    if sha(result_path) != result_sha or sha(manifest_path) != manifest_sha:
        raise ValueError('result or manifest changed during analysis')
    return {'scope': 'post-result descriptive fixed-bond mesh quality; no failed-predictor vertices or collision audit',
            'classification': 'free_rim means at least one incident interface-boundary vertex; interface counted once',
            'result_sha256': result_sha, 'manifest_sha256': manifest_sha,
            'analysis_source_sha256': sha(__file__),
            'source_pin_count': len(result['sources_before']), 'parent_pin_count': len(result['parent_before']),
            'cases': cases}


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--root', required=True)
    p.add_argument('--output', required=True)
    args = p.parse_args()
    report = analyze(args.root)
    with Path(args.output).open('x') as f:
        json.dump(report, f, indent=2, allow_nan=False, sort_keys=True)
        f.write('\n')
    print(json.dumps({k: {'last_time': v['final_time'], 'lowest_region': v['stages']['last_accepted']['lowest_quality_region']} for k, v in report['cases'].items()}))


if __name__ == '__main__':
    main()
