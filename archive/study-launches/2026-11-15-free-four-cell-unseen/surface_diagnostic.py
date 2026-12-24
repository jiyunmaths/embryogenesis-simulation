"""Supplementary solve-free paired-surface check, not part of the frozen decision."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def validate_arrays(a, b, n, registered):
    if not bool(a['complete']) or not bool(b['complete']):
        raise ValueError('both physical paths must be complete')
    x, y = np.asarray(a['vertices']), np.asarray(b['vertices'])
    t, s = np.asarray(a['times']), np.asarray(b['times'])
    if x.ndim != 3 or x.shape != y.shape or x.shape[0] != registered['frames'] or x.shape[-1] != 3:
        raise ValueError(f'invalid frame shapes for n{n}')
    if not np.all(np.isfinite(x)) or not np.all(np.isfinite(y)):
        raise ValueError('nonfinite vertices')
    expected = np.arange(registered['frames'], dtype=float) * registered['sample_interval']
    if t.shape != expected.shape or s.shape != expected.shape or not np.allclose(t, expected, atol=1e-10, rtol=0) or not np.allclose(s, expected, atol=1e-10, rtol=0):
        raise ValueError('missing or mismatched registered common frames')
    if not np.array_equal(x[0], y[0]):
        raise ValueError('initial states do not match')
    L, other = float(a['reference_length']), float(b['reference_length'])
    if not np.isfinite(L) or L <= 0 or L != other:
        raise ValueError('invalid or mismatched reference length')
    cells = [np.asarray(a[f'cell_faces_{i}']) for i in range(4)]
    if any(not np.array_equal(f, b[f'cell_faces_{i}']) for i, f in enumerate(cells)):
        raise ValueError('cell faces differ between clocks')
    return x, y, cells, L


def compare(a, b, n, registration, reader):
    x, y, cells, L = validate_arrays(a, b, n, registration)
    metrics = np.asarray([reader.compare_surfaces(u, v, cells, cells, reference_length=L,
                  align_cell_centroids=True)['max_patch_rms_scaled'] for u, v in zip(x, y)])
    if metrics.shape != (registration['frames'],) or not np.all(np.isfinite(metrics)) or np.any(metrics < 0):
        raise ValueError('invalid reader result')
    return {'mesh': n, 'frames': len(metrics), 'series': metrics.tolist(),
            'maximum': float(np.max(metrics)), 'endpoint': float(metrics[-1]),
            'prior_maximum_comparator_met': bool(np.max(metrics) <= registration['prior_maximum']),
            'prior_endpoint_comparator_met': bool(metrics[-1] <= registration['prior_endpoint'])}


def load_reader(path):
    spec = importlib.util.spec_from_file_location('_supplemental_frozen_surface_reader', path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def run(output_root, destination, registration_path):
    reg = json.loads(Path(registration_path).read_text())
    source_hashes = reg['source_hashes']
    for path, expected in source_hashes.items():
        if sha(path) != expected:
            raise ValueError(f'pre-registered source mismatch: {path}')
    root = Path(output_root)
    if sha(root/'registration.json') != reg['unseen_protocol_sha256']:
        raise ValueError('unseen producer registration mismatch')
    paths = [root/'cases'/f'n{n}_{clock}.npz' for n in (6, 9, 12) for clock in ('base', 'refined')]
    if not all(p.is_file() for p in paths):
        raise ValueError('all six physical archives are required')
    hashes = {str(p): sha(p) for p in paths}
    reader = load_reader(Path(reg['surface_reader']))
    results = []
    for n in (6, 9, 12):
        with np.load(root/'cases'/f'n{n}_base.npz', allow_pickle=False) as a, np.load(root/'cases'/f'n{n}_refined.npz', allow_pickle=False) as b:
            results.append(compare(a, b, n, reg, reader))
    if any(sha(p) != hashes[str(p)] for p in paths):
        raise ValueError('physical input changed during reading')
    if any(sha(p) != h for p, h in source_hashes.items()):
        raise ValueError('source changed during reading')
    result = {'version': reg['version'], 'scope': reg['scope'], 'results': results,
              'input_sha256': hashes, 'source_sha256': source_hashes,
              'registration_sha256': sha(registration_path),
              'new_dynamics': 0, 'qualification_changed': False}
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open('x') as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write('\n')
    return result


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--root', required=True)
    ap.add_argument('--output', required=True)
    ap.add_argument('--registration', default=str(HERE/'surface_diagnostic_registration.json'))
    args = ap.parse_args()
    result = run(args.root, args.output, args.registration)
    print(json.dumps([dict(mesh=r['mesh'], maximum=r['maximum'], endpoint=r['endpoint'],
                           maximum_comparator_met=r['prior_maximum_comparator_met'],
                           endpoint_comparator_met=r['prior_endpoint_comparator_met']) for r in result['results']]))
