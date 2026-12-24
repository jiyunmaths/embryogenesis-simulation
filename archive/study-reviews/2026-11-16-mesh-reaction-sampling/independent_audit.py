"""Independently audit sampled-reaction replay and frozen KKT controls.

This does not certify a moving trajectory or detect physical contact events.
"""
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse.linalg import splu

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / '2026-11-16-deformable-shared-gap'
SOURCE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fixed-iteration-midpoint-panel-v1')
PREVIOUS = HERE.parent / '2026-11-16-fixed-iteration-midpoint'


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    obj = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj


s = module('independent_gap_static', OLD / 'static_audit.py')
m = module('independent_gap_moving', OLD / 'moving_audit.py')


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def independent_reaction(x, cells, patch, b, force):
    """Assemble both surface metric and full constrained 3x3 Schur solve."""
    vgrads = np.stack([s.vgrad(x, cell).ravel() for cell in cells])
    C = np.vstack((np.c_[vgrads, np.zeros(2)], np.r_[np.zeros(3 * len(x)), 1.]))
    M = s.shell_metric(x, cells, patch)
    rhs = m.gradient(x, cells, patch, 0.) - force * np.r_[b.ravel(), 1.]
    inv = splu(M)
    multipliers = np.linalg.solve(C @ inv.solve(C.T), C @ inv.solve(rhs))
    return float(multipliers[-1])


def flags(a, b, c, near=1e-6, tol=1e-8):
    vals = [a, b, c]
    return {'sampled_positive': all(v > near for v in vals),
            'near_zero': any(abs(v) <= near for v in vals),
            'negative': any(v < -near for v in vals),
            'sign_change': any((v > near and w < -near) or (v < -near and w > near)
                               for v, w in zip(vals[:-1], vals[1:])),
            'nonmonotone': b < min(a, c) - tol or b > max(a, c) + tol,
            'status': 'unresolved', 'reason': 'no validated interval enclosure'}


def main(root):
    root = Path(root)
    report = json.loads((root / 'result.json').read_text())
    checks = 0
    errors = []

    def ck(label, good):
        nonlocal checks
        checks += 1
        if not bool(good):
            errors.append(label)

    ck('producer success', report['passed'] and not report['errors'])
    ck('analytic tests', report['analytic_tests']['returncode'] == 0)
    ck('pinned input hashes', all(Path(p).is_file() and sha(p) == h for p, h in report['pins'].items()))
    ck('registered thresholds', report['parameters'] == {'near_zero': 1e-6, 'nonmonotone': 1e-8,
                                                           'fine_clock_tolerance': 1e-5, 'slope_floor': 1e-8})
    ck('coverage', len(report['cases']) == 12 and len(report['groups']) == 4)
    stats = {'intervals': 0, 'unresolved': 0, 'min_sample': float('inf'), 'max_kkt_reaction_error': 0.}
    dens = (8192, 16384, 32768)
    for n in (16, 32):
        for load in (0, 1):
            series = []
            for den in dens:
                name = f'load{load}_n{n}_dt{den}'
                arr = SOURCE / (name + '.npz')
                signed = json.loads((PREVIOUS / ('case-' + name + '.json')).read_text())
                row = report['cases'][name]
                ck(name + ' prior signed hash', sha(arr) == signed['audit_signature']['array'] == row['source_sha256'])
                with np.load(arr, allow_pickle=False) as z:
                    t, r, mr, mt = (z[k].copy() for k in ('time', 'reaction', 'mid_reaction', 'mid_time'))
                    cells = [z['cell_faces_0'], z['cell_faces_1']]
                    patch = z['interface_faces']; b = z['load_gradient']
                    def load_at(time):
                        q = time * 128
                        return (128*q if q <= .25 else 64-128*q if q <= .75 else 128*(q-1)) if load else 0.
                    err = 0.
                    for states, times, values in ((z['x'], t, r), (z['mid_x'], mt, mr)):
                        for x, time, value in zip(states, times, values):
                            err = max(err, abs(independent_reaction(x, cells, patch, b, load_at(time)) - value))
                    stats['max_kkt_reaction_error'] = max(stats['max_kkt_reaction_error'], err)
                    ck(name + ' all reactions independently reassembled', err < 1e-9)
                ck(name + ' clocks', np.array_equal(t, np.arange(den // 128 + 1) / den) and
                   np.array_equal(mt, (np.arange(den // 128) + .5) / den))
                ck(name + ' reaction arrays', np.array_equal(t, row['times']) and
                   np.array_equal(r, row['endpoint_reaction']) and np.array_equal(mr, row['midpoint_reaction']))
                ck(name + ' finite', np.isfinite(r).all() and np.isfinite(mr).all())
                expected = [flags(float(a), float(b), float(c)) for a, b, c in zip(r[:-1], mr, r[1:])]
                ck(name + ' flags', expected == row['flags'])
                ck(name + ' min', float(min(r.min(), mr.min())) == row['minimum_sampled_reaction'])
                stats['intervals'] += len(expected)
                stats['unresolved'] += sum(x['status'] == 'unresolved' for x in expected)
                stats['min_sample'] = min(stats['min_sample'], float(min(r.min(), mr.min())))
                series.append((t, r))
            a, b, c = series
            e1 = float(np.max(np.abs(a[1] - b[1][::2])))
            e2 = float(np.max(np.abs(b[1] - c[1][::2])))
            row = report['groups'][f'{n}_{load}']
            ck(f'{n}_{load} nested times', np.array_equal(a[0], b[0][::2]) and np.array_equal(b[0], c[0][::2]))
            ck(f'{n}_{load} error arithmetic', e1 == row['coarse_fine_max_abs'] and e2 == row['fine_finer_max_abs'] and e2 <= 1e-5)
        frozen = report['frozen_controls'][str(n)]
        path = root / frozen['mesh_file']
        ck(f'{n} frozen output hash', sha(path) == frozen['mesh_sha256'])
        with np.load(path, allow_pickle=False) as z:
            x = z['x']; cells = [z['cell_faces_0'], z['cell_faces_1']]; patch = z['interface_faces']; b = z['load_gradient']
            with np.load(SOURCE / f'load0_n{n}_dt8192.npz', allow_pickle=False) as orig:
                ck(f'{n} source geometry', all(np.array_equal(u, v) for u, v in
                   [(x, orig['x'][0]), (cells[0], orig['cell_faces_0']), (cells[1], orig['cell_faces_1']),
                    (patch, orig['interface_faces']), (b, orig['load_gradient']), (z['target_volumes'], orig['target_volumes'])]))
            zero = independent_reaction(x, cells, patch, b, 0.)
            one = independent_reaction(x, cells, patch, b, 1.)
            ck(f'{n} affine intercept slope', abs(zero - frozen['intercept']) < 1e-9 and
               abs(one - zero - frozen['slope']) < 1e-9 and abs(one - zero) > 1e-8)
            for f, value in frozen['probes'].items():
                ck(f'{n} probe {f}', abs(independent_reaction(x, cells, patch, b, float(f)) - value) < 1e-9)
            for name, p in frozen['profiles'].items():
                registered = {'interior': [-1., .3], 'boundary': [-1., 1.],
                              'hidden': [1., -.5, .0525], 'grazing': [1., -.5, .0625]}
                ck(f'{n} {name} registered profile', p['reaction_polynomial_descending'] == registered[name] and
                   p['time'] == [0., .25, .5, .75, 1.])
                tt = np.array(p['time']); forces = np.array(p['forces']); expected = np.polyval(p['reaction_polynomial_descending'], tt)
                actual = np.array([independent_reaction(x, cells, patch, b, f) for f in forces])
                err = float(np.max(abs(actual - np.asarray(p['actual_reactions']))))
                stats['max_kkt_reaction_error'] = max(stats['max_kkt_reaction_error'], err)
                ck(f'{n} {name} independent solve', err < 1e-9 and np.max(abs(actual-expected)) < 1e-9)
                ck(f'{n} {name} sample flags', flags(actual[0], actual[2], actual[4]) == p['three_sample_flags'])
                if name == 'interior': ck(f'{n} interior sign', actual[0] > 0 and actual[2] < 0)
                if name == 'boundary': ck(f'{n} boundary zero', abs(actual[-1]) < 1e-9)
                if name == 'hidden': ck(f'{n} hidden dip', expected[1] < 0 and np.all(expected[[0,2,4]] > 0))
                if name == 'grazing': ck(f'{n} grazing', expected[1] == 0 and np.all(expected[[0,2,4]] > 0))
    ck('all unresolved', stats['intervals'] == stats['unresolved'] == 1792)
    result = {'passed': not errors, 'checks': checks, 'errors': errors, 'statistics': stats,
              'input_sha256': sha(root / 'result.json'), 'auditor_sha256': sha(__file__),
              'scope': 'sampled replay and frozen controls only; no continuous-time event certificate'}
    (HERE / 'independent-audit.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
    if errors:
        raise SystemExit(1)


if __name__ == '__main__':
    main(sys.argv[1])
