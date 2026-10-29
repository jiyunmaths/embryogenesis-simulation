"""Saved-result audit and decision summary; no imports from embryo."""
import hashlib
import itertools
import json
from pathlib import Path

import numpy as np

ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/mechanics-shape-screen')
OUT = Path(__file__).resolve().parent


def digest(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        for block in iter(lambda: f.read(8*1024**2), b''):
            h.update(block)
    return h.hexdigest()


def main():
    protocol = json.loads((ROOT/'protocol.json').read_text())
    spec = protocol['specification']
    summary = json.loads((ROOT/'summary.json').read_text())
    assert summary['passed'] and summary['evaluations'] == 288
    for p, h in protocol['source_sha256'].items():
        assert digest(p) == h, p
    sources = []
    max_metric_error = 0.
    for src in spec['sources']:
        filename = src['key']+'.json'
        assert digest(ROOT/filename) == summary['result_files_sha256'][filename]
        result = json.loads((ROOT/filename).read_text())
        assert result['source'] == src
        assert digest(src['path']) == src['sha256']
        # Rebuild the shape covariance from the raw field, independently.
        with np.load(src['path'], allow_pickle=False) as z:
            meta = json.loads(str(z['metadata']))
            c = meta['config']
            phi = z['phi'].astype(float)
            h = phi*phi*(3-2*phi)
            union = np.minimum(h.sum(0), 1.)
        del phi, h
        coordinate = (np.arange(c['grid'])+.5)*2*c['extent']/c['grid']-c['extent']
        xyz = np.stack(np.meshgrid(coordinate, coordinate, coordinate, indexing='ij')).reshape(3, -1)
        u = union.ravel()
        mean = xyz@u/u.sum()
        covariance = (xyz*u)@xyz.T/u.sum()-np.outer(mean, mean)
        eigen, vectors = np.linalg.eigh(covariance)
        np.testing.assert_allclose(eigen, result['eigenvalues'], rtol=1e-12, atol=1e-13)
        ratio = np.sqrt(eigen[-1]/eigen[0])
        z = np.log(result['activator']); z -= z.mean()
        n, v = len(z), np.asarray(result['volumes'])
        g = np.asarray(result['conductance'])
        area = np.asarray(result['area'])
        centers = np.asarray(result['centers'])
        dipole = z@centers/np.sqrt(n*(z@z))
        for k, tensor in enumerate(result['basis_tensor_rates']):
            dcov = np.array(tensor['covariance'])
            dmin = vectors[:, 0]@dcov@vectors[:, 0]
            dmax = vectors[:, -1]@dcov@vectors[:, -1]
            dratio = ratio/2*(dmax/eigen[-1]-dmin/eigen[0])
            dc = np.array(tensor['centers'])
            dp = z@dc/np.sqrt(n*(z@z))
            calculated = dict(axis_ratio=dratio, segregation=dipole@dp/np.linalg.norm(dipole))
            for name, base, ratekey in [('conductance', g, 'moran_conductance'), ('area', area, 'moran_area')]:
                d = np.array(tensor[name])
                np.testing.assert_allclose(d, d.T, rtol=0, atol=1e-14)
                np.testing.assert_array_equal(np.diag(d), np.zeros(n))
                initial = n*(z@base@z)/(base.sum()*(z@z))
                calculated[ratekey] = n*((z@d@z)*base.sum()-(z@base@z)*d.sum())/(base.sum()**2*(z@z))
                calculated['total_'+name] = d.sum()/2
                np.testing.assert_allclose(initial, result['initial'][ratekey], rtol=1e-13)
            for key, value in calculated.items():
                error = abs(value-result['basis_rates'][k][key])
                max_metric_error = max(max_metric_error, error)
                assert error < 1e-11, (src['key'], key, error)
        for validation in result['validations']:
            assert validation['force_identity_error'] <= spec['limits']['force_identity']
            cg, ca, chi = validation['parameters']
            w = [1, cg, ca, chi, cg*chi]
            predicted = {k: sum(wi*b[k] for wi, b in zip(w, result['basis_rates'])) for k in result['initial']}
            for check in validation['checks']:
                assert check['support_unchanged']
                for k, err in check['errors'].items():
                    assert err <= spec['limits']['derivative_absolute']+spec['limits']['derivative_relative']*abs(predicted[k])
        for row in result['rows']:
            w = [1, row['c_gamma'], row['c_A'], row['chi'], row['c_gamma']*row['chi']]
            for key in row['rate']:
                expected = sum(wi*b[key] for wi, b in zip(w, result['basis_rates']))
                np.testing.assert_allclose(expected, row['rate'][key], rtol=1e-13, atol=1e-14)
                np.testing.assert_allclose(expected-result['basis_rates'][0][key], row['excess_over_passive'][key], rtol=1e-13, atol=1e-14)
            assert row['tension_lower_bound'] > 0 and row['adhesion_min'] > 0
        assert [(r['c_gamma'], r['c_A'], r['chi']) for r in result['rows']] == list(
            itertools.product(spec['c_gamma'], spec['c_A'], spec['chi']))
        sources.append(result)
        print('Reviewed', src['key'], flush=True)
    for pair in summary['pairs']:
        a, b = [next(r for r in sources if r['source']['history'] == pair['history']
                     and r['source']['clock'] == clock) for clock in ('coarse', 'fine')]
        for metric, saved_error in pair['maximum_rate_errors'].items():
            recomputed = max(abs(x['rate'][metric]-y['rate'][metric]) for x, y in zip(a['rows'], b['rows']))
            assert recomputed == saved_error and recomputed <= spec['limits']['source_clock_rate']
    fine = [r for r in sources if r['source']['clock'] == 'fine']
    selection = {}
    for metric in ('moran_conductance', 'axis_ratio'):
        scores = []
        for j, row in enumerate(fine[0]['rows']):
            point = (row['c_gamma'], row['c_A'], row['chi'])
            if point == (0, 0, 0):
                continue
            minimum = min(r['rows'][j]['excess_over_passive'][metric] for r in fine)
            scores.append((minimum, point, j))
        scores.sort(key=lambda x: (-x[0], x[1]))
        minimum, point, j = scores[0]
        details = []
        if minimum > 0:
            for r in fine:
                row = r['rows'][j]
                w = np.array([1, *point[:2], point[2], point[0]*point[2]])
                dv = sum(wi*np.array(b['volumes']) for wi, b in zip(w, r['basis_tensor_rates']))
                dc = sum(wi*np.array(b['centers']) for wi, b in zip(w, r['basis_tensor_rates']))
                details.append(dict(history=r['source']['history'], **row,
                    max_relative_volume_rate=float(abs(dv/np.array(r['volumes'])).max()),
                    max_centroid_speed=float(np.linalg.norm(dc, axis=1).max())))
        selection[metric] = dict(positive_direction=minimum > 0, best_minimum_excess=minimum,
                                parameters=point if minimum > 0 else None, histories=details)
    result = dict(local_screen_accepted=True, independent_histories=3, new_histories=0,
        sources=6, evaluations=288, protocol_sha256=digest(ROOT/'protocol.json'),
        result_sha256=summary['result_files_sha256'], seconds=summary['seconds'],
        max_independently_recomputed_metric_error=max_metric_error,
        max_force_decomposition_error=max(v['force_identity_error'] for r in sources for v in r['validations']),
        source_clock_pairs=summary['pairs'], selection=selection,
        initial=[dict(history=r['source']['history'], **r['initial'], permutation_null=r['permutations']) for r in fine],
        fine_basis=[dict(history=r['source']['history'], names=r['basis_names'], rates=r['basis_rates']) for r in fine],
        scope='Local fixed-state derivative screen, not a surrogate qualification, evolved sorting, persistent axis, or general coupling phase diagram.')
    (OUT/'review.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(json.dumps(dict(selection=selection, seconds=summary['seconds']), indent=2))


if __name__ == '__main__':
    main()
