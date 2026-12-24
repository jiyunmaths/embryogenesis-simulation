"""Independent saved-root audit. No imports from the producer or model package."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import time

import numpy as np
from scipy.optimize import linear_sum_assignment


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def bounds(p):
    return np.array([(p['vsg1']+p['vsg2'])/p['kdg'], (p['vsn1']+p['vsn2'])/p['kdn'],
                     (p['vsfr1']+p['vsfr2'])/p['kdfr'], 1.])


def rate(p, x, S):
    x = np.asarray(x)
    G, N, R, E = np.moveaxis(x, -1, 0)
    H = lambda u, k, n: u**n/(k**n+u**n)
    return np.stack([
        (p['vsg1']*H(E, p['Kag1'], p['r'])+p['vsg2']*H(G, p['Kag2'], p['s']))*(1-H(N, p['Kig'], p['q']))-p['kdg']*G,
        (p['vsn1']*(1-H(E, p['Kin1'], p['u']))+p['vsn2']*H(N, p['Kan'], p['v']))*(1-H(G, p['Kin2'], p['w']))-p['kdn']*N,
        p['vsfr2']*H(G, p['Kafr'], 1)+p['vsfr1']*(1-H(N, p['Kifr'], 1))-p['kdfr']*R,
        p['va']*R*S/(S+p['Kd'])*(1-E)/(p['Ka']+1-E)-p['vin']*E/(p['Ki']+E)], axis=-1)


def source(l, N):
    return l['basal']+l['vsf']*N**l['z']/(l['Kaf']**l['z']+N**l['z'])


def derivative(fun, z, h=2e-6):
    eye = np.eye(len(z))
    return np.column_stack([(fun(z+h*e)-fun(z-h*e))/(2*h) for e in eye])


def eig_error(a, b):
    a, b = np.asarray(a), np.asarray(b)
    if len(a) != len(b):
        return 1e99
    ii, jj = linear_sum_assignment(abs(a[:, None]-b[None, :]))
    return float(np.max(abs(a[ii]-b[jj])))


def stability(eigs, margin):
    m = np.max(np.real(eigs))
    return 'stable' if m < -margin else 'unstable' if m > margin else 'marginal'


def bands(x, B):
    g, n = (np.asarray(x)[..., :2]/B[:2]).T
    return np.where((n >= .8) & (g <= .1), 0, np.where((g >= .8) & (n <= .1), 1, np.where((g >= .25) & (n >= .25), 2, 3)))


def audit(output):
    started = time.perf_counter()
    out = Path(output)
    load = lambda name: json.loads((out/name).read_text())
    cfg, result = load('registration.json'), load('result.json')
    p, B = cfg['parameters'], bounds(cfg['parameters'])
    limits, checks = cfg['limits'], []
    def check(name, value, limit=0.):
        checks.append(dict(name=name, value=float(value), limit=float(limit), passed=bool(value <= limit)))
    for name, expected in cfg['parent']['hashes'].items():
        check('parent/'+name, sha(Path(cfg['parent']['root'])/name) != expected)
    check('registration_hash', sha(out/'registration.json') != result['protocol_sha256'])
    for name, expected in result['artifact_hashes'].items():
        check('artifact/'+name, sha(out/name) != expected)
    for path, expected in load('sources.json').items():
        check('snapshot/'+path, sha(out/'source'/path) != expected)
    single = load('single_cell.json')
    summary = dict(single_residual=0., single_eigenvalues=0., single_physical=0., single_classification=0.,
                   mixture_residual=0., mixture_eigenvalues=0., mixture_physical=0., mixture_classification=0., mixture_mode_count=0.,
                   endpoint_residual=0., endpoint_eigenvalues=0., endpoint_physical=0., endpoint_classification=0.,
                   endpoint_reference_difference=0., endpoint_movement_error=0., endpoint_parent_mapping=0.)
    update = lambda key, v: summary.__setitem__(key, max(summary[key], float(v)))
    for point in single:
        S = point['signal']
        for r in point['roots']:
            z = np.array(r['state'])/B
            fun = lambda v: rate(p, v*B, S)/B
            eig = np.linalg.eigvals(derivative(fun, z))
            update('single_residual', np.max(abs(fun(z))))
            update('single_physical', max(0., -z.min(), z.max()-1))
            update('single_eigenvalues', eig_error(eig, np.array(r['eigenvalues'])@[1, 1j]))
            update('single_classification', stability(eig, limits['stability_margin']) != r['stability'] or int(bands(np.array(r['state']), B)) != r['band'])
    mixture = load('mixtures.json')
    variants = {}
    for case in mixture:
        name, counts = case['variant'], np.array(case['counts'])
        variants.setdefault(name, dict(cases=0, roots=0, stable_distinct_roots=0))
        variants[name]['cases'] += 1
        l = dict(cfg['ligand_parameters'])
        l['vsf'] *= cfg['mixtures']['variants'][name]['source']
        l['basal'] *= cfg['mixtures']['variants'][name]['source']
        l['kdf'] *= cfg['mixtures']['variants'][name]['loss']
        k = len(counts)
        Fmax = source(l, B[1])/l['kdf']
        scales = np.r_[np.tile(B, k), Fmax]
        def fun(z):
            u = z*scales
            x, F = u[:-1].reshape(k, 4), u[-1]
            return np.r_[rate(p, x, F).ravel(), counts @ source(l, x[:, 1])/sum(counts)-l['kdf']*F]/scales
        for r in case['roots']:
            variants[name]['roots'] += 1
            x, F = np.array(r['state']), r['ligand']
            z = np.r_[x.ravel(), F]/scales
            eigenvalues = [np.linalg.eigvals(derivative(fun, z))]
            for cell, count in zip(x, counts):
                eigenvalues.append(np.tile(np.linalg.eigvals(derivative(lambda v: rate(p, v*B, F)/B, cell/B)), count-1))
            eig = np.concatenate(eigenvalues)
            status = stability(eig, limits['stability_margin'])
            gap = float(np.max(abs(x[:, None, :2]/B[:2]-x[None, :, :2]/B[:2])))
            distinct = gap >= limits['distinct_gene_profile']
            variants[name]['stable_distinct_roots'] += int(status == 'stable' and distinct)
            update('mixture_residual', np.max(abs(fun(z))))
            update('mixture_physical', max(0., -z.min(), z.max()-1))
            update('mixture_eigenvalues', eig_error(eig, np.array(r['eigenvalues'])@[1, 1j]))
            update('mixture_mode_count', abs(len(eig)-(4*sum(counts)+1)))
            update('mixture_classification', status != r['stability'] or distinct != r['distinct'] or bands(x, B).tolist() != r['bands'])
    for name, v in variants.items():
        for key, value in v.items():
            check('summary/'+name+'/'+key, value != result['mixtures'][name][key])
    endpoints = load('endpoints.json')
    parent = Path(cfg['parent']['root'])
    parents = {step: dict(np.load(parent/(step+'.npz'))) for step in cfg['actual_endpoints']['variants']}
    l = cfg['ligand_parameters']
    Fmax = source(l, B[1])/l['kdf']
    for row in endpoints:
        n = len(row['active_indices'])
        scales = np.r_[np.tile(B, n), np.full(n, Fmax)]
        d = parents[row['step']]
        c, li, bi, pi = row['branch'], row['scale_index'], row['topology_index'], row['preparation_index']
        active = np.flatnonzero(d['alive'][c, li, bi, pi])
        x0, F0 = d['state'][-1, c, li, bi, pi, active], d['ligand'][-1, c, li, bi, pi, active]
        initial = np.r_[x0.ravel(), F0]/scales
        A = np.zeros((n, n))
        index = {old: i for i, old in enumerate(active)}
        for i, old in enumerate(active):
            for mapping in ['left', 'right']:
                A[i, index[d[mapping][c, li, bi, pi, old]]] += cfg['edge_conductance']
        K = np.diag(A.sum(1))-A
        update('endpoint_parent_mapping', np.max(abs(K-np.array(row['K']))))
        update('endpoint_parent_mapping', np.max(abs(x0-np.array(row['initial_state']))))
        update('endpoint_parent_mapping', np.max(abs(F0-np.array(row['initial_ligand']))))
        def fun(z):
            y = z*scales
            x, F = y[:4*n].reshape(n, 4), y[4*n:]
            return np.r_[rate(p, x, F).ravel(), source(l, x[:, 1])-l['kdf']*F-K@F]/scales
        zs = {}
        for name, r in row['solvers'].items():
            z = np.r_[np.array(r['state']).ravel(), r['ligand']]/scales
            zs[name] = z
            eig = np.linalg.eigvals(derivative(fun, z))
            residual = float(np.max(abs(fun(z))))
            physical = max(0., -z.min(), z.max()-1)
            movement = float(np.max(abs(z-initial)))
            update('endpoint_residual', residual)
            update('endpoint_physical', physical)
            update('endpoint_eigenvalues', eig_error(eig, np.array(r['eigenvalues'])@[1, 1j]))
            update('endpoint_movement_error', abs(movement-r['movement']))
            update('endpoint_classification', stability(eig, limits['stability_margin']) != r['stability'] or
                   (movement <= cfg['actual_endpoints']['endpoint_locality_limit']) != r['nearby'] or
                   (residual <= limits['root_residual'] and physical <= limits['physical_violation']) != r['valid'])
        update('endpoint_reference_difference', np.max(abs(zs['primary']-zs['reference'])))
    for fold in load('folds.json')['roots']:
        z = np.array(fold['state'])/B
        S = fold['signal']
        fun = lambda v: rate(p, v*B, S)/B
        J = derivative(fun, z)
        eig = np.linalg.eigvals(J)
        U, _, Vh = np.linalg.svd(J)
        v, w = Vh[-1], U[:, -1]
        w /= w@v
        h = 1e-4
        curve = w @ ((fun(z+h*v)-2*fun(z)+fun(z-h*v))/h**2)
        trans = w @ ((rate(p, z*B, S+1e-6)-rate(p, z*B, S-1e-6))/(2e-6*B))
        ordinary = bool(min(abs(eig)) <= limits['fold_eigenvalue'] and
                        abs(curve) > limits['fold_nondegeneracy'] and abs(trans) > limits['fold_nondegeneracy'] and
                        sorted(abs(eig))[1] > limits['stability_margin'])
        label = f'fold/{S:.10f}/'
        check(label+'residual', np.max(abs(fun(z))), limits['fold_residual'])
        check(label+'eigenvalue', min(abs(eig)), limits['fold_eigenvalue'])
        check(label+'classification', ordinary != fold['ordinary_fold'])
    # Uniform local modes reconstructed without the producer's graph/mode helper.
    for row in result['uniform']:
        x, F = np.array(row['state']), row['ligand']
        for name, offsets in [('ring', [1]), ('degree_six', [1, 2, 3])]:
            n = cfg['cells']
            W = np.zeros((n, n))
            for i in range(n):
                for j in range(n):
                    if (j-i) % n in offsets or (i-j) % n in offsets:
                        W[i, j] = cfg['edge_conductance']/len(offsets)
            lam = np.linalg.eigvalsh(np.diag(W.sum(1))-W)
            maxima = []
            for value in lam:
                scale = np.r_[B, Fmax]
                def mode_fun(v):
                    u = v*scale
                    return np.r_[rate(p, u[:4], u[4]), source(l, u[1])-l['kdf']*u[4]-value*(u[4]-F)]/scale
                maxima.append(np.linalg.eigvals(derivative(mode_fun, np.r_[x, F]/scale)).real.max())
            check(f'uniform/{F}/{name}/modes', np.max(abs(np.array(maxima)-row['local'][name]['mode_max_real'])), limits['jacobian_difference'])
    for name, value in summary.items():
        limit = limits['root_residual'] if name.endswith('residual') else limits['physical_violation'] if name.endswith('physical') else limits['jacobian_difference'] if name.endswith('eigenvalues') else limits['reference_root_difference'] if name == 'endpoint_reference_difference' else 1e-12 if name.endswith('error') else 0.
        check(name, value, limit)
    return dict(version='identity-state-map-independent-audit-v1', passed=all(c['passed'] for c in checks),
                checks=checks, maxima=summary, result_sha256=sha(out/'result.json'), elapsed_seconds=time.perf_counter()-started)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output')
    args = parser.parse_args()
    result = audit(args.output)
    path = Path(args.output)/'independent_audit.json'
    path.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(json.dumps(dict(passed=result['passed'], checks=len(result['checks']), failed=[c for c in result['checks'] if not c['passed']])))
    raise SystemExit(0 if result['passed'] else 1)
