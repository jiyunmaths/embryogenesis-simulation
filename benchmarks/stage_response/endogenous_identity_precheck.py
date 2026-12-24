"""Source-only registration checks for restoration of endogenous reception.

No regulatory trajectory or root search is run here. Frozen-secretion linear
ligand equilibria are diagnostics of the registered source, not predictions of
the coupled nonlinear endpoint and never a reason to change inputs or graphs.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from embryo.growing_local_transport import ring_geometry
from embryo.noise_formation import activity_bands, ligand_production
from embryo.tristable import TristableCircuit


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def clean(value):
    if isinstance(value, np.ndarray):
        return clean(value.tolist())
    if isinstance(value, np.generic):
        return clean(value.item())
    if isinstance(value, dict):
        return {key: clean(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean(item) for item in value]
    return value


def geometry(capacities, ancestor, permutation, diffusivity):
    """Describe native and rewired conservative operators in original indices."""
    V, ancestor = np.asarray(capacities), np.asarray(ancestor)
    order = np.concatenate([np.flatnonzero(ancestor == family) for family in permutation])
    native, ordered = ring_geometry(V, diffusivity), ring_geometry(V[order], diffusivity)
    K = np.zeros_like(native['K'])
    K[np.ix_(order, order)] = ordered['K']
    L = -K / V[:, None]
    return dict(order=order, native=native, K=K, laplacian=L,
                eigenvalues=-np.linalg.eigvalsh(K / np.sqrt(V[:, None] * V[None, :]))[::-1])


def inspect_source(cfg, initial):
    """Only algebra on existing, pinned source arrays and declared geometries."""
    checks = []
    def check(name, value, limit=0.):
        value, limit = float(value), float(limit)
        checks.append(dict(name=name, value=value, limit=limit,
                           passed=bool(np.isfinite(value) and value <= limit)))
    P, n = cfg['populations'], cfg['cells']
    x, F, V = initial['x'], initial['F'], initial['capacities']
    expected = dict(x=(2, P, n, 4), F=(2, P, n), capacities=(n,),
                    ids=(P,), source_dt=(2,), source_windows=(2, 3, P, n, 2),
                    source_codes=(2, 3, P, n), stable_codes=(2, P, n),
                    formation_opposing=(2, P), production=(2, P),
                    degradation=(2, P), initial_total=(P,))
    for name, shape in expected.items():
        check('source/shape/' + name, np.asarray(initial[name]).shape != shape)
    if any(not c['passed'] for c in checks):
        return dict(passed=False, checks=checks, source_diagnostics=None, geometry_diagnostics=[])
    check('source/ids', not np.array_equal(initial['ids'], np.arange(P)))
    check('source/unit_capacities', not np.array_equal(V, np.ones(n)))
    for name, values in initial.items():
        if np.asarray(values).dtype.kind in 'fci':
            check('source/finite/' + name, not np.isfinite(values).all())
    check('source/physical', max(0., float(-x.min()), float((x[..., 3] - 1).max()), float(-F.min())))
    check('source/shared_ligand', float(np.ptp(F, axis=-1).max()), 1e-12)
    cell = TristableCircuit(cfg['parameters'], cfg['common_signal'])
    codes = activity_bands(initial['source_windows'][..., 0], initial['source_windows'][..., 1], cell.upper_bounds[:2])
    check('source/codes', not np.array_equal(codes, initial['source_codes']))
    stable = np.full((2, P, n), -1, dtype=np.int64)
    for code in [0, 1]:
        stable[(codes == code).all(1)] = code
    check('source/stable_codes', not np.array_equal(stable, initial['stable_codes']))
    opposing = ((codes == 0).sum(-1) >= 2) & ((codes == 1).sum(-1) >= 2)
    check('source/retained_opposition', not np.array_equal(opposing.all(1), initial['formation_opposing']))
    Q = (F * V).sum(-1)
    scale = np.maximum.reduce([np.broadcast_to(initial['initial_total'], Q.shape),
                               abs(initial['production']), abs(initial['degradation'])])
    check('source/inherited_ligand_budget', float((abs(Q - initial['initial_total']
        - initial['production'] + initial['degradation']) / scale).max()), cfg['limits']['relative_ligand_budget'])
    permutation = np.asarray(cfg['permutation'], dtype=int)
    check('permutation/complete_bijection', not np.array_equal(np.sort(permutation), np.arange(n)))
    check('permutation/nontrivial', np.array_equal(permutation, np.arange(n)))
    if any(not c['passed'] for c in checks):
        return dict(passed=False, checks=checks, source_diagnostics=None, geometry_diagnostics=[])
    geometries = []
    capacities, ancestor = V.copy(), np.arange(n)
    for generation in range(3):
        graph = geometry(capacities, ancestor, permutation, cfg['diffusivity'])
        native, K, L = graph['native'], graph['K'], graph['laplacian']
        suffix = str(generation)
        check('geometry/row_sum/' + suffix, float(abs(L.sum(1)).max()), 1e-12)
        check('geometry/amount_conservation/' + suffix, float(abs(capacities @ L).max()), 1e-12)
        check('geometry/weighted_symmetry/' + suffix, float(abs(capacities[:, None] * L
            - (capacities[:, None] * L).T).max()), 1e-12)
        check('geometry/nonpositive_offdiagonal_K/' + suffix,
              max(0., float((K - np.diag(np.diag(K))).max())), 1e-12)
        check('geometry/unchanged_capacity/' + suffix, abs(float(capacities.sum()) - float(V.sum())), 1e-12)
        check('geometry/spectrum_isomorphism/' + suffix,
              float(abs(graph['eigenvalues'] - native['transport_eigenvalues']).max()), cfg['limits']['transport_spectrum'])
        check('geometry/all_ancestors_contiguous/' + suffix,
              any(np.ptp(np.flatnonzero(ancestor[graph['order']] == a)) + 1 != (ancestor == a).sum() for a in range(n)))
        geometries.append(dict(generation=generation, capacities=capacities.copy(), ancestor=ancestor.copy(),
            order=graph['order'], native_K=native['K'], rewired_K=K,
            native_eigenvalues=native['transport_eigenvalues'], rewired_eigenvalues=graph['eigenvalues'],
            used_during_rewire=bool(generation in [0, 1])))
        capacities = np.repeat(capacities, 2) * np.tile(cfg['division_fractions'], len(capacities))
        ancestor = np.repeat(ancestor, 2)
    q = ligand_production(cfg['ligand_parameters'], x[..., 1])
    k = cfg['ligand_parameters']['kdf']
    native = ring_geometry(V, cfg['diffusivity'])
    local_dot = q - k * F + F @ native['laplacian'].T
    shared_dot = (q @ V / V.sum())[..., None] - k * F
    frozen_local = np.linalg.solve(k * np.eye(n) - native['laplacian'], q.reshape(-1, n).T).T.reshape(F.shape)
    frozen_shared = (q @ V / (k * V.sum()))
    # A homogeneous progenitor control has no source of label asymmetry before
    # the declared unequal-concentration partition. It is not a noisy cohort.
    progenitor = np.asarray(cfg['initial_cell'])
    check('naive/intracellular_root', float(abs(cell.rhs(progenitor, cfg['common_signal']) / cell.upper_bounds).max()), 1e-10)
    check('naive/endogenous_ligand_root', abs(float(ligand_production(cfg['ligand_parameters'], progenitor[1])
        - k * cfg['common_signal'])), 1e-12)
    diagnostics = dict(stable_N_per_clock=(stable == 0).sum((1, 2)), stable_G_per_clock=(stable == 1).sum((1, 2)),
        stable_other_per_clock=(stable < 0).sum((1, 2)), source_retained_count=initial['formation_opposing'].sum(-1),
        initial_F_min=F.min(-1), initial_F_max=F.max(-1), local_initial_dF=local_dot,
        shared_initial_dF=shared_dot, frozen_secretion_local_equilibrium=frozen_local,
        frozen_secretion_shared_equilibrium=frozen_shared,
        frozen_secretion_caveat='Only ligand equilibria with source N held fixed; nonlinear regulatory endpoints remain unobserved. No dose, duration, topology or selection is changed using these diagnostics.')
    return clean(dict(passed=all(c['passed'] for c in checks), checks=checks,
        source_diagnostics=diagnostics, geometry_diagnostics=geometries,
        permutation_sha256=hashlib.sha256(json.dumps(cfg['permutation'], separators=(',', ':')).encode()).hexdigest(),
        new_trajectory_integrations=0, new_root_searches=0))


def precheck(cfg):
    root = Path(cfg['source']['root'])
    checks = []
    def check(name, value):
        checks.append(dict(name=name, value=float(value), limit=0., passed=not bool(value)))
    for name, pin in cfg['source']['hashes'].items():
        check('pin/' + name, sha(root / name) != pin)
    manifest = json.loads((root / 'manifest.json').read_text())['files']
    for name, value in manifest.items():
        pin = value['sha256'] if isinstance(value, dict) else value
        check('source_manifest/' + name, sha(root / name) != pin)
    result = json.loads((root / 'result.json').read_text())
    audit = json.loads((root / 'independent_audit.json').read_text())
    verification = json.loads((root / 'verification.json').read_text())
    check('source/qualified', not (result['complete'] and result['numerical_pass'] and audit['qualified'] and verification['passed']))
    old = json.loads((root / 'registration.json').read_text())
    for name in ['parameters', 'ligand_parameters', 'initial_cell', 'common_signal']:
        check('unchanged/' + name, cfg[name] != old[name])
    with np.load(root / 'initial.npz', allow_pickle=False) as data:
        initial = dict(data)
    report = inspect_source(cfg, initial)
    report['checks'] = checks + report['checks']
    report['passed'] = all(c['passed'] for c in report['checks'])
    report.update(version='endogenous-identity-source-precheck-v1', source_hashes=cfg['source']['hashes'],
        source_manifest_file_count=len(manifest), new_trajectory_integrations=0, new_root_searches=0)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protocol', default='docs/endogenous_identity_protocol.json')
    parser.add_argument('--output', default='docs/endogenous_identity_precheck.json')
    args = parser.parse_args()
    report = precheck(json.loads(Path(args.protocol).read_text()))
    report.update(protocol_sha256=sha(args.protocol), generator_sha256=sha(__file__))
    Path(args.output).write_text(json.dumps(clean(report), indent=2, allow_nan=False) + '\n')
    print(json.dumps(dict(passed=report['passed'], checks=len(report['checks']),
        new_trajectory_integrations=0, new_root_searches=0)))
    raise SystemExit(0 if report['passed'] else 1)


if __name__ == '__main__':
    main()
