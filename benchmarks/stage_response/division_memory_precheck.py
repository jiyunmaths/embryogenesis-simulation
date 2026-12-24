"""Source-only checks for the bounded division and local-signal memory assay.

No regulatory trajectory or new equilibrium is calculated here.  Division is
checked as an amount-conserving map on the inherited source arrays; those are
algebra tests of the event operator, not a forecast of the state at event time.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def hill(x, k, power):
    x = np.asarray(x)
    return x**power / (k**power + x**power)


def cell_rhs(p, x, signal):
    """Independent GNRE equations, used only at already certified source roots."""
    G, N, R, E = np.asarray(x, float)
    pg = p['vsg1']*hill(E, p['Kag1'], p['r']) + p['vsg2']*hill(G, p['Kag2'], p['s'])
    pn = p['vsn1']*(1-hill(E, p['Kin1'], p['u'])) + p['vsn2']*hill(N, p['Kan'], p['v'])
    pr = p['vsfr2']*hill(G, p['Kafr'], 1) + p['vsfr1']*(1-hill(N, p['Kifr'], 1))
    activation = p['va']*R*signal/(signal+p['Kd'])
    return np.array([pg*(1-hill(N, p['Kig'], p['q']))-p['kdg']*G,
                     pn*(1-hill(G, p['Kin2'], p['w']))-p['kdn']*N,
                     pr-p['kdfr']*R,
                     activation*(1-E)/(p['Ka']+1-E)-p['vin']*E/(p['Ki']+E)])


def ring(widths, diffusivity):
    """Independent periodic finite-volume geometry, one unit-area face per edge."""
    widths = np.asarray(widths, float)
    distance = (widths + np.roll(widths, -1))/2
    conductance = diffusivity/distance
    n = len(widths)
    K = np.zeros((n, n))
    for i, g in enumerate(conductance):
        j = (i+1) % n
        K[i, i] += g
        K[j, j] += g
        K[i, j] -= g
        K[j, i] -= g
    return dict(capacities=widths, face_distances=distance,
                edge_conductances=conductance, K=K,
                laplacian=-K/widths[:, None])


def report(cfg):
    checks = []
    def check(name, value, limit=0.):
        value = float(value)
        checks.append(dict(name=name, value=value, limit=float(limit),
                           passed=bool(np.isfinite(value) and value <= limit)))

    manifests = {}
    for section in ['source', 'memory_reference']:
        spec = cfg[section]
        root = Path(spec['root'])
        for filename, expected in sorted(spec['hashes'].items()):
            check(f'pin/{section}/{filename}', sha(root/filename) != expected)
        manifest = json.loads((root/'manifest.json').read_text())
        for filename, expected in sorted(manifest['files'].items()):
            relative = Path(filename)
            if relative.is_absolute() or '..' in relative.parts:
                raise ValueError('Source-relative manifest path required')
            check(f'manifest/{section}/{filename}', sha(root/relative) != expected)
        result = json.loads((root/'result.json').read_text())
        audit = json.loads((root/'independent_audit.json').read_text())
        verify = json.loads((root/'verification.json').read_text())
        check('qualified/'+section, not (result['complete'] and result['numerical_pass']
                                         and audit['qualified'] and verify['passed']))
        manifests[section] = len(manifest['files'])

    source = Path(cfg['source']['root'])
    inherited = json.loads((source/'registration.json').read_text())
    for key in ['parameters', 'ligand_parameters', 'diffusivity', 'populations']:
        check('unchanged/'+key, cfg[key] != inherited[key])
    reference = Path(cfg['memory_reference']['root'])
    old = json.loads((reference/'registration.json').read_text())
    check('same_memory_reference_kinetics', not (
        cfg['parameters'] == old['parameters'] and
        cfg['ligand_parameters'] == old['ligand_parameters']))
    check('unchanged_common_input', cfg['common_signal'] != old['common_signal'])

    with np.load(source/'initial.npz', allow_pickle=False) as data:
        arrays = {name: data[name].copy() for name in data.files}
    x, F = arrays['x'], arrays['F']
    V, targets = arrays['capacities'], arrays['targets']
    P, D, Q0 = arrays['production'], arrays['degradation'], arrays['initial_total']
    ids, dt = arrays['ids'], arrays['source_dt']
    n, preparations = len(V), cfg['populations']
    if x.shape != (2, preparations, 32, 4) or F.shape != x.shape[:-1] or targets.shape != (2, preparations):
        raise ValueError('All 24 full 32-cell preparations and both source clocks required')
    check('all_preparations', not np.array_equal(ids, np.arange(preparations)))
    check('two_source_clocks', not (dt.shape == (2,) and dt[0] != dt[1]))
    check('protocol_capacities', not np.array_equal(V, cfg['capacities']))
    check('positive_capacities', not (np.isfinite(V).all() and (V > 0).all()))
    check('finite_source', not all(np.isfinite(a).all() for a in arrays.values()))
    p = cfg['parameters']
    B = np.array([(p['vsg1']+p['vsg2'])/p['kdg'],
                  (p['vsn1']+p['vsn2'])/p['kdn'],
                  (p['vsfr1']+p['vsfr2'])/p['kdfr'], 1.])
    check('source_physical_box', max(float(np.maximum(-x/B, 0).max()),
                                    float(np.maximum(x/B-1, 0).max())), cfg['limits']['physical_box'])
    check('nonnegative_ligand', float(np.maximum(-F, 0).max()), cfg['limits']['physical_box'])
    Q = np.einsum('cpn,n->cp', F, V)
    denominator = np.maximum.reduce([np.broadcast_to(abs(Q0), P.shape), abs(P), abs(D)])
    check('inherited_global_ligand_budget', float((abs(Q-Q0[None]-P+D)/denominator).max()),
          cfg['limits']['relative_budget'])
    GN = arrays['donor_GN']/B[:2]
    g, nn = GN[..., 0], GN[..., 1]
    codes = np.where((nn >= .8) & (g <= .1), 0,
                     np.where((g >= .8) & (nn <= .1), 1,
                              np.where((g >= .25) & (nn >= .25), 2, 3)))
    check('source_codes', not np.array_equal(codes, arrays['source_codes']))
    reconstructed, candidates = [], []
    for code in [1, 0]:
        common = (codes[0] == code) & (codes[1] == code)
        candidates.append(common.sum(-1).tolist())
        reconstructed.append([int(np.flatnonzero(row)[0]) if row.any() else -1 for row in common])
    check('same_preselected_targets', not np.array_equal(targets, reconstructed))
    check('all_targets_eligible', int((targets < 0).sum()))

    fractions = np.asarray(cfg['division_fractions'], float)
    check('declared_fractions', not np.array_equal(fractions, [.45, .55]))
    check('fractions_sum', abs(fractions.sum()-1), 1e-15)
    daughterV = (V[:, None]*fractions).ravel()
    repeated = np.repeat(x, 2, axis=2)
    daughterx = repeated.copy()
    daughterx[..., :3] *= np.tile(.5/fractions, n)[None, None, :, None]
    daughterF = np.repeat(F, 2, axis=2)
    mom_amount = x[..., :3]*V[None, None, :, None]
    daughter_amount = (daughterx[..., :3]*daughterV[None, None, :, None]).reshape(2, preparations, n, 2, 3)
    check('division_GNR_amount_conservation', float(abs(daughter_amount.sum(-2)-mom_amount).max()), 2e-15)
    check('division_equal_GNR_amounts', float(abs(daughter_amount[..., 0, :]-daughter_amount[..., 1, :]).max()), 2e-15)
    check('division_E_copy', not np.array_equal(daughterx[..., 3], np.repeat(x[..., 3], 2, axis=2)))
    check('division_F_copy', not np.array_equal(daughterF, np.repeat(F, 2, axis=2)))
    check('division_F_amount_conservation', float(abs(np.einsum('cpn,n->cp', daughterF, daughterV)-Q).max()), 2e-15)
    check('division_total_capacity', abs(daughterV.sum()-V.sum()), 1e-14)
    check('division_no_clipping', not np.array_equal(daughterx[..., :3],
          np.repeat(x[..., :3], 2, axis=2)*np.tile(.5/fractions, n)[None, None, :, None]))

    geometries = {}
    for label, widths in [('32', V), ('64', daughterV)]:
        geometry = ring(widths, cfg['diffusivity'])
        L, K = geometry['laplacian'], geometry['K']
        check('ring/'+label+'/row_sum', float(abs(L.sum(1)).max()), 1e-14)
        check('ring/'+label+'/weighted_column_sum', float(abs(widths@L).max()), 1e-14)
        check('ring/'+label+'/K_symmetry', float(abs(K-K.T).max()), 1e-14)
        check('ring/'+label+'/positive_edges', not (geometry['edge_conductances'] > 0).all())
        # Deterministic manufactured concentration checks the paired-face form.
        manufactured = 1+.2*np.sin(np.arange(len(widths))*.37)
        face = geometry['edge_conductances']*(np.roll(manufactured, -1)-manufactured)
        flow = (face-np.roll(face, 1))/widths
        check('ring/'+label+'/paired_face_match', float(abs(flow-L@manufactured).max()), 1e-14)
        check('ring/'+label+'/manufactured_exchange_budget', abs(widths@flow), 1e-14)
        geometries[label] = {key: value.tolist() for key, value in geometry.items()}

    S0 = cfg['common_signal']
    # Exact local monotonicity, not a prediction of fold crossing or fate switch.
    selected = np.stack([x[:, np.arange(preparations), target] for target in targets], axis=1)
    receptor_activation = lambda signal: p['va']*selected[..., 2]*signal/(p['Kd']+signal)
    erk_flux = lambda signal: receptor_activation(signal)*(1-selected[..., 3])/(p['Ka']+1-selected[..., 3])
    gains = np.array([.95, 1.05])
    deltaE = erk_flux(S0*gains[None, :, None])-erk_flux(S0)
    check('adverse_G_receptor_pulse_lowers_ERK_activation', float(np.maximum(deltaE[:, 0], 0).max()))
    check('adverse_N_receptor_pulse_raises_ERK_activation', float(np.maximum(-deltaE[:, 1], 0).max()))
    check('nonzero_adverse_ERK_effect', not (np.all(deltaE[:, 0] < 0) and np.all(deltaE[:, 1] > 0)))
    reference_result = json.loads((reference/'result.json').read_text())
    common_rows = [r for r in reference_result['robust_rows']
                   if r['context'] == 'common' and r['solver'] == old['primary_solver']]
    check('qualified_prior_common_memory_reference', not (
        len(common_rows) == 1 and common_rows[0]['memory_both_count'] == preparations))
    mech = json.loads((reference/'mechanistic_review.json').read_text())
    check('qualified_4D_mechanistic_reference', not mech['qualified'])
    for name, expected in mech['input_hashes'].items():
        check('mechanistic_reference_input/'+name, sha(reference/name) != expected)
    out = reference_result['readouts']
    cv = out['context_variants']
    native = [i for i, item in enumerate(cv)
              if item['context'] == 'common' and item['variant'] == 'native']
    if len(native) != 1:
        raise ValueError('One common/native reference required')
    mi = list(old['solvers']).index(old['primary_solver'])
    roots = np.asarray(out['root_state'])[:, mi, native[0], ..., :4]
    qualified = np.asarray(out['root_qualified'])[:, mi, native[0]]
    check('all_common_reference_roots_qualified', not qualified.all())
    spectra = np.empty((2, preparations, 2, 4, 2))
    residual, eigenvalue = 0., -np.inf
    spectrum_error = 0.
    for ci in range(2):
        for pi in range(preparations):
            for profile in range(2):
                root = roots[ci, pi, profile]
                residual = max(residual, float(abs(cell_rhs(p, root, S0)/B).max()))
                step = 1e-6*B
                J = np.column_stack([(cell_rhs(p, root+np.eye(4)[i]*step[i], S0)
                                      -cell_rhs(p, root-np.eye(4)[i]*step[i], S0))/(2*step[i])
                                     for i in range(4)])
                eig = np.linalg.eigvals(J)
                maxreal = float(eig.real.max())
                eigenvalue = max(eigenvalue, maxreal)
                spectra[ci, pi, profile] = np.c_[eig.real, eig.imag]
                recorded = np.asarray(mech['per_source'][ci]['common_native_profiles'][profile]
                                      ['intracellular4D_eigenvalues_by_preparation'][pi])
                spectrum_error = max(spectrum_error, abs(maxreal-float(recorded[:, 0].max())))
    check('common_reference_4D_residual', residual, 1e-9)
    check('common_reference_4D_stable', eigenvalue, -1e-6)
    check('common_reference_4D_spectrum_reconstructed', spectrum_error, 1e-6)

    return dict(version='division-memory-source-precheck-v1',
                passed=all(c['passed'] for c in checks), checks=checks,
                manifest_file_counts=manifests, preparations=ids.tolist(),
                source_clocks=dt.tolist(), profiles=['G', 'N'],
                targets=targets.tolist(), candidate_counts=candidates,
                coordinate_bounds=B.tolist(), selected_source_GNRE=selected.tolist(),
                preserved_full_source_shape=list(x.shape), inherited_ligand_amount_origin=Q0.tolist(),
                inherited_production=P.tolist(), inherited_degradation=D.tolist(),
                full_F_is_preserved_without_wash=True,
                division_fractions=fractions.tolist(),
                division_concentration_factors=(.5/fractions).tolist(),
                division_proof='Equal parent G/N/R amounts split into .45/.55 daughter capacities; each receives half the parental amount. Concentrations multiply by 1.111.../0.909...; E activity and extracellular F concentration copy. No clipping, new production or wash occurs at division. GN quadratures copy ancestral concentration-time histories; family gene flux counters rebase in BOTH division and no-division arms at 50; global ligand origins/P/D continue.',
                source_only_event_demonstration='The algebra uses t0 source arrays only. It is not the unknown state at t=50 and no scientific ODE is run.',
                geometry=geometries,
                adverse_pulse_common_initial_ERK_flux_change=deltaE.tolist(),
                adverse_pulse_interpretation='Lowering receptor input lowers ERK activation in G-origin families; raising it raises ERK activation in N-origin families. G production increases with E and N production decreases with E. This is a local opposing direction only; no asymptotic fold, switching or strong reprogramming is claimed.',
                pre_outcome_expectation='The qualified reference supports conditional memory under common S0; division introduces a declared concentration disturbance. Local full ligand dynamics may remove G retention. Neither result is guaranteed, and common-input daughter retention cannot establish signal-independent biological autonomy.',
                certified_common_reference_GNRE=roots.tolist(),
                independently_reconstructed_common_4D_spectra=spectra.tolist(),
                scope='Only pinned source results and deterministic algebra. No new trajectories, roots, outcome-selected doses or kinetics.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protocol', default='docs/division_memory_protocol.json')
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    protocol = Path(args.protocol)
    receipt = report(json.loads(protocol.read_text()))
    receipt['input_hashes'] = {str(protocol): sha(protocol),
        str(Path(__file__).resolve().relative_to(Path.cwd().resolve())): sha(__file__)}
    with Path(args.output).open('x') as stream:
        stream.write(json.dumps(receipt, indent=2, allow_nan=False)+'\n')
    print(json.dumps({key: receipt[key] for key in
                     ['passed', 'manifest_file_counts', 'source_clocks', 'targets']}))
    raise SystemExit(0 if receipt['passed'] else 1)


if __name__ == '__main__':
    main()
