"""Source-only identity, wash/budget and stationary-obstruction precheck.

No trajectory is integrated and no outcome from the new assay is read.  The
closed-cell proof excludes stationary low-N states at the declared kinetics;
it does not exclude oscillations, other profiles or ligand-retention transients.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def hill(x, k, exponent):
    return np.asarray(x)**exponent / (k**exponent + np.asarray(x)**exponent)


def rates(p, x, signal):
    """Independent physical four-variable RHS, used only on the progenitor."""
    G, N, R, E = np.asarray(x, dtype=float)
    pg = p['vsg1']*hill(E, p['Kag1'], p['r']) + p['vsg2']*hill(G, p['Kag2'], p['s'])
    pn = p['vsn1']*(1-hill(E, p['Kin1'], p['u'])) + p['vsn2']*hill(N, p['Kan'], p['v'])
    pr = p['vsfr2']*hill(G, p['Kafr'], 1) + p['vsfr1']*(1-hill(N, p['Kifr'], 1))
    activation = p['va']*R*signal/(signal+p['Kd'])
    return np.array([pg*(1-hill(N, p['Kig'], p['q']))-p['kdg']*G,
                     pn*(1-hill(G, p['Kin2'], p['w']))-p['kdn']*N,
                     pr-p['kdfr']*R,
                     activation*(1-E)/(p['Ka']+1-E)-p['vin']*E/(p['Ki']+E)])


def report(cfg):
    checks = []
    def check(name, value, limit=0.):
        checks.append(dict(name=name, value=float(value), limit=float(limit),
                           passed=bool(np.isfinite(value) and value <= limit)))

    parent = Path(cfg['source']['root'])
    uniform_parent = Path(cfg['uniform_source']['root'])
    for section, base in [('source', parent), ('uniform_source', uniform_parent)]:
        for filename, expected in cfg[section]['hashes'].items():
            check(f'pin/{section}/{filename}', sha(base/filename) != expected)
    manifest = json.loads((parent/'manifest.json').read_text())
    files = manifest['files']
    for filename, expected in sorted(files.items()):
        relative = Path(filename)
        if relative.is_absolute() or '..' in relative.parts:
            raise ValueError('Manifest filename is not source-relative: '+filename)
        check('parent_manifest/'+filename, sha(parent/relative) != expected)

    old = json.loads((parent/'registration.json').read_text())
    result = json.loads((parent/'result.json').read_text())
    audit = json.loads((parent/'independent_audit.json').read_text())
    verification = json.loads((parent/'verification.json').read_text())
    check('qualified_source', not (result['complete'] and result['numerical_pass']
                                    and audit['qualified'] and verification['passed']))
    p, l = cfg['parameters'], cfg['ligand_parameters']
    check('unchanged_intracellular_parameters', p != old['parameters'])
    check('unchanged_ligand_parameters', l != old['ligand_parameters'])
    B = np.array([(p['vsg1']+p['vsg2'])/p['kdg'],
                  (p['vsn1']+p['vsn2'])/p['kdn'],
                  (p['vsfr1']+p['vsfr2'])/p['kdfr'], 1.])
    with np.load(parent/'initial.npz', allow_pickle=False) as data:
        x, F, GN = (data[key].copy() for key in ['x', 'F', 'donor_GN'])
        targets, dt, ids, capacities = (data[key].copy() for key in
                                       ['targets', 'source_dt', 'ids', 'capacities'])
        source_codes = data['source_codes'].copy()
    with np.load(uniform_parent/'initial.npz', allow_pickle=False) as data:
        originals = data['x'].copy()
        original_F = data['F'].copy()
        original_ids = data['ids'].copy()
    populations = cfg['populations']
    if (x.shape != (2, populations, len(capacities), 4)
            or targets.shape != (2, populations) or originals.shape != (populations, 16, 4)):
        raise ValueError('Both source clocks and all declared source preparations required')
    S0 = cfg['common_signal']
    uniform = np.asarray(cfg['uniform_state'])
    check('all_original_progenitors_bitwise_identical', not np.array_equal(
        originals, np.broadcast_to(originals[0, 0], originals.shape)))
    check('original_progenitor_matches_protocol_bitwise', not np.array_equal(originals[0, 0], uniform))
    check('all_original_ligand_equals_common_signal', not np.array_equal(
        original_F, np.full_like(original_F, S0)))
    check('original_ids', not np.array_equal(ids, original_ids))
    check('all24_ids', not np.array_equal(ids, np.arange(populations)))
    check('two_distinct_source_clocks', not (len(dt) == 2 and dt[0] != dt[1]))
    check('positive_capacities', float(np.max(np.maximum(-capacities, 0))))
    if not (capacities > 0).all():
        raise ValueError('Strictly positive compartment capacities are required')
    check('source_GNRE_physical_box', max(float(np.maximum(-x, 0).max()),
                                           float(np.maximum(x/B-1, 0).max())), cfg['limits']['physical_box'])
    normalized = GN/B[:2]
    g, n = normalized[..., 0], normalized[..., 1]
    codes = np.where((n >= .8) & (g <= .1), 0,
                     np.where((g >= .8) & (n <= .1), 1,
                              np.where((g >= .25) & (n >= .25), 2, 3)))
    check('source_window_codes_reconstructed', not np.array_equal(codes, source_codes))
    candidates, reconstructed = [], []
    for code in [1, 0]:
        common = (codes[0] == code) & (codes[1] == code)
        candidates.append(common.sum(-1).tolist())
        reconstructed.append([int(np.flatnonzero(row)[0]) if row.any() else -1 for row in common])
    check('unchanged_lowest_common_targets', not np.array_equal(targets, reconstructed))
    check('all_registered_targets_eligible', int((targets < 0).sum()))
    selected = np.stack([x[:, np.arange(populations), target] for target in targets], axis=1)
    sourceF = np.stack([F[:, np.arange(populations), target] for target in targets], axis=1)
    V = capacities[targets]
    wash = V[None]*(S0-sourceF)
    Q0 = V*S0
    initial = dict(native=selected.copy(), mix10=.9*selected+.1*uniform,
                   RE_reset=np.concatenate((selected[..., :2],
                       np.broadcast_to(uniform[2:], selected[..., 2:].shape)), axis=-1),
                   pulse=selected.copy())
    for variant, values in initial.items():
        check(f'initial_box/{variant}', max(float(np.maximum(-values, 0).max()),
                                             float(np.maximum(values/B-1, 0).max())), cfg['limits']['physical_box'])
    check('native_pulse_exact_initial_prefix', not np.array_equal(initial['native'], initial['pulse']))
    check('RE_reset_keeps_GN_exact', not np.array_equal(initial['RE_reset'][..., :2], selected[..., :2]))
    check('wash_amount_balance', float(abs(V[None]*sourceF+wash-Q0[None]).max()), 1e-15)
    check('isolated_budget_origin', float(abs(Q0-V*S0).max()))
    q = lambda N: l['basal']+l['vsf']*hill(N, l['Kaf'], l['z'])
    uniform_rhs = np.r_[rates(p, uniform, S0), q(uniform[1])-l['kdf']*S0]
    scale5 = np.r_[B, max(S0, float(q(B[1])/l['kdf']))]
    check('original_uniform_endogenous_root_residual', float(abs(uniform_rhs/scale5).max()),
          cfg['limits']['root_residual'])

    # A stationary closed cell has F=q(N)/kF. Bound it over strict low N.
    Ncut = .1*B[1]
    Fbound = float(q(Ncut)/l['kdf'])
    a = float(p['va']*B[2]*Fbound/(Fbound+p['Kd']))
    denominator = p['vin']*(p['Ka']+1)-a
    if denominator <= 0:
        raise ValueError('Stationary ERK bound is not informative at these coefficients')
    Ebound = p['Ki']*a/denominator
    maxGproduction = p['vsg1']*hill(Ebound, p['Kag1'], p['r'])+p['vsg2']
    minGdegradation = p['kdg']*.8*B[0]
    minNproduction = p['vsn1']*(1-hill(Ebound, p['Kin1'], p['u']))*(1-hill(B[0], p['Kin2'], p['w']))
    maxNdegradation = p['kdn']*Ncut
    check('closed_stationary_strictG_obstruction', not (maxGproduction < minGdegradation))
    check('closed_stationary_lowN_obstruction', not (minNproduction > maxNdegradation))
    ablatedGproduction = float(p['vsg1'])
    check('no_auto_strictG_band_obstruction', not (ablatedGproduction < minGdegradation))
    ablatedNproduction = float(p['vsn1'])
    minNstrictDegradation = p['kdn']*.8*B[1]
    check('no_auto_strictN_band_obstruction', not (ablatedNproduction < minNstrictDegradation))
    proof = dict(assumptions='Physical stationary single-cell GNRE+F; S=F; no neighbors or external ligand source; unchanged reference coefficients.',
                 low_N_upper=float(Ncut), stationary_F_upper=Fbound,
                 receptor_activation_upper=a, stationary_ERK_upper=float(Ebound),
                 strictG_production_upper=float(maxGproduction), strictG_degradation_lower=float(minGdegradation),
                 lowN_production_lower=float(minNproduction), lowN_degradation_upper=float(maxNdegradation),
                 lowN_rhs_lower=float(minNproduction-maxNdegradation),
                 conclusion='No physical isolated stationary state can satisfy N/B_N <= 0.1. Hence no strict-G isolated stationary identity exists at these kinetics.',
                 limitation='Does not exclude nonstationary attractors, intermediate states or initial inherited-ligand transients; no absence claim comes from root-search coverage.')
    ablation = dict(G_production_upper=ablatedGproduction,
                    strictG_degradation_lower=float(minGdegradation),
                    no_auto_G_equilibrium_upper=float(ablatedGproduction/p['kdg']),
                    strictG_threshold=float(.8*B[0]),
                    N_production_upper=ablatedNproduction,
                    strictN_degradation_lower=float(minNstrictDegradation),
                    no_auto_N_equilibrium_upper=float(ablatedNproduction/p['kdn']),
                    strictN_threshold=float(.8*B[1]),
                    interpretation='Deleting direct G/N autoactivation caps their production below the original strict dominant-marker thresholds. Loss of either original band alone cannot demonstrate memory loss; require continuous G/N-origin convergence to the same independently verified stable root.')
    return dict(version='intrinsic-memory-source-precheck-v1', passed=all(c['passed'] for c in checks),
                checks=checks, source_manifest_file_count=len(files), source_clocks=dt.tolist(),
                preparations=ids.tolist(), profile_order=['G', 'N'], coordinate_bounds=B.tolist(),
                targets=targets.tolist(), common_band_candidate_counts=candidates,
                eligible_preparations=[int((row >= 0).sum()) for row in targets],
                selected_state_axis_order=['source_clock', 'profile', 'preparation', 'GNRE'],
                selected_source_GNRE=selected.tolist(), selected_source_F=sourceF.tolist(),
                selected_capacity_profile_preparation=V.tolist(), source_wash_amount=wash.tolist(),
                new_ligand_amount_origin=Q0.tolist(),
                new_flux_and_observation_counters='All new cell-only production, degradation and observation counters start at zero. Old population counters are provenance only.',
                initialized_GNRE={key: value.tolist() for key, value in initial.items()},
                original_progenitor=uniform.tolist(), common_signal=S0,
                original_uniform_normalized_rhs= (uniform_rhs/scale5).tolist(),
                stationary_obstruction=proof,
                no_auto_band_confound=ablation,
                scope='Source-only data and algebra. No new assay trajectories, new roots, doses, kinetics or outcome-dependent choices are used.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protocol', default='docs/intrinsic_memory_protocol.json')
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    protocol = Path(args.protocol)
    cfg = json.loads(protocol.read_text())
    receipt = report(cfg)
    receipt['input_hashes'] = {str(protocol): sha(protocol),
        str(Path(__file__).resolve().relative_to(Path.cwd().resolve())): sha(__file__)}
    with Path(args.output).open('x') as stream:
        stream.write(json.dumps(receipt, indent=2, allow_nan=False)+'\n')
    print(json.dumps({key: receipt[key] for key in ['passed', 'source_manifest_file_count',
                      'eligible_preparations', 'stationary_obstruction']}))
    raise SystemExit(0 if receipt['passed'] else 1)


if __name__ == '__main__':
    main()
