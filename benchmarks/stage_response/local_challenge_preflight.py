"""Pin local challenge targets, source sensitivity and invariant input bounds.

This reads only qualified source data; it never integrates a challenge case.
The scalar branch bounds motivate cue selection but do not prove efficacy.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def report(cfg):
    parent = Path(cfg['parent']['root'])
    for name, pin in cfg['parent']['hashes'].items():
        if sha(parent/name) != pin:
            raise ValueError('Changed qualified source '+name)
    oldcfg = json.loads((parent/'registration.json').read_text())
    oldresult = json.loads((parent/'result.json').read_text())
    oldaudit = json.loads((parent/'independent_audit.json').read_text())
    if not oldresult['numerical_pass'] or not oldaudit['qualified']:
        raise ValueError('Qualified local source required')
    p, l = cfg['parameters'], cfg['ligand_parameters']
    if p != oldcfg['parameters'] or l != oldcfg['ligand_parameters']:
        raise ValueError('Fixed source kinetics required')
    if cfg['source']['timestep_indices'] != [0, 1]:
        raise ValueError('Both source clocks in declared order required')
    B = np.array([(p['vsg1']+p['vsg2'])/p['kdg'],
                  (p['vsn1']+p['vsn2'])/p['kdn'],
                  (p['vsfr1']+p['vsfr2'])/p['kdfr'], 1.])
    with np.load(parent/'arrays.npz', allow_pickle=False) as data:
        if (float(data['post_times'][cfg['source']['sample_index']]) != cfg['source']['time']
                or oldcfg['readout_times'][cfg['source']['readout_index']] != cfg['source']['time']
                or cfg['source']['source_window'] != [cfg['source']['time']-10, cfg['source']['time']]):
            raise ValueError('Raw endpoint and source-window times must match')
        x = data['divided_state'][:, cfg['source']['sample_index']].copy()
        F = data['divided_ligand'][:, cfg['source']['sample_index']].copy()
        GN = data['divided_window_GN'][:, cfg['source']['readout_index']].copy()/B[:2]
        V = data['capacities_divided'].copy()
        ids = data['ids'].copy()
    if x.shape != (2, cfg['populations'], cfg['cells'], 4):
        raise ValueError('Two source clocks and all registered compartments required')
    g, n = GN[..., 0], GN[..., 1]
    codes = np.where((n >= .8) & (g <= .1), 0, np.where((g >= .8) & (n <= .1), 1,
                     np.where((g >= .25) & (n >= .25), 2, 3)))
    targets, candidates = [], []
    for code in [1, 0]:
        common = (codes[0] == code) & (codes[1] == code)
        targets.append([int(np.flatnonzero(row)[0]) if row.any() else -1 for row in common])
        candidates.append(common.sum(1).tolist())
    raw_difference = np.maximum(abs((x[0]-x[1])/B).max((1, 2)),
                                abs((F[0]-F[1])/cfg['initial_ligand']).max(1))
    target_difference = []
    for direction in targets:
        values = []
        for pi, target in enumerate(direction):
            values.append(None if target < 0 else float(max(
                abs((x[0, pi, target]-x[1, pi, target])/B).max(),
                abs(F[0, pi, target]-F[1, pi, target])/cfg['initial_ligand'])))
        target_difference.append(values)
    Nbound = max(B[1], float(x[..., 1].max()))
    qbound = l['basal']+l['vsf']*Nbound**l['z']/(l['Kaf']**l['z']+Nbound**l['z'])
    Fbound = max(float(F.max()), qbound/l['kdf'])
    distances = (V+np.roll(V, -1))/2
    conductances = oldcfg['diffusivity']/distances
    K = np.diag(conductances+np.roll(conductances, 1))
    for i in range(len(V)):
        j = (i+1) % len(V)
        K[i, j] = K[j, i] = -conductances[i]
    delta = -K/V[:, None]
    return dict(version='local-profile-challenge-source-preflight-v1',
                source_clocks=[oldcfg['fine_step'], 2*oldcfg['fine_step']],
                source_time=cfg['source']['time'], source_preparations=ids.tolist(),
                target_order=['low_G_to_N', 'high_N_to_G'], targets=targets,
                common_band_candidate_counts=candidates,
                eligible_preparations=[sum(i >= 0 for i in row) for row in targets],
                source_band_disagreements=np.argwhere(codes[0] != codes[1]).tolist(),
                source_normalized_path_difference_by_preparation=raw_difference.tolist(),
                selected_target_normalized_source_difference=target_difference,
                source_max_normalized_GNRE=(x/B).max((1, 2)).tolist(),
                source_max_F=F.max((1, 2)).tolist(), capacities=V.tolist(),
                edge_conductances=conductances.tolist(), total_capacity=float(V.sum()),
                mass_conservation_residual=float(abs(V@delta).max()),
                stiffness_symmetry_residual=float(abs(K-K.T).max()),
                invariant_N_bound=float(Nbound), invariant_F_bound=float(Fbound),
                low_reception_upper_bound=float(cfg['low_gain']*Fbound),
                high_reception_lower_bound=float(cfg['high_offset']),
                passed=bool((x >= 0).all() and (F >= 0).all()
                            and ((x/B) <= 1+1e-9).all()
                            and abs(V@delta).max() <= 1e-12
                            and (V > 0).all() and abs(V.sum()-16) <= 1e-12),
                scope='Source-only preparation and algebra before new challenge outcomes. Common tags do not imply equal full states. Bounds motivate the fixed cues; observed switching remains an independent scientific readout. Ineligible targets remain in all24 denominators.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protocol', default='docs/local_profile_challenge_protocol.json')
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    protocol = Path(args.protocol)
    cfg = json.loads(protocol.read_text())
    result = report(cfg)
    result['input_hashes'] = {str(protocol): sha(protocol), str(Path(__file__).resolve().relative_to(Path.cwd().resolve())): sha(__file__)}
    with Path(args.output).open('x') as stream:
        stream.write(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(json.dumps({key: result[key] for key in ['passed', 'eligible_preparations', 'invariant_F_bound', 'low_reception_upper_bound', 'high_reception_lower_bound', 'source_band_disagreements']}))
    raise SystemExit(0 if result['passed'] else 1)


if __name__ == '__main__':
    main()
