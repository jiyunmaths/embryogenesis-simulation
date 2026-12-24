"""Descriptive saved-array summaries; no integrations or new decision gates."""
from pathlib import Path
import argparse
import hashlib
import json

import numpy as np


def describe(root):
    root = Path(root)
    cfg = json.loads((root/'registration.json').read_text())
    result = json.loads((root/'result.json').read_text())
    data = dict(np.load(root/'arrays.npz', allow_pickle=False))
    baseline = dict(np.load(Path(cfg['source']['root'])/'arrays.npz', allow_pickle=False))
    p = cfg['parameters']
    B = np.array([(p['vsg1']+p['vsg2'])/p['kdg'],
                  (p['vsn1']+p['vsn2'])/p['kdn'],
                  (p['vsfr1']+p['vsfr2'])/p['kdfr'], 1.])
    summaries = {}
    for arm, readout in result['readouts'].items():
        codes = np.asarray(readout['codes'])
        families = codes.reshape(2, len(cfg['readout_times']), cfg['populations'], cfg['cells'], 2)
        mixed = families[..., 0] != families[..., 1]
        strict_opposing = ((families[..., 0] == 0) & (families[..., 1] == 1)
                           | (families[..., 0] == 1) & (families[..., 1] == 0))
        summaries[arm] = dict(
            final_nested_cell_counts=np.asarray(readout['counts'])[:, -1].sum(1).tolist(),
            final_mean_capacity_fractions=np.asarray(readout['capacity_fractions'])[:, -1].mean(1).tolist(),
            preparations_with_final_coexpression=(np.asarray(readout['capacity_fractions'])[:, -1, :, 2] > 0).sum(-1).tolist(),
            mixed_families_by_observation=mixed.sum((-1, -2)).tolist(),
            strict_opposing_sisters_by_observation=strict_opposing.sum((-1, -2)).tolist(),
        )
    mismatches = []
    for entry in result['mismatches']['cell_bands']:
        arm = entry['arm']
        windows = (baseline['divided_window_GN'] if arm == 'geo_capacity'
                   else data['window_GN'][:, :, cfg['new_arms'].index(arm)])
        ti = cfg['readout_times'].index(entry['time'])
        pi = int(np.flatnonzero(data['ids'] == entry['population_id'])[0])
        values = windows[:, ti, pi, entry['cell']]/B[:2]
        mismatches.append(dict(entry, normalized_GN_by_step=values.tolist()))
    projection = {}
    for ai, arm in enumerate(cfg['new_arms']):
        noise_time = data['class_noise_cell_time'][:, None, :, None]
        noise_steps = data['class_noise_cell_steps'][:, None, :, None]
        projection[arm] = dict(
            max_noise_class_hit_fraction=float((data['class_noise_hits'][:, ai]/noise_steps).max()),
            max_noise_class_normalized_correction_rate=float((data['class_noise_correction'][:, ai]/noise_time/B).max()),
        )
    return dict(arms=summaries, cell_band_mismatch_profiles=mismatches,
                descriptive_noise_class_projection=projection,
                result_sha256=hashlib.sha256((root/'result.json').read_bytes()).hexdigest(),
                scope='Saved-data description only; no new thresholds, integrations or independent histories. Same24 reused preparations; cells/families nested.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root')
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    value = describe(args.root)
    with Path(args.output).open('x') as stream:
        stream.write(json.dumps(value, indent=2, allow_nan=False)+'\n')
    print(json.dumps(value, indent=2))
