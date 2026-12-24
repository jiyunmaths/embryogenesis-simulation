"""Descriptive saved-array summaries; no new gates, selection or integration."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def describe(root):
    root = Path(root)
    result = json.loads((root / 'result.json').read_text())
    cfg = json.loads((root / 'registration.json').read_text())
    data = dict(np.load(root / 'arrays.npz', allow_pickle=False))
    p = cfg['parameters']
    scales = np.array([(p['vsg1']+p['vsg2'])/p['kdg'],
                       (p['vsn1']+p['vsn2'])/p['kdn'],
                       (p['vsfr1']+p['vsfr2'])/p['kdfr'], 1.])
    cores = result['readouts']
    u = np.asarray(cores['undivided']['retained_capacity'])
    d = np.asarray(cores['divided']['retained_capacity'])
    paired = [dict(both=int((u[i]&d[i]).sum()),
                   divided_only=int((~u[i]&d[i]).sum()),
                   undivided_only=int((u[i]&~d[i]).sum()),
                   neither=int((~u[i]&~d[i]).sum())) for i in range(2)]
    siblings = np.asarray(cores['divided']['codes']).reshape(2, 3, 24, 16, 2)
    different = siblings[..., 0] != siblings[..., 1]
    strict_opposites = ((siblings[..., 0] == 0)&(siblings[..., 1] == 1)) | ((siblings[..., 0] == 1)&(siblings[..., 1] == 0))
    projections = {}
    final = {}
    for arm in cfg['arms']:
        time = data[arm+'_class_cell_time'][:, None, :, None]
        noise_time = data[arm+'_class_noise_cell_time'][:, None, :, None]
        cellsteps = data[arm+'_class_cell_steps'][:, None, :, None]
        noise_steps = data[arm+'_class_noise_cell_steps'][:, None, :, None]
        # Maxima over preparations, retaining numerical step, capacity, species.
        projections[arm] = dict(capacities=data[arm+'_class_capacities'].tolist(),
            post_normalized_rate_max=(data[arm+'_class_correction']/time/scales).max(1).tolist(),
            noise_normalized_rate_max=(data[arm+'_class_noise_correction']/noise_time/scales).max(1).tolist(),
            post_hit_fraction_max=(data[arm+'_class_hits']/cellsteps).max(1).tolist(),
            noise_hit_fraction_max=(data[arm+'_class_noise_hits']/noise_steps).max(1).tolist())
        final[arm] = dict(cell_counts=np.asarray(cores[arm]['counts'])[:, -1].sum(1).tolist(),
                         capacity=np.asarray(cores[arm]['capacity_amounts'])[:, -1].sum(1).tolist(),
                         preparations_with_coexpression=(np.asarray(cores[arm]['capacity_fractions'])[:, -1, :, 2]>0).sum(-1).tolist())
    return dict(paired_retention=paired, final=final,
                descriptive_mixed_band_families=different.sum((-1, -2)).tolist(),
                descriptive_strict_opposite_families=strict_opposites.sum((-1, -2)).tolist(),
                descriptive_projection_classes=projections,
                result_sha256=hashlib.sha256((root/'result.json').read_bytes()).hexdigest(),
                scope='Post-outcome descriptions only, not new gates. Twenty-four reused preparations; sister differences do not establish autonomous inheritance.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root')
    parser.add_argument('--output')
    args = parser.parse_args()
    report = describe(args.root)
    text = json.dumps(report, indent=2, allow_nan=False)+'\n'
    if args.output:
        with Path(args.output).open('x') as destination:
            destination.write(text)
    print(text, end='')
