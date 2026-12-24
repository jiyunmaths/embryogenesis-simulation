"""Summarize saved local/shared outcomes without new integrations or gates."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def describe(root):
    root = Path(root)
    result = json.loads((root/'result.json').read_text())
    cfg = json.loads((root/'registration.json').read_text())
    B = np.array([(cfg['parameters']['vsg1']+cfg['parameters']['vsg2'])/cfg['parameters']['kdg'],
                  (cfg['parameters']['vsn1']+cfg['parameters']['vsn2'])/cfg['parameters']['kdn'],
                  (cfg['parameters']['vsfr1']+cfg['parameters']['vsfr2'])/cfg['parameters']['kdfr'], 1.])
    reports = {}
    for context, outputs in result['contexts'].items():
        arms = {}
        for arm, core in outputs['readouts'].items():
            codes = np.asarray(core['codes'])
            families = codes.reshape(2, len(cfg['readout_times']), cfg['populations'], cfg['cells'], -1)
            different = np.any(families != families[..., :1], axis=-1)
            arms[arm] = dict(final_nested_cell_counts=np.asarray(core['counts'])[:, -1].sum(1).tolist(),
                             final_capacity=np.asarray(core['capacity_amounts'])[:, -1].sum(1).tolist(),
                             final_mean_capacity_fractions=np.asarray(core['capacity_fractions'])[:, -1].mean(1).tolist(),
                             preparations_with_final_coexpression=(np.asarray(core['capacity_fractions'])[:, -1, :, 2]>0).sum(-1).tolist(),
                             descriptive_mixed_families=different.sum((-1, -2)).tolist())
        reports[context] = arms
    local = dict(np.load(root/'arrays.npz', allow_pickle=False))
    projection = {}
    for arm in cfg['arms']:
        time = local[arm+'_class_cell_time'][:, None, :, None]
        noise_time = local[arm+'_class_noise_cell_time'][:, None, :, None]
        steps = local[arm+'_class_cell_steps'][:, None, :, None]
        noise_steps = local[arm+'_class_noise_cell_steps'][:, None, :, None]
        projection[arm] = dict(capacities=local[arm+'_class_capacities'].tolist(),
            post_normalized_correction_rate_max=(local[arm+'_class_correction']/time/B).max(1).tolist(),
            noise_normalized_correction_rate_max=(local[arm+'_class_noise_correction']/noise_time/B).max(1).tolist(),
            post_hit_fraction_max=(local[arm+'_class_hits']/steps).max(1).tolist(),
            noise_hit_fraction_max=(local[arm+'_class_noise_hits']/noise_steps).max(1).tolist())
    return dict(contexts=reports, descriptive_local_projection_classes=projection,
                result_sha256=hashlib.sha256((root/'result.json').read_bytes()).hexdigest(),
                scope='Descriptive saved-array summaries only. Same24 reused preparations; no new gates, integrations, histories or identity labels.')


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
