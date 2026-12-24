"""Post-run check of the three flagged paths without block restarts."""
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from benchmarks.stage_response import progenitor_matched_erk_settling as study
from embryo.reporting import write_json


def replay(flag):
    template, s, p, _, arm = flag.split('/')
    group = (template, int(s), int(p))
    with np.load(study.parent.path_for(study.SOURCE, *group, 'BDF')) as old:
        prefix = old[arm]
        keep = old[arm+'_indices']
        gains = old[arm+'_gains']
    out = study.SOURCE.parent/study.STUDY
    panel = json.loads((out/'completed.json').read_text())
    pool = study.parent.model.X.Pool([study.parent.model.make_cell(v) for v in gains], study.parent.model.ligand())
    with np.errstate(invalid='raise', divide='raise', over='raise'):
        times, path = study.parent.model.X.integrate(pool, prefix[0], 0., panel['stop'], 'Radau')
    pieces = [prefix]
    for block in panel['blocks']:
        with np.load(study.filename(out, block['end'], (*group, arm))) as f:
            pieces.append(f['BDF'][1:])
    bdf = np.concatenate(pieces)
    scale = np.r_[np.tile(study.parent.model.make_cell().upper_bounds, len(keep)), 1.]
    labels = study.marker_history(path, len(keep))
    changes = []
    for i, j in zip(*np.nonzero(labels[1:] != labels[:-1])):
        if times[i+1] > study.START:
            changes.append({'first_observed': float(times[i+1]), 'original_cell_index': int(keep[j]),
                            'from': str(labels[i,j]), 'to': str(labels[i+1,j])})
    return {'flag': flag, 'maximum_normalized_discrepancy': float(np.max(np.abs(path[:, :-2]-bdf[:, :-2])/scale)),
            'all_sampled_labels_agree': bool(np.array_equal(labels, study.marker_history(bdf, len(keep)))),
            'changes_after_600': changes}


if __name__ == '__main__':
    flags = sorted({e[0] for e in json.loads((study.PRIOR/'result.json').read_text())['exceptions']})
    with ProcessPoolExecutor(3) as workers:
        result = list(workers.map(replay, flags))
    write_json(Path(__file__).with_name('uninterrupted.json'), result)
