"""Paired ERK gain interventions on fixed progenitor-repair-v1 starting states."""
import argparse
import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from benchmarks.stage_response import progenitor_repair as model
from benchmarks.stage_response import progenitor_repair_scoring as audit
from embryo.reporting import write_json


NAME = 'progenitor-matched-erk-v1'
PARENT = model.PARENT.parent / 'progenitor-repair-v1'
PINS = model.ROOT / 'archive/study-launches/2026-11-22-progenitor-matched-erk/registration_pins.json'
TEMPLATES = {'original': 'identical', 'adapted': 'hetero'}
GAINS = ('variable', 'unit', 'mean')


def indices(labels, target):
    members = np.flatnonzero(labels == target)
    if len(members) < 2:
        return None
    return np.delete(np.arange(len(labels)), members[:2])


def specifications(labels, gain):
    """Key, original cell indices and assigned gains, including intact shams."""
    all_cells = np.arange(len(labels))
    yield 'variable_sham', all_cells, gain
    yield 'unit_sham', all_cells, np.ones_like(gain)
    for label in 'GN':
        keep = indices(labels, label)
        if keep is None:
            continue
        mean = float(np.mean(gain[keep]))
        yield f'variable_{label}', keep, gain[keep]
        yield f'unit_{label}', keep, np.ones(len(keep))
        yield f'mean_{label}', keep, np.full(len(keep), mean)
        yield f'mean_sham_{label}', all_cells, np.full(len(all_cells), mean)


def sham_key(arm, target):
    return f'mean_sham_{target}' if arm == 'mean' else arm+'_sham'


def parent_rows():
    return {tuple(r['task'][1:6]): r for r in json.loads((PARENT/'rows.json').read_text())
            if r['task'][-1] == 'BDF' and not r.get('skipped')}


def parent_case(rows, template, spread, pop, op='sham'):
    row = rows[TEMPLATES[template], spread, pop, op, 0 if op == 'sham' else 2]
    path = PARENT/'cases'/('-'.join(map(str, row['task']))+'.npz')
    audit.check(audit.digest(path) == row['sha'], f'parent checksum: {path}')
    return path


def groups():
    for template in TEMPLATES:
        for spread in range(model.SPREADS):
            for pop in range(model.POPS_PER_SPREAD):
                yield template, spread, pop


def methods(pop):
    return ('BDF', 'Radau') if pop in model.RADAU_POP_IDS else ('BDF',)


def path_for(out, template, spread, pop, method):
    return out / f'{template}-{spread}-{pop}-{method}.npz'


def solve(task):
    out, template, spread, pop, method, original, gains = task
    x = original[:-1].reshape(16, 4)
    labels = model.bands(x[:, 0], x[:, 1])
    record = {'original': original, 'gains': gains}
    for name, keep, assigned in specifications(labels, gains):
        cells = [model.make_cell(value) for value in assigned]
        pool = model.X.Pool(cells, model.ligand())
        y0 = np.r_[x[keep].ravel(), original[-1], 0., 0.]
        times, trajectory = model.X.integrate(pool, y0, 0., model.FOLLOW, method)
        record['times'] = times
        record[name] = trajectory
        record[name+'_indices'] = keep
        record[name+'_gains'] = assigned
    path = path_for(out, template, spread, pop, method)
    with path.with_suffix('.part').open('wb') as stream:
        np.savez_compressed(stream, **record)
    os.replace(path.with_suffix('.part'), path)
    return len([k for k in record if k.endswith('_indices')])


def run(out, workers):
    pins = json.loads(PINS.read_text())
    for name, expected in pins['files'].items():
        audit.check(audit.digest(model.ROOT/name) == expected, f'changed registration pin: {name}')
    audit.check(json.loads((PARENT/'result.json').read_text())['qualified'], 'unqualified parent')
    rows = parent_rows()
    tasks = []
    for template, spread, pop in groups():
        gains = model.gains(spread, pop)
        with np.load(parent_case(rows, template, spread, pop)) as f:
            original = f['y_op'][:65]
            expected = gains if template == 'adapted' else np.ones(16)
            audit.check(np.array_equal(f['gains'], expected), 'inconsistent parent ERK gains')
        tasks.extend((out, template, spread, pop, m, original, gains) for m in methods(pop))
    out.mkdir(parents=True, exist_ok=False)
    write_json(out/'registration.json', pins)
    with ProcessPoolExecutor(workers) as workers_pool:
        counts = list(workers_pool.map(solve, tasks))
    write_json(out/'completed.json', {'groups': len(tasks), 'trajectories': sum(counts),
                                      'workers': workers, 'pin_sha256': audit.digest(PINS)})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=model.PARENT.parent/NAME)
    parser.add_argument('--workers', type=int, default=8)
    args = parser.parse_args()
    run(args.output, args.workers)
