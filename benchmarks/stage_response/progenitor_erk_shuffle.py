"""Redistribute existing ERK gains among cells in adapted preparations."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
from pathlib import Path
import warnings

import numpy as np
from scipy.integrate import odeint, ODEintWarning

from benchmarks.stage_response import progenitor_matched_erk as parent
from embryo.noise_formation import cell_terms, ligand_production
from embryo.reporting import write_json


NAME = 'progenitor-erk-shuffle-v1'
SOURCE = parent.PARENT.parent / parent.NAME
PINS = parent.model.ROOT / 'archive/study-launches/2026-11-22-progenitor-erk-shuffle/registration_pins.json'
FAMILIES = ('all', 'survivors', 'within_marker')
REPEATS = 16
SEED = 2026112207


def operations(labels):
    all_ids = np.arange(len(labels))
    ops = {'sham': all_ids}
    for target in 'GN':
        keep = parent.indices(labels, target)
        if keep is not None:
            ops[target] = keep
    return ops


def assignments(spread, history, labels):
    ids = np.arange(len(labels))
    ops = operations(labels)
    movable = ids
    for keep in ops.values():
        movable = np.intersect1d(movable, keep)
    yield 'native', -1, ids.copy()
    for number, family in enumerate(FAMILIES, 1):
        for draw in range(REPEATS):
            rng = np.random.default_rng([SEED, spread, history, number, draw])
            assignment = ids.copy()
            if family == 'all':
                assignment = rng.permutation(ids)
            elif family == 'survivors':
                assignment[movable] = rng.permutation(movable)
            else:
                for cls in 'NGCO':
                    block = movable[labels[movable] == cls]
                    assignment[block] = rng.permutation(block)
            yield family, draw, assignment


class ArrayPool(parent.model.X.Pool):
    """Same shared-pool dynamics, evaluated over a cell array or sampled time series."""
    def __init__(self, cells, gains, params, ligand):
        super().__init__(cells, ligand)
        self.gains = gains
        self.params = params
        self.units = self.scale()

    def rhs(self, time, state):
        x = state[..., :-3].reshape(*state.shape[:-1], self.n, 4)
        G, N, R, E = np.moveaxis(x, -1, 0)
        F = state[..., -3, None]
        p = self.params
        pg, dg, pn, dn, pr, dr, _ = cell_terms(p, G, N, R, E, F)
        out = np.empty_like(state)
        dx = out[..., :-3].reshape(x.shape)
        dx[..., 0], dx[..., 1], dx[..., 2] = pg-dg, pn-dn, pr-dr
        dx[..., 3] = (self.gains*p['va']*R*F/(F+p['Kd'])*(1-E)/(p['Ka']+1-E)
                      - p['vin']*E/(p['Ki']+E))
        q = ligand_production(self.l, N).sum(axis=-1)
        loss = self.l['kdf']*state[..., -3]
        out[..., -3], out[..., -2], out[..., -1] = q/self.n-loss, q, self.n*loss
        return out


def valid_window(pool, tail):
    phys = tail[:, :-2]
    labels = parent.audit.classify(phys[:, :-1].reshape(len(tail), pool.n, 4))
    rate = float(np.max(np.abs(pool.rhs(0., tail)[:, :-2])/pool.units))
    span = float(np.max(np.ptp(phys, axis=0)/pool.units))
    return rate <= 1e-6 and span <= 1e-6 and np.all(labels == labels[-1])


def solve_preparation(task):
    out, spread, history = task
    dest = out/f's{spread}-h{history}'
    dest.mkdir()
    with np.load(parent.path_for(SOURCE, 'adapted', spread, history, 'BDF')) as f:
        original, native = f['original'], f['gains']
    states = original[:-1].reshape(16, 4)
    labels = parent.audit.classify(states)
    gains = list(assignments(spread, history, labels))
    ops = operations(labels)
    receptors = [parent.model.make_cell(v) for v in native]
    params, ligand = parent.model.params(), parent.model.ligand()
    paths, starts, pools = {}, {}, {}
    for i, (_, _, perm) in enumerate(gains):
        for op, keep in ops.items():
            key = f'a{i}_{op}'
            source = perm[keep]
            pools[key] = ArrayPool([receptors[a] for a in source], native[source], params, ligand)
            starts[key] = np.r_[states[keep].ravel(), original[-1], 0., 0.]
            paths[key] = starts[key]
    np.savez_compressed(dest/'inputs.npz', original=original, gains=native,
                        permutations=np.stack([v for _, _, v in gains]), **ops)
    left, right, consecutive = 0, 2600, 0
    blocks = []
    while consecutive < 2:
        times = np.arange(left, right+1, 5.)
        arrays = {}
        qualified = np.ones(2 if left == 0 else 1, dtype=bool)
        max_budget = max_slack = 0.
        for key, pool in pools.items():
            with warnings.catch_warnings():
                warnings.simplefilter('error', ODEintWarning)
                trace = odeint(pool.rhs, paths[key], times, Dfun=pool.jac, tfirst=True,
                               rtol=1e-11, atol=1e-13, hmax=10., mxstep=20000)
            parent.audit.check(np.array_equal(trace[0], paths[key]) and np.all(np.isfinite(trace)), key)
            n = pool.n
            budget = n*(trace[:, -3]-starts[key][-3])-(trace[:, -2]-trace[:, -1])
            max_budget = max(max_budget, np.max(abs(budget))/max(1., n*abs(starts[key][-3])))
            scaled = trace[:, :-2]/np.maximum(pool.units, starts[key][:-2])
            max_slack = max(max_slack, -scaled.min(), scaled.max()-1.)
            if left == 0:
                qualified[0] &= valid_window(pool, trace[-61:-40])
            qualified[-1] &= valid_window(pool, trace[-21:])
            arrays[key] = trace
            paths[key] = trace[-1].copy()
        parent.audit.check(max_budget <= 1e-9 and max_slack <= 1e-9, 'budget or physical bounds')
        file = dest/f't{right}.npz'
        with file.with_suffix('.part').open('wb') as handle:
            np.savez_compressed(handle, times=times, **arrays)
        file.with_suffix('.part').replace(file)
        for passed in qualified:
            consecutive = consecutive+1 if passed else 0
        blocks.append({'end': right, 'windows': qualified.tolist(), 'budget': float(max_budget),
                       'slack': float(max_slack), 'sha256': parent.audit.digest(file)})
        left, right = right, right+200
    write_json(dest/'done.json', {'blocks': blocks, 'inputs_sha256': parent.audit.digest(dest/'inputs.npz'),
                                  'stop': left, 'trajectories': len(paths)})
    return len(paths)


def run(out, workers):
    for name, digest in json.loads(PINS.read_text())['files'].items():
        parent.audit.check(parent.audit.digest(parent.model.ROOT/name) == digest, 'changed pin: '+name)
    out.mkdir(parents=True, exist_ok=False)
    tasks = [(out, s, p) for s in range(3) for p in range(24)]
    total = 0
    with ProcessPoolExecutor(workers) as pool:
        futures = [pool.submit(solve_preparation, t) for t in tasks]
        for i, f in enumerate(as_completed(futures), 1):
            total += f.result()
            write_json(out/'progress.json', {'preparations': i, 'trajectories': total})
    write_json(out/'done.json', {'preparations': len(tasks), 'trajectories': total,
                                 'registration_sha256': parent.audit.digest(PINS)})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=SOURCE.parent/NAME)
    parser.add_argument('--workers', type=int, default=8)
    args = parser.parse_args()
    run(args.output, args.workers)
