"""Replay one normal-dose ligand history under two spatial source allocations."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from benchmarks import trophectoderm_matched_secretion as matched


layer = matched.layer
SEEDS = (1311, 1313)
MODES = ('native', 'replay', 'icm_biased')
FINE_DT = matched.DT / 2


class NormalSourceCavity(matched.MatchedCavity):
    def __init__(self, params, chassis, mode, source=None):
        super().__init__(params, chassis, mode, source)
        self.fgf = False  # Record normal endogenous output in the native arm.

    def integrate(self, net, y0, t, dt, sample_step, clock):
        result = super().integrate(net, y0, t, dt, sample_step, clock)
        if self.mode == 'native':
            self.budget[-1]['role_weights'] = self.secretion_factor(self.grn_addresses).tolist()
        return result

    def replay_emission(self, emission, record):
        if self.mode != 'icm_biased':
            return super().replay_emission(emission, record)
        weights = np.asarray(record['role_weights'])
        weighted = emission * weights
        total = weighted.sum()
        return weighted * (emission.sum() / total) if total > 0 else emission


def simulate(seed, mode, device, source, dt=matched.DT):
    chassis = layer.CHASSIS['rad']
    params = layer.rm.params(seed, dt=dt, gradient_device=device, **layer.CLOCKS[chassis['clock']])
    model = NormalSourceCavity(params, chassis, mode, source)
    result = model.run()
    data = layer.summarize(dict(seed=seed, arm=f'rad_{mode}', clock=chassis['clock']), result, model, None, device)
    data.update(position=model.position, budget=model.budget,
                max_ligand_error=result['max_ligand_error'], sensed=model.raw_trace)
    return data


def clean(run):
    return layer.oc.finished(run) and layer.oc.clean(run) and run['layer_aligned']


def budget_matches(run):
    return all(row['error'] <= 1e-8 + 1e-5 * row['target'] for row in run['budget'])


def sham_matches(native, replay, dt=matched.DT):
    if not all(map(clean, (native, replay))) or not budget_matches(replay):
        return False
    for t in (layer.T64, matched.END):
        a, b = (layer.at(run, t) for run in (native, replay))
        if a['addresses'] != b['addresses'] or a['labels'] != b['labels']:
            return False
        if not np.array_equal(layer.classes(a['u'], a['v']) == -1, layer.classes(b['u'], b['v']) == -1):
            return False
    centers = [next((r['center'] for r in run['position'] if r['t'] == matched.END), None)
               for run in (native, replay)]
    opened = [run['opened'] for run in (native, replay)]
    return (all(c is not None for c in centers) and all(opened)
            and abs(opened[0][0] - opened[1][0]) <= dt
            and np.linalg.norm(np.subtract(*centers)) <= .01)


def task(seed, device, out, dt=matched.DT):
    import torch
    torch.set_num_threads(1)
    runs = []
    for mode in MODES:
        print(f'{seed} {mode} started', flush=True)
        data = simulate(seed, mode, device, source=runs[0]['budget'] if runs else None, dt=dt)
        (out / f'{seed}-{mode}.json').write_text(json.dumps(data, allow_nan=False))
        print(f'{seed} {mode} complete', flush=True)
        runs.append(data)
        if mode == 'replay' and not sham_matches(*runs, dt=dt):
            raise ValueError('Normal-dose source-preserving replay failed the sham gate')
    summary = matched.score_pair(*runs, matched.END)
    summary['budget_pass'] = all(budget_matches(run) for run in runs[1:])
    return summary


def run(out, device, dt=matched.DT):
    out.mkdir(parents=True, exist_ok=False)
    protocol = 'trophectoderm_normal_source_replay_protocol.md' if dt == matched.DT else 'trophectoderm_normal_source_replay_refinement_protocol.md'
    files = [Path(__file__), Path(matched.__file__), Path(layer.__file__), Path(layer.od.__file__),
             Path(layer.ref.__file__), layer.ROOT / 'embryo/pocket_body.py', layer.ROOT / 'embryo/live_cavity.py',
             layer.ROOT / 'docs' / protocol]
    (out / 'registration.json').write_text(json.dumps(dict(
        seeds=SEEDS, device=device, dt=dt, end=matched.END, nodes=matched.NODES, modes=MODES,
        pins={str(p): sha256(p.read_bytes()).hexdigest() for p in files}), indent=2))
    results, errors = {}, {}
    with ProcessPoolExecutor(len(SEEDS)) as pool:
        jobs = {pool.submit(task, seed, device, out, dt): seed for seed in SEEDS}
        for job in as_completed(jobs):
            seed = jobs[job]
            try:
                results[seed] = job.result()
            except Exception as error:
                errors[seed] = repr(error)
            print(f'{seed} pair {errors.get(seed, "scored")}', flush=True)
    (out / 'summary.json').write_text(json.dumps(dict(results=results, errors=errors), indent=2, allow_nan=False))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out', type=Path)
    parser.add_argument('--device', required=True)
    parser.add_argument('--dt', type=float, choices=(matched.DT, FINE_DT), default=matched.DT)
    run(**vars(parser.parse_args()))
