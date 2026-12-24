"""Compare FGF4 source placement at matched secretion on the radial TE/ICM chassis."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
from itertools import groupby, pairwise
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator

from benchmarks import trophectoderm_layer as layer


DT, END = layer.DT, layer.END
NODES = 33
EPS = 1e-9
MODES = ('native', 'replay', 'distributed')


def exposure_events(steps):
    """Score sustained moves and new class changes from saved TE/ICM step records."""
    histories = {}
    for k, row in enumerate(steps):
        for address, inside, cls in zip(row['addresses'], row['inner'], row['cls'], strict=True):
            histories.setdefault(address, []).append((k, row['t'], inside == '1', cls))
    events = []
    for address, history in histories.items():
        runs = [list(run) for _, run in groupby(history, key=lambda x: x[2])]
        for before, after in pairwise(runs):
            k, time, inward, _ = after[0]
            if (time <= layer.T_C or k != before[-1][0] + 1
                    or time - before[0][1] < layer.HOLD - EPS
                    or after[-1][1] - time < layer.HOLD - EPS):
                continue
            want = 'I' if inward else 'T'
            original = before[-1][3]
            match = None if original == want else next(
                (round(t - time, 8) for _, t, _, cls in after
                 if cls == want and t <= time + layer.WINDOW + EPS), None)
            if original == want:
                outcome = 'already_matched'
            elif match is not None:
                outcome = 'resolved' if original == 'U' else 'switched'
            elif after[-1][1] >= time + layer.WINDOW - EPS or after is not runs[-1]:
                outcome = 'no_switch'
            else:
                outcome = 'censored'
            events.append(dict(address=address, t=time, inward=inward, start=original,
                               outcome=outcome, match=match))
    return sorted(events, key=lambda event: (event['t'], event['address']))


class MatchedCavity(layer.LayerCavity):
    def __init__(self, params, chassis, mode, source=None):
        super().__init__(params, **{k: chassis[k] for k in ('beta', 'inherit', 'k')}, fgf=True)
        self.mode, self.source = mode, source
        self.budget = []
        self.position = []

    def run(self):
        # Use the existing mechanics, ligand routing, memory update, and conservation ledger.
        with patch.object(layer.ref, 'integrate_grn_interval', self.integrate):
            return super().run()

    def grn_step(self, vols, rates, g, capacity, amounts, reaction, t, dt, clock):
        if self.nb:
            center = self.full_fit['vol_ctrs'][len(vols) + int(np.argmax(self.body_water))]
            self.position.append(dict(t=round(t + dt, 8),
                                      center=(center / self.full_fit['r_env']).tolist()))
        return super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)

    def replay_emission(self, emission, record):
        if self.mode == 'distributed':
            return np.full(len(emission), emission.sum() / len(emission))
        return emission

    def integrate(self, net, y0, t, dt, sample_step, clock):
        start, end = round(t, 8), round(t + dt, 8)
        addresses = list(self.grn_addresses)
        method, rtol, atol = clock
        dim = 2 * net.n + net.m
        rhs = layer.ref.augmented_rhs
        jac = layer.ref.augmented_jacobian
        native = self.mode == 'native'
        if not native:
            record = self.source[len(self.budget)]
            if (start, end, addresses) != (record['start'], record['end'], record['addresses']):
                raise ValueError('Donor and recipient intervals or cell addresses differ')
            interpolation = PchipInterpolator(np.linspace(0., dt, NODES), record['source'], axis=0)
            integral = float(interpolation.integrate(0., dt).sum())
            target = record['amount']
            scale = target / integral if integral else 0.
            net.secretion[:] = 0.  # Prescribed production has zero derivative with respect to NANOG.

            def fun(time, state):
                derivative = rhs(net, state)
                emission = self.replay_emission(scale * interpolation(np.clip(time - t, 0., dt)), record)
                derivative[2 * net.n:dim] += net.route @ emission
                derivative[dim] += emission.sum()
                return derivative
        else:
            def fun(time, state):
                return rhs(net, state)

        solution = solve_ivp(fun, (t, t + dt), y0, method=method, rtol=rtol, atol=atol, dense_output=native,
                             jac=lambda time, state: jac(net, state))
        if not solution.success or not np.isfinite(solution.y).all() or solution.y[:dim].min() < -1e-12:
            raise RuntimeError(f'GRN amount solve failed at t={t:g}: {solution.message}')
        amount = float(solution.y[dim, -1] - y0[dim])
        row = dict(start=start, end=end, addresses=addresses, amount=amount)
        if native:
            state = solution.sol(np.linspace(t, t + dt, NODES))
            row['source'] = (state[:net.n].T * net.secretion / net.volumes / net.parameters['tau_f']).tolist()
        else:
            row.update(target=target, error=abs(amount - target))
        self.budget.append(row)
        return solution.t, solution.y


def simulate(seed, mode, device, source=None, end=END, dt=DT):
    chassis = layer.CHASSIS['rad']
    params = layer.rm.params(seed, dt=dt, end=end, gradient_device=device, **layer.CLOCKS[chassis['clock']])
    model = MatchedCavity(params, chassis, mode, source)
    result = model.run()
    marks = [t for t in layer.MARKS if t <= end]
    data = layer.summarize(dict(seed=seed, arm=f'rad_{mode}', clock=chassis['clock']), result, model, None, device,
                           marks=marks)
    data.update(exposures=exposure_events(data['layer_steps']), position=model.position, budget=model.budget,
                planned_end=end, max_ligand_error=result['max_ligand_error'])
    return data


def score_pair(native, replay, distributed, end):
    result = dict(clean=all(layer.oc.finished(r) and layer.oc.clean(r) and r['layer_aligned']
                            for r in (native, replay, distributed)))
    result['budget_error'] = max((s['error'] for r in (replay, distributed) for s in r['budget']), default=0.)
    result['budget_relative_error'] = max(
        (s['error'] / max(s['target'], 1e-12) for r in (replay, distributed) for s in r['budget']), default=0.)
    for t in (layer.T64, end):
        a, b, c = (layer.at(r, t) for r in (native, replay, distributed))
        if not a['addresses'] == b['addresses'] == c['addresses']:
            raise ValueError('Mismatched cell addresses at a scored endpoint')
        is_icm = [layer.classes(s['u'], s['v']) == -1 for s in (a, b, c)]
        result[f't{t:g}'] = dict(censuses=[layer.census(r, t) for r in (native, replay, distributed)],
                                 sham_all_labels=sum(x != y for x, y in zip(a['labels'], b['labels'], strict=True)),
                                 sham_icm_membership=int(np.count_nonzero(is_icm[0] != is_icm[1])),
                                 shared_icm=int(np.count_nonzero(is_icm[1] & is_icm[2])),
                                 changed_shared_icm=int(np.count_nonzero(
                                     is_icm[1] & is_icm[2] & (np.array(b['labels']) != c['labels']))),
                                 changed_all=sum(x != y for x, y in zip(b['labels'], c['labels'], strict=True)),
                                 changed_icm_membership=int(np.count_nonzero(is_icm[1] != is_icm[2])))
    centers = [next((p['center'] for p in r['position'] if p['t'] == end), None)
               for r in (native, replay, distributed)]
    depths = [None if c is None else float(np.linalg.norm(c)) for c in centers]
    result.update(centers=centers, depths=depths, water=[layer.oc.water(r, end) for r in (native, replay, distributed)],
                  opened=[r['opened'] for r in (native, replay, distributed)])
    if all(c is not None for c in centers):
        result['sham_center_shift'] = float(np.linalg.norm(np.subtract(centers[0], centers[1])))
        result['distributed_center_shift'] = float(np.linalg.norm(np.subtract(centers[1], centers[2])))
    return result


def task(seed, device, out):
    import torch
    torch.set_num_threads(1)
    runs = []
    for mode in MODES:
        data = simulate(seed, mode, device, source=runs[0]['budget'] if runs else None)
        (out / f'{seed}-{mode}.json').write_text(json.dumps(data, allow_nan=False))
        print(f'{seed} {mode} complete', flush=True)
        runs.append(data)
    return score_pair(*runs, END)


def run(out, device, workers, seeds):
    out.mkdir(parents=True, exist_ok=False)
    sources = [Path(__file__), Path(layer.__file__), Path(layer.od.__file__), Path(layer.ref.__file__),
               layer.ROOT / 'embryo/pocket_body.py', layer.ROOT / 'embryo/live_cavity.py',
               layer.ROOT / 'docs/trophectoderm_matched_secretion_protocol.md']
    (out / 'registration.json').write_text(json.dumps(dict(
        seeds=seeds, device=device, dt=DT, end=END, nodes=NODES, modes=MODES,
        pins={str(p): sha256(p.read_bytes()).hexdigest() for p in sources}), indent=2))
    results, errors = {}, {}
    with ProcessPoolExecutor(workers) as pool:
        jobs = {pool.submit(task, seed, device, out): seed for seed in seeds}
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
    parser.add_argument('--workers', type=int, default=2)
    parser.add_argument('--seeds', type=int, nargs='+', default=layer.SEEDS)
    run(**vars(parser.parse_args()))
