"""Compare native filling, slower filling and an early hold on the same 64-cell chassis."""

import argparse
import json
from pathlib import Path
import time
import traceback

import numpy as np

from benchmarks import inner_expulsion_pilot as pilot
from embryo import pocket_body as pb


layer = pilot.layer
OUT = layer.BENCH / 'inner-expulsion-timing-v1'
PROTOCOL = layer.ROOT / 'docs/inner_expulsion_timing_protocol.md'
SEEDS, STEPS = pilot.SEEDS, pilot.STEPS
END, BRANCH = 34.5, 50.
VOLUMES = (150., 225.)
HOLD_WINDOW = 6.25
RATES = {'full': 1., 'half': .5, 'hold': 0.}


def archived_full(seed, dt):
    source = pilot.archived_path(seed, dt)
    data = json.loads(source.read_text())
    if not pilot.native.clean(data) or data['reached'] != END:
        raise ValueError(f'Archived full-rate control failed quality gates: {source}')
    cavities = {round(row['t'], 8): row for row in data['cavity']}
    history = []
    for pos, fluid in zip(data['layer_steps'], data['history'], strict=True):
        if pos['t'] != fluid['t'] or len(pos['addresses']) != fluid['cells']:
            raise ValueError('Archived cell and cavity records are misaligned')
        cavity = cavities.get(pos['t'])
        history.append(dict(pos, water_pl=fluid['water_pl'], share=fluid['share'],
                            cavity=cavity if cavity and cavity['bodies'] else None))
    return history


class TimingCavity(pilot.native.NormalSourceCavity):
    def __init__(self, params, chassis, arm, progress):
        super().__init__(params, chassis, 'native')
        self.arm, self.progress = arm, progress
        self.branch = None
        self.local_shell = {}
        self.last_progress = time.monotonic()

    def lens_step(self, t, g, fluid, stress, supply, rho, seal, dt):
        if self.branch is None and self.nb:
            water = float(fluid[:, 0].sum() + self.body_water.sum())
            water_pl = water * self.water_pl
            if water_pl >= BRANCH and float(self.body_water.max()) >= .8 * water:
                self.branch = dict(t=round(t, 8), water_pl=water_pl)
        return super().lens_step(t, g, fluid, stress, supply, rho, seal, dt)

    def pump_capacity(self):
        native = super().pump_capacity()
        if self.branch is None or self.arm == 'full':
            return native
        factor = RATES[self.arm]
        return lambda seconds: factor * native(seconds)

    def grn_step(self, vols, rates, g, capacity, amounts, reaction, t, dt, clock):
        if self.snapshots and time.monotonic() - self.last_progress >= 12.:
            last = self.snapshots[-1]
            pilot.write(self.progress, dict(t=last['t'], water_pl=last['water'] * self.water_pl,
                                            inner=sum(last['inner']), branch=self.branch))
            self.last_progress = time.monotonic()
        if self.nb and self.full_fit is not None:
            n = len(vols)
            fit = self.full_fit
            walls = fit['walls'][:n]
            outer = walls > 1e-7
            # Volume per exposed area is a thickness proxy. The local value uses each
            # cell's contacting outer neighbors, indexed by their shared faces.
            scale = self.p.length_um_per_unit(fit['volumes'][:n].sum()) / pb.R0
            if outer.any():
                thickness = fit['volumes'][:n][outer] / walls[outer] * scale
                faces_outer = fit['areas'][:n, :n][:, outer]
                local = np.where(faces_outer > 1e-10, thickness, np.inf).min(axis=1)
                self.local_shell[round(t + dt, 8)] = dict(
                    min_um=float(thickness.min()), p10_um=float(np.quantile(thickness, .1)),
                    median_um=float(np.median(thickness)),
                    neighbor_min_um={a: float(x) for a, x in zip(self.grn_addresses, local, strict=True)
                                     if np.isfinite(x)})
        return super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)


def run(seed, dt, arm, device, out):
    import torch

    torch.set_num_threads(1)
    name = pilot.run_name(seed, dt, arm)
    path = out / f'{name}.json'
    if path.exists():
        raise FileExistsError(path)
    progress = out / f'{name}.progress.json'
    pilot.write(progress, dict(t=0., water_pl=0., inner=0, branch=None))
    ch = layer.CHASSIS['rad']
    params = layer.rm.params(seed, dt=dt, end=END, gradient_device=device, **layer.CLOCKS[ch['clock']])
    model = TimingCavity(params, ch, arm, progress)
    started = time.monotonic()
    data = dict(seed=seed, dt=dt, arm=arm, device=torch.cuda.get_device_name(device))
    print(f'{name} started on {data["device"]}', flush=True)
    try:
        result = model.run()
        data.update(ledger=result['lens_ledger_pl'], status=result['lens_status'],
                    envelope_vol_error=result['envelope_vol_error'], surface_area_max=result['body_surface_area_max'],
                    max_ligand_error=result['max_ligand_error'], rejected_steps=result['rejected_steps'])
    except Exception:
        data['error'] = traceback.format_exc()
    history = []
    cavities = {round(row['t'], 8): row['bodies'] for row in model.body_trace}
    for s in getattr(model, 'snapshots', []):
        bodies = cavities.get(s['t'], [])
        cavity = dict(max(bodies, key=lambda b: b['water']), bodies=len(bodies)) if bodies else None
        history.append(dict(t=s['t'], addresses=s['addresses'], inner=''.join('1' if i else '0' for i in s['inner']),
                            water_pl=s['water'] * model.water_pl, share=s['share'], crossing=s['crossing'],
                            cavity=cavity, shell=model.local_shell.get(s['t'])))
    data.update(history=history, reached=history[-1]['t'] if history else None, branch=model.branch,
                wall=time.monotonic() - started)
    data['clean'] = ('error' not in data and data['reached'] == END and model.branch is not None
                     and layer.oc.clean(data) and data['max_ligand_error'] < 1e-7)
    pilot.write(path, data)
    pilot.write(progress, dict(t=data['reached'], clean=data['clean'], finished=True, branch=model.branch))
    print(f'{name} reached {data["reached"]}, clean={data["clean"]}, {data["wall"]:.1f} s', flush=True)
    if 'error' in data:
        print(data['error'], flush=True)


def input_hashes():
    paths = [Path(__file__), PROTOCOL, Path(__file__).with_name('inner_expulsion_timing_score.py')]
    return dict(pilot.pins(), **{str(path.resolve()): pilot.fingerprint(path) for path in paths})


def main():
    from benchmarks.inner_expulsion_timing_score import score

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=['register', 'run', 'score'])
    parser.add_argument('--out', type=Path, default=OUT)
    parser.add_argument('--seed', type=int, choices=SEEDS)
    parser.add_argument('--dt', type=float, choices=STEPS)
    parser.add_argument('--arm', choices=RATES)
    parser.add_argument('--device', default='cuda:0')
    args = parser.parse_args()
    registration = args.out / 'registration.json'
    if args.command == 'register':
        args.out.mkdir(parents=True, exist_ok=False)
        pilot.write(registration, dict(pins=input_hashes(), seeds=SEEDS, steps=STEPS, branch_pl=BRANCH,
                                       end=END, volumes_pl=VOLUMES, hold_window=HOLD_WINDOW, rates=RATES))
        return
    if json.loads(registration.read_text())['pins'] != input_hashes():
        raise RuntimeError('Registered inputs changed')
    if args.command == 'run':
        if not all((args.seed, args.dt, args.arm)):
            parser.error('run needs --seed, --dt and --arm')
        run(args.seed, args.dt, args.arm, args.device, args.out)
        return
    records = []
    for seed in SEEDS:
        for dt in STEPS:
            pair = {a: args.out / f'{pilot.run_name(seed, dt, a)}.json' for a in ('half', 'hold')}
            full_path = args.out / f'{pilot.run_name(seed, dt, "full")}.json'
            if not all(path.exists() for path in pair.values()):
                continue
            half, hold = (json.loads(pair[a].read_text()) for a in ('half', 'hold'))
            archived = not full_path.exists()
            full = dict(history=archived_full(seed, dt), clean=True) if archived else json.loads(full_path.read_text())
            item = dict(seed=seed, dt=dt, archived_full=archived, clean=half['clean'] and hold['clean'] and full['clean'],
                        reached={a: run_data['reached'] for a, run_data in [('half', half), ('hold', hold)]})
            if half['branch'] is not None and hold['branch'] is not None:
                branch_t = hold['branch']['t']
                item.update(same_branch=half['branch']['t'] == branch_t,
                            enclosed_hold=all(row['share'] >= .8 and row['crossing'] == 0 and row['cavity']
                                              for row in hold['history'] if row['t'] >= branch_t),
                            results=score(full['history'], half['history'], hold['history'], branch_t,
                                          volumes=VOLUMES, hold_window=HOLD_WINDOW))
            records.append(item)
    pilot.write(args.out / 'summary.json', records)


if __name__ == '__main__':
    main()
