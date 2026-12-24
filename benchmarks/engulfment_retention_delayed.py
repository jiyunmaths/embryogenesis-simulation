"""Apply the existing strongest engulfment arm only from pump activation."""

import argparse
import json
from pathlib import Path
import time
import traceback

from benchmarks import engulfment_retention_qualification as stage


OUT = stage.screen.BENCH / 'engulfment-retention-delayed-v1'
PROTOCOL = stage.screen.ROOT / 'docs/engulfment_retention_delayed_protocol.md'
ARM = 'lock_k15_at_opening'


class DelayedCavity(stage.MonitoredCavity):
    def move(self, sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume):
        if self.snapshots and self.snapshots[-1]['t'] >= self.p.activate:
            self.k = stage.screen.ARMS['lock_k15']['k']
            self.lock = True
        return super().move(sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume)


def input_pins():
    return stage.pins() | {str(p): stage.screen.base.sha256(p) for p in (Path(__file__), PROTOCOL)}


def run(seed, dt, device, out):
    import torch

    torch.set_num_threads(1)
    screen = stage.screen
    directory = out / f'dt-{dt:g}' / 'runs'
    directory.mkdir(exist_ok=True, parents=True)
    output = directory / f'{ARM}-early-{seed}.json'
    if output.exists():
        raise FileExistsError(output)
    settings = dict(screen.SETTINGS, extra_division_rounds=1)
    params = screen.rm.params(seed, dt=dt, end=stage.END, gradient_device=device, **settings)
    model = DelayedCavity(params, beta=screen.CH['beta'], inherit=screen.CH['inherit'], k=screen.K0, lock=False)
    model.progress = output.with_suffix('.progress.json')
    start = time.monotonic()
    model.last_progress = start
    stage.write(model.progress, dict(t=0., n=1, inside=0, water_pl=0.))
    try:
        result = model.run()
    except Exception:
        error, result = traceback.format_exc(), None
    else:
        error = None
    marks = (9.125, 16.625, 24.625, stage.END) if dt == .125 else (9.0625, 16.5625, 24.5625, stage.END)
    data = screen.summarize(dict(arm=ARM, clock=screen.CLOCK, seed=seed), result, model, error, device, marks=marks)
    data.update(planned_end=stage.END, intervention_start=params.activate, wall=time.monotonic() - start,
                max_ligand_error=result.get('max_ligand_error') if result is not None else None)
    stage.write(output, data)
    last = data['history'][-1] if data['history'] else {}
    stage.write(model.progress, dict(t=data['reached'], n=last.get('cells'), inside=last.get('inner'),
                                     water_pl=last.get('water_pl'), done=True, error=error,
                                     surface_area_max=data.get('surface_area_max')))
    print(f'{output.stem} reached {data["reached"]}, surface={data.get("surface_area_max")}', flush=True)
    if error:
        raise RuntimeError(error)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=('register', 'run'))
    parser.add_argument('--seed', choices=stage.SEEDS, type=int)
    parser.add_argument('--dt', choices=stage.TIMESTEPS, type=float)
    parser.add_argument('--device', default='cuda:0')
    parser.add_argument('--out', type=Path, default=OUT)
    args = parser.parse_args()
    registration = args.out / 'registration.json'
    if args.command == 'register':
        pins = input_pins()
        args.out.mkdir(exist_ok=False, parents=True)
        stage.write(registration, dict(arm=ARM, seeds=stage.SEEDS, timesteps=stage.TIMESTEPS, end=stage.END,
                                       activation=stage.screen.SETTINGS['activate'], pins=pins))
        return
    if args.seed is None or args.dt is None:
        parser.error('run requires --seed and --dt')
    if json.loads(registration.read_text())['pins'] != input_pins():
        raise ValueError('Delayed replay inputs changed after registration')
    run(args.seed, args.dt, args.device, args.out)


if __name__ == '__main__':
    main()
