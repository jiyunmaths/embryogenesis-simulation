"""Run monitored stage replays of the registered full-filling engulfment arms."""

import argparse
import json
from pathlib import Path
import time
import traceback

from benchmarks import engulfment_threshold as screen
from benchmarks.inner_expulsion_pilot import write


OUT = screen.BENCH / 'engulfment-retention-qualification-v1'
PROTOCOL = screen.ROOT / 'docs/engulfment_retention_qualification_protocol.md'
SEEDS = (1313, 1314)
TIMESTEPS = (.125, .0625)
END = 27.


def pins():
    dependencies = [Path(__file__), PROTOCOL]
    dependencies.extend(screen.BENCH / 'early-clock-lineage-v1' / f'{seed}-0.0625-full.json' for seed in SEEDS)
    return screen.pins() | {str(path): screen.base.sha256(path) for path in dependencies}


class MonitoredCavity(screen.EngulfCavity):
    def grn_step(self, vols, rates, g, capacity, amounts, reaction, t, dt, clock):
        if self.snapshots and time.monotonic() - self.last_progress >= 15.:
            last = self.snapshots[-1]
            write(self.progress, dict(t=last['t'], n=last['n'], inside=sum(last['inner']),
                                      water_pl=last['water'] * self.water_pl))
            self.last_progress = time.monotonic()
        return super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)


def run(arm, seed, dt, device, out):
    import torch

    torch.set_num_threads(1)
    options = screen.ARMS[arm]
    directory = out / f'dt-{dt:g}' / 'runs'
    directory.mkdir(parents=True, exist_ok=True)
    output = directory / f'{arm}-early-{seed}.json'
    if output.exists():
        raise FileExistsError(output)
    job = dict(arm=arm, clock=screen.CLOCK, seed=seed)
    settings = dict(screen.SETTINGS, extra_division_rounds=1)
    params = screen.rm.params(seed, dt=dt, end=END, gradient_device=device, **settings)
    model = MonitoredCavity(params, beta=screen.CH['beta'], inherit=screen.CH['inherit'],
                            k=options['k'], lock=options.get('lock', False))
    model.progress = output.with_suffix('.progress.json')
    start = time.monotonic()
    model.last_progress = start
    write(model.progress, dict(t=0., n=1, inside=0, water_pl=0.))
    print(f'{output.stem} step {dt:g}, {torch.cuda.get_device_name(device)}', flush=True)
    try:
        result = model.run()
    except Exception:
        error = traceback.format_exc()
        result = None
    else:
        error = None
    marks = (9.125, 16.625, 24.625, END) if dt == .125 else (9.0625, 16.5625, 24.5625, END)
    data = screen.summarize(job, result, model, error, device, marks=marks)
    data.update(planned_end=END, wall=time.monotonic() - start,
                max_ligand_error=result.get('max_ligand_error') if result is not None else None)
    write(output, data)
    final = data['history'][-1] if data['history'] else {}
    write(model.progress, dict(t=data['reached'], n=final.get('cells'), inside=final.get('inner'),
                               water_pl=final.get('water_pl'), done=True, error=error,
                               surface_area_max=data.get('surface_area_max')))
    print(f'{output.stem} reached {data["reached"]}, surface={data.get("surface_area_max")}', flush=True)
    if error:
        raise RuntimeError(error)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=('register', 'run'))
    parser.add_argument('--arm', choices=screen.ARMS)
    parser.add_argument('--seed', choices=SEEDS, type=int)
    parser.add_argument('--dt', choices=TIMESTEPS, type=float)
    parser.add_argument('--device', default='cuda:0')
    parser.add_argument('--out', type=Path, default=OUT)
    args = parser.parse_args()
    registration = args.out / 'registration.json'
    if args.command == 'register':
        all_pins = pins()
        args.out.mkdir(parents=True, exist_ok=False)
        write(registration, dict(pins=all_pins, seeds=SEEDS, timesteps=TIMESTEPS, end=END,
                                 initial_arm='lock_k15', arms=screen.ARMS))
        return
    if None in (args.arm, args.seed, args.dt):
        parser.error('run requires --arm, --seed and --dt')
    if json.loads(registration.read_text())['pins'] != pins():
        raise ValueError('Stage replay inputs changed after registration')
    run(args.arm, args.seed, args.dt, args.device, args.out)


if __name__ == '__main__':
    main()
