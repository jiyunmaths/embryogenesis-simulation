"""Compare covered inner lineages at matched volumes with early cavity filling."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import time
import traceback

from benchmarks import early_clock_division as early
from benchmarks import inner_expulsion_pilot as records


OUT = early.BENCH / 'early-clock-lineage-v1'
PROTOCOL = early.ROOT / 'docs/early_clock_lineage_protocol.md'
SEEDS = (1313, 1314)
STEPS = (.125, .0625)
VOLUMES = (270., 330., 450.)
ARMS = {'control': ('early', 27., 64), 'full': ('early128', 27., 128), 'half': ('half128', 44., 128)}


def control_path(seed):
    return early.BENCH / f'trophectoderm-pump-seal-v1/runs/pos-early-{seed}.json'


def pins():
    paths = [Path(__file__), Path(__file__).with_name('early_clock_lineage_score.py'), PROTOCOL,
             Path(early.__file__), Path(early.irv.__file__), Path(early.tl.__file__), Path(early.od.__file__),
             Path(early.pi.__file__), Path(early.oc.__file__), Path(early.pc.__file__), Path(early.ref.__file__),
             Path(records.__file__), *sorted((early.ROOT / 'embryo').glob('*.py'))]
    paths.extend(control_path(seed) for seed in SEEDS)
    return {str(path.resolve()): sha256(path.read_bytes()).hexdigest() for path in paths}


def archived_control(seed):
    path = control_path(seed)
    archive = json.loads(path.read_text())
    if not early.oc.finished(archive) or not early.oc.clean(archive) or not archive['layer_aligned']:
        raise ValueError(f'Archived control is unqualified: {path}')
    cavity = {round(row['t'], 8): row for row in archive['cavity']}
    rows = []
    for pop, water in zip(archive['layer_steps'], archive['history'], strict=True):
        t = pop['t']
        if t != water['t'] or len(pop['addresses']) != water['cells']:
            raise ValueError(f'Misaligned archive rows at t={t}')
        if t <= ARMS['control'][1]:
            rows.append(dict(pop, water_pl=water['water_pl'], share=water['share'], cavity=cavity.get(t)))
    return dict(arm='control', seed=seed, dt=STEPS[0], history=rows, source=str(path),
                reached=rows[-1]['t'], clean_solver=True, surface_area_max=0., enclosed=True,
                first_lens_t=next(h['t'] for h in rows if h['water_pl'] > 0))


class LineageCavity(early.DivisionCavity):
    def grn_step(self, vols, rates, g, capacity, amounts, reaction, t, dt, clock):
        if self.snapshots and time.monotonic() - self.last_progress >= 12.:
            row = self.snapshots[-1]
            records.write(self.progress, dict(t=row['t'], n=row['n'], water_pl=row['water']*self.water_pl,
                                               inner=sum(row['inner'])))
            self.last_progress = time.monotonic()
        return super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)


def run(seed, dt, arm, device, out):
    import torch

    torch.set_num_threads(1)
    scenario, end, expected_cells = ARMS[arm]
    options = early.ARMS[scenario]
    name = records.run_name(seed, dt, arm)
    file = out / f'{name}.json'
    if file.exists():
        raise FileExistsError(file)
    settings = dict(early.SETTINGS, extra_division_rounds=options.get('rounds', 0))
    params = early.rm.params(seed, dt=dt, end=end, gradient_device=device, **settings)
    ch = early.CH
    model = LineageCavity(params, beta=ch['beta'], inherit=ch['inherit'], k=ch['k'], rate=options.get('rate', 1.))
    model.progress = file.with_suffix('.progress.json')
    started = time.monotonic()
    model.last_progress = started
    records.write(model.progress, dict(t=0., n=1, water_pl=0., inner=0))
    data = dict(seed=seed, dt=dt, arm=arm, device=torch.cuda.get_device_name(device), planned_end=end)
    print(f'{name} started at pump rate {model.rate} on {data["device"]}', flush=True)
    try:
        result = model.run()
        data.update(ledger=result['lens_ledger_pl'], status=result['lens_status'],
                    envelope_vol_error=result['envelope_vol_error'], surface_area_max=result['body_surface_area_max'],
                    max_ligand_error=result['max_ligand_error'])
    except Exception:
        data['error'] = traceback.format_exc()
    body_trace = {round(row['t'], 8): row['bodies'] for row in model.body_trace}
    rows = []
    for row in getattr(model, 'snapshots', []):
        bodies = body_trace.get(row['t'], [])
        cavity = dict(max(bodies, key=lambda b: b['water']), bodies=len(bodies)) if bodies else None
        rows.append(dict(t=row['t'], addresses=row['addresses'], inner=''.join('1' if b else '0' for b in row['inner']),
                         water_pl=row['water']*model.water_pl, share=row['share'], cavity=cavity,
                         crossing=row['crossing'], labels=row['labels']))
    reached = rows[-1]['t'] if rows else None
    clean = False
    if 'error' not in data:
        ledger = data['ledger']
        moved = ledger['influx'] - ledger['efflux']
        clean = (reached == end and len(rows[-1]['addresses']) == expected_cells and not data['status']
                 and ledger['residual_abs'] <= 1e-5*moved + 1e-9 and data['envelope_vol_error'] < 1e-9
                 and data['max_ligand_error'] < 1e-7)
    data.update(reached=reached, history=rows, clean_solver=clean,
                enclosed=data.get('surface_area_max') == 0. and not any(r['crossing'] for r in rows),
                first_lens_t=next((r['t'] for r in rows if r['water_pl'] > 0.), None),
                wall=time.monotonic()-started)
    records.write(file, data)
    records.write(model.progress, dict(t=reached, done=True, clean=clean, enclosed=data['enclosed'],
                                        n=len(rows[-1]['addresses']) if rows else None,
                                        water_pl=rows[-1]['water_pl'] if rows else None))
    print(f'{name} reached {reached}, clean={clean}, enclosed={data["enclosed"]}', flush=True)
    if 'error' in data:
        print(data['error'], flush=True)


def compare(seed, dt, arms):
    from benchmarks.early_clock_lineage_score import score

    metadata = {a: {k: r.get(k) for k in ('reached', 'clean_solver', 'enclosed', 'surface_area_max', 'error', 'source')}
                for a, r in arms.items()}
    for arm, run in arms.items():
        wet = next((r for r in run['history'] if r['water_pl'] > 0.), None)
        if wet:
            metadata[arm]['first_liquid'] = dict(t=wet['t'], cells=len(wet['addresses']), water_pl=wet['water_pl'])
    result = dict(seed=seed, dt=dt, arms=metadata)
    if all(r['history'] for r in arms.values()):
        comparison = score(*(arms[a]['history'] for a in ARMS), targets=VOLUMES, persistence=1.)
        primary = comparison['near_450']
        matched_stage = bool(primary and primary['both_128_at_target'] and primary['max_volume_gap_pl'] <= 3.6)
        result.update(comparison=comparison, matched_450_stage=matched_stage,
                      qualified=matched_stage and all(r['clean_solver'] and r['enclosed'] for r in arms.values()))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=('register', 'run', 'score'))
    parser.add_argument('--seed', type=int, choices=SEEDS)
    parser.add_argument('--dt', type=float, choices=STEPS)
    parser.add_argument('--arm', choices=ARMS)
    parser.add_argument('--device', default='cuda:0')
    parser.add_argument('--out', type=Path, default=OUT)
    args = parser.parse_args()
    registration = args.out / 'registration.json'
    if args.command == 'register':
        args.out.mkdir(parents=True, exist_ok=False)
        records.write(registration, dict(pins=pins(), seeds=SEEDS, timesteps=STEPS, arms=ARMS,
                                         matched_volumes=VOLUMES, pump_start=early.SETTINGS['activate']))
        return
    if json.loads(registration.read_text())['pins'] != pins():
        raise RuntimeError('Registered inputs changed')
    if args.command == 'run':
        if None in (args.seed, args.dt, args.arm):
            parser.error('run needs --seed, --dt and --arm')
        run(args.seed, args.dt, args.arm, args.device, args.out)
        return
    results = []
    for seed in SEEDS:
        for dt in STEPS:
            arms = {}
            for a in ARMS:
                if dt == STEPS[0] and a == 'control':
                    arms[a] = archived_control(seed)
                    continue
                file = args.out / f'{records.run_name(seed, dt, a)}.json'
                if file.is_file():
                    arms[a] = json.loads(file.read_text())
            if len(arms) == len(ARMS):
                results.append(compare(seed, dt, arms))
    records.write(args.out / 'summary.json', results)


if __name__ == '__main__':
    main()
