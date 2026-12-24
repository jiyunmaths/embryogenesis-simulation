"""Matched hydraulic hold and extra-cleavage tests on archived radial histories."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import time
import traceback

from benchmarks import trophectoderm_normal_source_replay as native


layer = native.layer
OUT = layer.BENCH / 'inner-expulsion-pilot-v1'
PROTOCOL = layer.ROOT / 'docs/inner_expulsion_pilot_protocol.md'
SEEDS = (1311, 1313)
STEPS = (0.125, 0.0625)
END = 30.
HOLD = 150.
MATCH = 260.
HOLD_TOL = 1.
MATCH_TOL = 2.
ARMS = ('hold64', 'fill128')
SCORING_WINDOW = 1.


def write(path, data):
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(data, allow_nan=False))
    tmp.replace(path)


def archived_path(seed, dt):
    refinement = '-fine' if dt == STEPS[1] else ''
    return layer.BENCH / f'trophectoderm-normal-source-replay{refinement}-v1/{seed}-native.json'


def fingerprint(path):
    return sha256(path.read_bytes()).hexdigest()


def pins():
    paths = [Path(__file__), PROTOCOL, *sorted((layer.ROOT / 'embryo').glob('*.py'))]
    for module in ('trophectoderm_normal_source_replay', 'trophectoderm_matched_secretion',
                   'trophectoderm_layer', 'oriented_division', 'polar_inheritance', 'pump_capacity',
                   'blastocyst_dividing_zygote_cavitation'):
        paths.append(layer.ROOT / 'benchmarks' / f'{module}.py')
    paths.extend(archived_path(seed, dt) for seed in SEEDS for dt in STEPS)
    return {str(p.resolve()): fingerprint(p) for p in paths}


def read_control(seed, dt):
    source = archived_path(seed, dt)
    data = json.loads(source.read_text())
    if not native.clean(data):
        raise ValueError(f'Archived continued-filling control failed quality gates: {source}')
    geometry = {h['t']: h for h in data['cavity']}
    history = []
    for pos, water in zip(data['layer_steps'], data['history'], strict=True):
        if pos['t'] != water['t'] or len(pos['addresses']) != water['cells']:
            raise ValueError('Misaligned archived geometry and position records')
        if pos['t'] <= END:
            history.append(dict(pos, water_pl=water['water_pl'], share=water['share'],
                                cavity=geometry.get(pos['t'])))
    return dict(arm='fill64', seed=seed, dt=dt, clean=True, reached=history[-1]['t'],
                source=str(source), history=history)


class ExpulsionCavity(native.NormalSourceCavity):
    def __init__(self, params, chassis, arm, progress):
        super().__init__(params, chassis, 'native')
        self.arm, self.progress = arm, progress
        self.hold = None
        self.last_progress = time.monotonic()

    def lens_step(self, t, g, fluid, stress, supply, rho, seal, dt):
        if self.arm == 'hold64' and self.hold is None and self.nb:
            water_pl = (float(fluid[:, 0].sum()) + float(self.body_water.sum())) * self.water_pl
            if water_pl >= HOLD:
                self.hold = dict(t=round(t, 8), water_pl=water_pl)
        return super().lens_step(t, g, fluid, stress, supply, rho, seal, dt)

    def pump_capacity(self):
        # Zero net water input in the existing pressure solve, with equal and opposite
        # membrane flux still allowed. The measured plateau is checked independently.
        return super().pump_capacity() if self.hold is None else lambda seconds: 0.

    def grn_step(self, vols, rates, g, capacity, amounts, reaction, t, dt, clock):
        if self.snapshots and time.monotonic() - self.last_progress >= 12.:
            s = self.snapshots[-1]
            write(self.progress, dict(t=s['t'], n=s['n'], water_pl=s['water'] * self.water_pl,
                                      hold=self.hold, inner=sum(s['inner'])))
            self.last_progress = time.monotonic()
        return super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)


def run_name(seed, dt, arm):
    return f'{seed}-{dt:g}-{arm}'


def run(seed, dt, arm, device, out):
    import torch

    torch.set_num_threads(1)
    name = run_name(seed, dt, arm)
    path = out / f'{name}.json'
    if path.exists():
        raise FileExistsError(path)
    progress = out / f'{name}.progress.json'
    write(progress, dict(t=0, n=1, water_pl=0, hold=None))
    ch = layer.CHASSIS['rad']
    settings = layer.CLOCKS[ch['clock']]
    params = layer.rm.params(seed, dt=dt, end=END, gradient_device=device,
                             extra_division_rounds=int(arm == 'fill128'), **settings)
    model = ExpulsionCavity(params, ch, arm, progress)
    started = time.monotonic()
    data = dict(seed=seed, dt=dt, arm=arm, device=torch.cuda.get_device_name(device))
    print(f'{name} started on {data["device"]}', flush=True)
    try:
        result = model.run()
        data.update(ledger=result['lens_ledger_pl'], status=result['lens_status'],
                    envelope_vol_error=result['envelope_vol_error'],
                    surface_area_max=result['body_surface_area_max'],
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
                            cavity=cavity))
    data.update(history=history, reached=history[-1]['t'] if history else None, hold=model.hold, wall=time.monotonic()-started)
    data['clean'] = ('error' not in data and data['reached'] == END and layer.oc.clean(data)
                     and data['max_ligand_error'] < 1e-7)
    write(path, data)
    print(f'{name} reached {data["reached"]}, clean={data["clean"]}, {data["wall"]:.1f} s', flush=True)
    if 'error' in data:
        print(data['error'], flush=True)


def inside(row):
    return {a for a, bit in zip(row['addresses'], row['inner'], strict=True) if bit == '1'}


def lineage_counts(history, anchor_time, cohort, endpoint):
    """Follow all extant descendants and retain first and sustained exits separately."""
    traces = {a: [] for a in sorted(cohort)}
    for row in history:
        if not anchor_time <= row['t'] <= endpoint:
            continue
        found = {a: [] for a in traces}
        for address, bit in zip(row['addresses'], row['inner'], strict=True):
            if address[:6] in found:
                found[address[:6]].append(bit == '1')
        for a, values in found.items():
            if not values:
                raise ValueError(f'Missing descendants of {a} at {row["t"]}')
            traces[a].append((row['t'], sum(values), len(values)))

    def sustained(trace):
        start = None
        for t, inner, total in trace:
            if inner == total:
                start = None
            elif start is None:
                start = t
            elif t - start >= SCORING_WINDOW:
                return start
        return None

    return {a: dict(inside=trace[-1][1], descendants=trace[-1][2],
                    continuous=all(i == n for _, i, n in trace), sustained_exit=sustained(trace))
            for a, trace in traces.items()}


def match_volume(a_history, b_history):
    pairs = [(a, b) for a in a_history for b in b_history
             if len(a['addresses']) == 64 and len(b['addresses']) == 128
             and abs(a['water_pl'] - MATCH) <= MATCH_TOL and abs(b['water_pl'] - MATCH) <= MATCH_TOL
             and abs(a['water_pl'] - b['water_pl']) <= MATCH_TOL]
    if not pairs:
        return None
    return min(pairs, key=lambda pair: (max(abs(r['water_pl'] - MATCH) for r in pair),
                                        abs(pair[0]['water_pl'] - pair[1]['water_pl'])))


def same_prefix(a, b, time):
    a, b = ([s for s in history if s['t'] <= time] for history in (a, b))
    return len(a) == len(b) and all(x['t'] == y['t'] and x['addresses'] == y['addresses']
                                   and x['inner'] == y['inner'] and abs(x['water_pl']-y['water_pl']) <= 1e-4
                                   for x, y in zip(a, b))


def score(seed, dt, out):
    control = read_control(seed, dt)['history']
    anchor = next(r for r in control if len(r['addresses']) == 64)
    cohort = inside(anchor)
    summary = dict(seed=seed, dt=dt, anchor=anchor['t'], cohort=sorted(cohort))

    def endpoint(history, row, addresses=cohort):
        families = lineage_counts(history, anchor['t'], addresses, row['t'])
        return dict(t=row['t'], water_pl=row['water_pl'], inner=len(inside(row)), share=row['share'],
                    cavity=row['cavity'], retained=sorted(a for a, f in families.items() if f['inside'] == f['descendants']),
                    any_inside=sorted(a for a, f in families.items() if f['inside']),
                    continuous=sorted(a for a, f in families.items() if f['continuous']),
                    sustained_exits=sorted(a for a, f in families.items() if f['sustained_exit'] is not None),
                    families=families)

    for arm in ARMS:
        path = out / f'{run_name(seed, dt, arm)}.json'
        if not path.exists():
            continue
        run = json.loads(path.read_text())
        rows = run['history']
        comparison = dict(clean=run['clean'], reached=run['reached'], wall=run['wall'],
                          surface_area_max=run.get('surface_area_max'), error=run.get('error'))
        summary[arm] = comparison
        if arm == 'hold64' and run['hold']:
            t = run['hold']['t']
            plateau = [h for h in rows if h['t'] >= t]
            eligible = inside(plateau[0]) & cohort
            comparison.update(start=run['hold'], hold_start_cohort=sorted(eligible),
                              pre_match=same_prefix(control, rows, t),
                              drift_pl=max(abs(r['water_pl'] - run['hold']['water_pl']) for r in plateau),
                              enclosed=all(r['share'] >= .8 and r['crossing'] == 0 and r['cavity'] is not None
                                           for r in plateau))
            if plateau[-1]['t'] == END:
                comparison.update(hold=endpoint(rows, plateau[-1]), fill=endpoint(control, control[-1]))
        if arm == 'fill128':
            comparison['pre_match'] = same_prefix(control, rows, anchor['t'])
            pair = match_volume(control, rows)
            if pair:
                comparison.update(fill64=endpoint(control, pair[0]), fill128=endpoint(rows, pair[1]),
                                  enclosed=all(r['share'] >= .8 and r['cavity'] is not None for r in pair)
                                  and pair[1]['crossing'] == 0)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=['register', 'run', 'score'])
    parser.add_argument('--out', type=Path, default=OUT)
    parser.add_argument('--seed', type=int, choices=SEEDS)
    parser.add_argument('--dt', type=float, choices=STEPS)
    parser.add_argument('--arm', choices=ARMS)
    parser.add_argument('--device', default='cuda:0')
    args = parser.parse_args()
    record = args.out / 'registration.json'
    if args.command == 'register':
        args.out.mkdir(parents=True, exist_ok=False)
        write(record, dict(pins=pins(), hold_pl=HOLD, match_pl=MATCH, end=END, seeds=SEEDS, dt=STEPS))
    elif args.command == 'run':
        if not all((args.seed, args.dt, args.arm)):
            parser.error('run needs --seed, --dt and --arm')
        if json.loads(record.read_text())['pins'] != pins():
            raise RuntimeError('Study inputs changed since registration')
        run(args.seed, args.dt, args.arm, args.device, args.out)
    else:
        write(args.out / 'summary.json', [score(seed, dt, args.out) for seed in SEEDS for dt in STEPS])


if __name__ == '__main__':
    main()
