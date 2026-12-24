"""Recover the hourly untreated NANOG/GATA6 trajectories from pinned circuit runs."""
import json

import numpy as np

from benchmarks.stage_response.progenitor_circuit_erk_order import BASE, PARENT, ROOT, advance, sha

DATA = BASE / 'double-positive-formation-v1'
AGES = (10, 50)
HALF = (2.3, .5, 6.)


def replay():
    manifest = PARENT / 'manifest.json'
    reg = PARENT / 'registration.json'
    if sha(manifest) != '5f320327fa779671396c4f7427b6b31fefdef2d3516c2e07cef8f168ac5ff114':
        raise ValueError('Unexpected circuit input manifest')
    if sha(reg) != '8011c64a0176850860a00f743151e6686d8f8deed181a784792232f8d5e20dd8' or sha(reg) != sha(ROOT / 'docs/progenitor_formation_protocol.json'):
        raise ValueError('Unexpected circuit protocol')
    cfg = json.loads(reg.read_text())
    entries = json.loads(manifest.read_text())['files']
    dt = cfg['fine_step']
    grid = 2 * dt
    per_unit = round(1 / grid)
    steps = (dt, grid)
    if (dt != .00125 or cfg['parameters']['kdn'] != 1. or cfg['omega_levels'][2] != 100
            or cfg['initial_amplitudes'][0] != 0. or cfg['contexts'][0] != 'shared'):
        raise ValueError('Unexpected arm')
    marks = {}
    times = np.empty((len(AGES), len(HALF), 17))
    for ai, age in enumerate(AGES):
        for hi, half in enumerate(HALF):
            for hour in range(17):
                tick = age * per_unit + round(hour * np.log(2) / half / grid)
                times[ai, hi, hour] = tick * grid
                unit, offset = divmod(tick, per_unit)
                marks.setdefault(unit, {}).setdefault(offset, []).append((ai, hi, hour))
    state = np.full((2, *times.shape, 24, 16, 2), np.nan)
    errors = np.zeros(2)
    if max(marks) + 1 > cfg['noise_stop']:
        raise ValueError('Replay crosses noise withdrawal')
    ids_seen = []
    for b, batch in enumerate(cfg['batches']):
        ids = batch['ids']
        ids_seen.extend(ids)
        path = PARENT / f'batch-{b}.npz'
        if sha(path) != entries[path.name]['sha256']:
            raise ValueError('Parent batch digest mismatch')
        with np.load(path) as arr:
            if (list(arr['ids']) != ids or not np.array_equal(arr['dt'], steps)
                    or not np.array_equal(arr['times'], np.arange(1, 201))):
                raise ValueError('Parent batch axes mismatch')
            saved = arr['state'][:, :, 0, 2, 0].copy()
            ligand = arr['ligand'][:, :, 0, 2, 0].copy()
        rng = np.random.Generator(np.random.PCG64(batch['noise_seed']))
        for unit in range(max(marks) + 1):
            noise = rng.standard_normal((2 * per_unit, len(ids), 16, 3))
            if unit not in marks:
                continue
            for level, h in enumerate(steps):
                x = saved[level, unit - 1].copy()
                f = ligand[level, unit - 1].copy()
                inc = noise if level == 0 else (noise[::2] + noise[1::2]) / np.sqrt(2)
                targets = {offset * (2 - level): locs for offset, locs in marks[unit].items()}
                for n in range(len(inc) + 1):
                    if n in targets:
                        for loc in targets[n]:
                            state[(level, *loc)][ids] = x[..., [1, 0]]
                    if n < len(inc):
                        f = advance(x, f, cfg['parameters'], cfg['ligand_parameters'], h, inc[n])
                err = max(np.max(abs(x - saved[level, unit])), np.max(abs(f - ligand[level, unit])))
                if not np.isfinite(err) or err > 1e-8:
                    raise ValueError(f'Integer-time checkpoint mismatch {b=} {unit=} {level=} {err=}')
                errors[level] = max(errors[level], err)
        print(f'Verified batch {b + 1}/4', flush=True)
    if sorted(ids_seen) != list(range(24)) or not np.isfinite(state).all() or state.min() < 0:
        raise ValueError('Incomplete snapshots')
    DATA.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(DATA / 'hourly.npz', markers=state, ages=AGES, half_lives=HALF,
                        times=times, dt=steps, errors=errors, units_checked=len(marks)*len(cfg['batches']))


if __name__ == '__main__':
    replay()
