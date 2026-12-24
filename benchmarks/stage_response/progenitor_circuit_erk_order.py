"""Compare the frozen intact progenitor circuit with the experimental ERK rank statistic."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from embryo.noise_formation import activity_bands, cell_terms, ligand_production
from embryo.progenitor_formation import production_bounds


ROOT = Path(__file__).resolve().parents[2]
BASE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
PARENT = BASE / 'progenitor-formation-v1'
DATA = BASE / 'progenitor-circuit-erk-order-v1'
REVIEW = ROOT / 'archive/study-reviews/2026-11-23-progenitor-circuit-erk-order'
EXPERIMENT = ROOT / 'archive/study-reviews/2026-11-23-progenitor-erk-rank-endpoint/predictions.json'
AGES = (10, 50, 150)
HALF = (2.3, .5, 6.)
SPREAD = (0., .25, .75)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def windows(rng, ids, dt, stop, ages=AGES):
    """Advance the parent PCG64 normal stream, retaining the requested three-unit windows."""
    cursor = 0
    n = round(3 / dt)
    for age in ages:
        target = round(min(age, stop) / dt)
        if target < cursor:
            raise ValueError('Replay windows must be ordered and nonoverlapping')
        while cursor < target:
            take = min(512, target - cursor)
            rng.standard_normal((take, len(ids), 16, 3))
            cursor += take
        if age >= stop:
            yield age, None
        else:
            if age + 3 > stop:
                raise ValueError('Replay window crosses noise withdrawal')
            increments = rng.standard_normal((n, len(ids), 16, 3))
            cursor += n
            yield age, increments


def advance(x, f, p, ligand, dt, noise):
    # Same updates as the parent Ensemble.step, restricted to its shared-pool arm.
    pg, dg, pn, dn, pr, dr, de = cell_terms(p, *np.moveaxis(x, -1, 0), f)
    q = ligand_production(ligand, x[..., 1]).mean(axis=-1, keepdims=True)
    f = f + dt * (q - ligand['kdf'] * f)
    for j, (prod, loss) in enumerate(((pg, dg), (pn, dn), (pr, dr))):
        x[..., j] += dt * (prod - loss)
        if noise is not None:
            x[..., j] += np.sqrt(dt * (prod + loss) * .01) * noise[..., j]
    x[..., 3] += dt * de
    np.maximum(x, 0., out=x)
    np.minimum(x[..., 3], 1., out=x[..., 3])
    return f


def snapshots(out):
    manifest = PARENT / 'manifest.json'
    if sha(manifest) != '5f320327fa779671396c4f7427b6b31fefdef2d3516c2e07cef8f168ac5ff114':
        raise ValueError('Parent manifest mismatch')
    entries = json.loads(manifest.read_text())['files']
    reg = PARENT / 'registration.json'
    if sha(reg) != sha(ROOT / 'docs/progenitor_formation_protocol.json'):
        raise ValueError('Parent configuration mismatch')
    cfg = json.loads(reg.read_text())
    dt = cfg['fine_step']
    steps = (dt, 2*dt)
    if (dt != .00125 or cfg['omega_levels'][2] != 100 or cfg['contexts'][0] != 'shared'
            or tuple(cfg['initial_amplitudes']) != SPREAD or cfg['parameters']['kdn'] != 1.):
        raise ValueError('Parent arm or clock mismatch')
    lags = np.rint((115/60) * np.log(2) / np.asarray(HALF) / steps[1]) * steps[1]
    times = np.r_[0., lags]
    state = np.full((2, len(AGES), len(times), 3, 24, 16, 4), np.nan)
    lig = np.full(state.shape[:-1], np.nan)
    max_error = np.zeros(2)
    roster = []
    for b, batch in enumerate(cfg['batches']):
        ids = batch['ids']
        path = PARENT / f'batch-{b}.npz'
        if sha(path) != entries[path.name]['sha256']:
            raise ValueError(f'Changed parent arrays in {path}')
        with np.load(path) as data:
            if not np.array_equal(data['dt'], steps) or list(data['ids']) != ids:
                raise ValueError('Unexpected numerical levels or batch roster')
            saved = data['state'][:, :, :, 2, 0]
            ligands = data['ligand'][:, :, :, 2, 0]
            clock = data['times']
        if not np.array_equal(clock, np.arange(1, 201)):
            raise ValueError('Unexpected parent sampling clock')
        roster.extend(ids)
        rng = np.random.Generator(np.random.PCG64(batch['noise_seed']))
        for ai, (age, increments) in enumerate(windows(rng, ids, dt, cfg['noise_stop'])):
            for level, h in enumerate(steps):
                x = saved[level, age-1].copy()
                f = ligands[level, age-1].copy()
                noise = increments
                if noise is not None and level == 1:
                    noise = (increments[::2] + increments[1::2]) / np.sqrt(2)
                marks = {round(t / h): j for j, t in enumerate(times)}
                for n in range(round(3 / h) + 1):
                    if n:
                        f = advance(x, f, cfg['parameters'], cfg['ligand_parameters'], h,
                                    None if noise is None else noise[n-1])
                    if n in marks:
                        dest = state[level, ai, marks[n]]
                        dest[:, ids] = x
                        lig[level, ai, marks[n]][:, ids] = f
                    if n == round(1/h) or n == round(3/h):
                        index = age + round(n*h) - 1
                        err = max(np.max(abs(x-saved[level, index])), np.max(abs(f-ligands[level, index])))
                        if not np.isfinite(err) or err > 1e-8:
                            raise ValueError(f'Parent replay mismatch in batch {b}, age {age}, lag {n*h}: {err}')
                        max_error[level] = max(max_error[level], err)
    if (sorted(roster) != list(range(24)) or not np.isfinite(state).all() or not np.isfinite(lig).all()
            or state.min() < 0 or state[..., 3].max() > 1 or lig.min() < 0):
        raise ValueError('Incomplete or nonphysical snapshot')
    out.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out / 'snapshots.npz', state=state, ligand=lig, times=times, ages=AGES,
                        half_lives=HALF, dt=steps, ids=np.arange(24), spread=SPREAD,
                        max_replay_error=max_error, bounds=production_bounds(cfg['parameters']))


def pair_counts(erk, end, start=None, subset='all'):
    g = np.flatnonzero(end == 1)
    n = np.flatnonzero(end == 0)
    diff = erk[g, None] - erk[n]
    if subset != 'all':
        already = (start[g, None] == 1) & (start[n] == 0)
        if subset == 'both_coexpressing':
            mask = (start[g, None] == 2) & (start[n] == 2)
        elif subset == 'already':
            mask = already
        elif subset == 'new':
            mask = ~already
        else:
            raise ValueError(subset)
        diff = diff[mask]
    return dict(wins=int((diff > 0).sum()), ties=int((diff == 0).sum()), pairs=diff.size,
                score=float(((diff > 0) + .5*(diff == 0)).mean()) if diff.size else None)


def summary(rows):
    values = [r['score'] for r in rows if r['score'] is not None]
    return dict(units=len(rows), informative=len(values), pairs=sum(r['pairs'] for r in rows),
                ties=sum(r['ties'] for r in rows), mean=float(np.mean(values)) if values else None)


def experimental_pairs():
    if sha(EXPERIMENT) != 'ab68fef46bca5008371dad48d232d32e608f83315f6c846cec6f24e8bfd480e7':
        raise ValueError('Experimental dataset changed')
    scored = json.loads(EXPERIMENT.read_text())['primary']
    rows = []
    for fold in scored['folds']:
        cells = [r for r in scored['predictions'] if r['embryo'] == fold['embryo']]
        erk = np.array([r['rank'] for r in cells])
        end = np.array([{'EPI': 0, 'PrE': 1, 'DP': 2}[r['truth']] for r in cells])
        row = pair_counts(erk, end)
        if row['score'] != fold['prerepi']:
            raise ValueError('Experimental score differs from original fold')
        rows.append(dict(embryo=fold['embryo'], stage=fold['stage'], **row))
    return rows


def marker_classes(x, bounds, rule):
    if rule == 'strict':
        return activity_bands(x[..., 0], x[..., 1], bounds)
    g, n = x[..., 0] / bounds[0], x[..., 1] / bounds[1]
    return np.select([(n >= .65) & (g <= .25), (g >= .65) & (n <= .25),
                      (g >= .25) & (n >= .25)], [0, 1, 2], default=3)


def comparisons():
    for level in (0, 1):
        for subset in ('all', 'already', 'new', 'both_coexpressing'):
            yield 50, 2.3, 0., level, 'strict', subset
    for age in (10, 150):
        yield age, 2.3, 0., 0, 'strict', 'all'
    for half in (.5, 6.):
        yield 50, half, 0., 0, 'strict', 'all'
    for spread in (.25, .75):
        yield 50, 2.3, spread, 0, 'strict', 'all'
    yield 50, 2.3, 0., 0, 'wide', 'all'


def score(data, review):
    experiment = experimental_pairs()
    series, unit_rows = {}, {}
    path = data / 'snapshots.npz'
    with np.load(path) as f:
        state, bounds, lags, error = (f[k] for k in ('state', 'bounds', 'times', 'max_replay_error'))
    for age, half, spread, level, rule, subset in comparisons():
        initial, final = state[level, AGES.index(age), [0, HALF.index(half) + 1], SPREAD.index(spread)]
        starts, ends = marker_classes(initial, bounds, rule), marker_classes(final, bounds, rule)
        rows = [dict(history=i, start=a.tolist(), end=b.tolist(), **pair_counts(x[:, 3], b, a, subset))
                for i, (x, a, b) in enumerate(zip(initial, starts, ends, strict=True))]
        key = f'age{age}_H{half}_spread{spread}_level{level}_{rule}_{subset}'
        unit_rows[key] = rows
        series[key] = dict(**summary(rows), endpoint_counts=np.bincount(ends.ravel(), minlength=4).tolist())
    key = 'age50_H2.3_spread0.0_level'
    fine, coarse = (unit_rows[f'{key}{i}_strict_all'] for i in range(2))
    sim = np.array([r['score'] for r in fine if r['pairs']])
    exp = np.array([r['score'] for r in experiment if r['pairs']])
    s, c = summary(fine), summary(coarse)
    enough_units = min(len(sim), len(exp), c['informative']) >= 5
    sim_ci = exp_ci = delta_ci = None
    if enough_units:
        rng = np.random.default_rng(2026112303)
        sim_boot = rng.choice(sim, size=(10000, len(sim))).mean(axis=1)
        exp_boot = rng.choice(exp, size=(10000, len(exp))).mean(axis=1)
        sim_ci, exp_ci, delta_ci = [np.quantile(v, [.025, .975]).tolist()
                                    for v in (sim_boot, exp_boot, sim_boot - exp_boot)]
    num_ok = (enough_units and abs(c['mean'] - s['mean']) <= .025
              and abs(c['informative'] - s['informative']) / len(fine) <= .1)
    paired = np.array([r['end'] for r in fine]) == np.array([r['end'] for r in coarse])
    report = dict(primary=s, experiment=summary(experiment), model_interval=sim_ci,
                  embryo_interval=exp_ci, difference=s['mean']-float(exp.mean()) if sim.size and exp.size else None,
                  difference_interval=delta_ci, numeric_pass=num_ok, informative_gate=enough_units, direction=bool(sim_ci[0]>.5) if num_ok else None,
                  magnitude_discrepancy=bool(delta_ci[0]>0 or delta_ci[1]<0) if num_ok else None,
                  class_agreement=int(paired.sum()), comparisons=paired.size,
                  paired_informative_agreement=sum(bool(a['pairs'])==bool(b['pairs']) for a,b in zip(fine,coarse)),
                  scenario=series, half_lives=HALF, realized_lags=lags[1:].tolist(), max_replay_error=error.tolist(),
                  snapshot_hash=sha(path), protocol_hash=sha(ROOT/'docs/progenitor_circuit_erk_order_protocol.md'),
                  code_hash=sha(Path(__file__)), experiment_hash=sha(EXPERIMENT))
    review.mkdir(parents=True, exist_ok=True)
    for name, obj in [('summary',report), ('unit_scores',dict(circuit=unit_rows, experiment=experiment))]:
        (review / f'{name}.json').write_text(json.dumps(obj, indent=1, allow_nan=False)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='scenario'}, indent=1))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=('replay', 'score'))
    parser.add_argument('--data', type=Path, default=DATA)
    parser.add_argument('--review', type=Path, default=REVIEW)
    args = parser.parse_args()
    if args.action == 'replay':
        snapshots(args.data)
    else:
        score(args.data, args.review)
