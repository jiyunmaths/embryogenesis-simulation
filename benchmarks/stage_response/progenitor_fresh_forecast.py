"""Freeze ligand-only forecasts on new preparations, then score via a separate solver."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
import json
from pathlib import Path
import warnings

from numba import njit
import numpy as np
from scipy.integrate import odeint, ODEintWarning, solve_ivp

from benchmarks.stage_response import progenitor_repair as model
from benchmarks.stage_response.progenitor_erk_shuffle import ArrayPool, operations, valid_window
from benchmarks.stage_response.progenitor_fold_forecast import BASE, LAUNCH, digest, predict, save
from benchmarks.stage_response.progenitor_repair_scoring import classify
from embryo.communication_formation import P_NAMES, L_NAMES, _rates
from embryo.progenitor_formation import initial_profiles

NAME = 'progenitor-fresh-forecast-v1'
SEED = 2026112317
IDS = range(36)
CLOCK = np.arange(2601, dtype=float)


@njit(cache=True)
def formation_block(x, F, dt, noise, active, p, ligand):
    for step in range(len(noise)):
        production = 0.
        for i in range(len(x)):
            birth, loss, erk_rate, secretion = _rates(x[i], F, p, ligand)
            production += secretion
            for j in range(3):
                value = x[i, j] + dt*(birth[j]-loss[j])
                if active:
                    value += np.sqrt(dt*(birth[j]+loss[j])/100.)*noise[step, i, j]
                x[i, j] = max(0., value)
            x[i, 3] = min(1., max(0., x[i, 3]+dt*erk_rate))
        F += dt*(production/len(x)-ligand[4]*F)
    return F


def prepare(history):
    cfg = model.parent_cfg()
    cfg.update(populations=1, initial_amplitudes=[cfg['initial_amplitudes'][history % 3]],
               initial_seed=[SEED, history, 0])
    x = initial_profiles(cfg)['x'][0, 0].copy()
    initial = x.copy()
    F = cfg['initial_ligand']
    p = np.array([cfg['parameters'][k] for k in P_NAMES])
    ligand = np.array([cfg['ligand_parameters'][k] for k in L_NAMES])
    dt = cfg['fine_step']
    rng = np.random.default_rng([SEED, history, 1])
    chunk = 1000
    zeros = np.zeros((chunk, len(x), 3))
    for step in range(0, round(cfg['duration']/dt), chunk):
        active = step < round(cfg['noise_stop']/dt)
        noise = rng.standard_normal(zeros.shape) if active else zeros
        F = formation_block(x, F, dt, noise, active, p, ligand)
    if not np.isfinite(x).all() or not np.isfinite(F) or F < 0:
        raise ValueError('Nonphysical preparation')
    gains = model.X.lognormal(np.random.default_rng([SEED, history, 2]), .1, len(x))
    return initial, np.r_[x.ravel(), F, 0., 0.], gains


def pool_for(gains):
    return ArrayPool([model.make_cell(g) for g in gains], gains, model.params(), model.ligand())


def integrate(pool, y, times, method):
    options = dict(rtol=1e-11, atol=1e-13)
    if method == 'LSODA':
        with warnings.catch_warnings():
            warnings.simplefilter('error', ODEintWarning)
            trace = odeint(pool.rhs, y, times, Dfun=pool.jac, tfirst=True,
                           hmax=10., mxstep=20000, **options)
    else:
        sol = solve_ivp(pool.rhs, (times[0], times[-1]), y, method='Radau',
                        t_eval=times, jac=pool.jac, max_step=15., **options)
        if not sol.success:
            raise RuntimeError(sol.message)
        trace = sol.y.T
    if not np.isfinite(trace).all():
        raise FloatingPointError(method)
    return trace


def quality(pool, trace, start):
    residual = pool.n*(trace[:, -3]-start[-3])-(trace[:, -2]-trace[:, -1])
    scaled = trace[:, :-2]/np.maximum(pool.units, start[:-2])
    return dict(budget=float(np.max(abs(residual))/max(1., abs(pool.n*start[-3]))),
                slack=float(max(0., -scaled.min(), scaled.max()-1.)))


def arm_start(adapted, gains, keep):
    state = adapted[:-3].reshape(-1, 4)
    return pool_for(gains[keep]), np.r_[state[keep].ravel(), adapted[-3], 0., 0.]


def forecast(history, out, duration):
    folder = out/f'h{history:02}'
    folder.mkdir()
    initial, start, gains = prepare(history)
    full = pool_for(gains)
    pre = integrate(full, start, np.arange(0., 601., 5.), 'LSODA')
    adapted = pre[-1]
    labels = classify(adapted[:-3].reshape(-1, 4))
    np.savez_compressed(folder/'preparation.npz', initial=initial, start=start, gains=gains,
                        adapted=adapted, labels=labels)
    counts = {c: int(sum(labels == c)) for c in 'CNGO'}
    rows = []
    for op, keep in operations(labels).items():
        pool, y = arm_start(adapted, gains, keep)
        trace = integrate(pool, y, CLOCK, 'LSODA')
        # Receiver paths are retained only for the subsequent numerical audit.
        np.savez_compressed(folder/f'{op}-donor.npz', keep=keep, ligand=trace[:, -3],
                            trace5=trace[::5], **quality(pool, trace, y))
        for i in np.flatnonzero(labels == 'C'):
            coarse = predict(CLOCK[::5], trace[::5, -3], gains[i], duration)
            fine = predict(CLOCK, trace[:, -3], gains[i], duration)
            rows.append(dict(history=history, op=op, cell=int(i), **coarse,
                             fine={k: fine[k] for k in ('final','ever_N','duration')}))
    return dict(history=history, amplitude=[0.,.25,.75][history%3], counts=counts,
                operations=list(operations(labels)), adaptation=quality(full, pre, start), rows=rows)


def score(history, out):
    folder = out/f'h{history:02}'
    with np.load(folder/'preparation.npz') as data:
        start, gains, adapted_ls, prior = (data[k] for k in ('start','gains','adapted','labels'))
    full = pool_for(gains)
    pre = integrate(full, start, np.arange(0., 601., 5.), 'Radau')
    adapted = pre[-1]
    pre_error = float(max(abs(adapted[:-2]-adapted_ls[:-2])/full.units))
    pre_quality = quality(full, pre, start)
    labels = classify(adapted[:-3].reshape(-1,4))
    roster_matches = np.array_equal(labels, prior)
    results = []
    for op, keep in operations(prior).items():
        pool, y = arm_start(adapted, gains, keep)
        trace = integrate(pool, y, CLOCK[::5], 'Radau')
        with np.load(folder/f'{op}-donor.npz') as donor:
            error = float(np.max(abs(donor['trace5'][:, :-2]-trace[:, :-2])/pool.units))
            keep_ok = op in operations(labels) and np.array_equal(operations(labels)[op], donor['keep'])
            donor_labels = classify(donor['trace5'][-1, :-3].reshape(-1, 4))
            ls_budget, ls_slack = float(donor['budget']), float(donor['slack'])
            ls_windows = all(valid_window(pool, donor['trace5'][a:b]) for a,b in [(460,481),(500,521)])
        truth = classify(trace[-1, :-3].reshape(-1, 4))
        checked = quality(pool, trace, y)
        rad_windows = all(valid_window(pool, trace[a:b]) for a,b in [(460,481),(500,521)])
        max_budget = max(checked['budget'], ls_budget, pre_quality['budget'])
        max_slack = max(checked['slack'], ls_slack, pre_quality['slack'])
        agreed = np.array_equal(truth, donor_labels)
        good = bool(roster_matches and keep_ok and agreed and rad_windows and ls_windows
                    and max(error, pre_error) <= 1e-6 and max(max_budget,max_slack) <= 1e-9)
        np.savez_compressed(folder/f'{op}-reference.npz', trace5=trace, keep=keep)
        results.append(dict(history=history, op=op, ok=good, path_error=error, pre_error=pre_error,
                            same_roster=bool(roster_matches and keep_ok), endpoint_agreement=bool(agreed),
                            budget=max_budget, slack=max_slack, settled=bool(rad_windows and ls_windows),
                            calls={int(cell):str(truth[j]) for j, cell in enumerate(keep) if prior[cell]=='C'}))
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=['forecast','score'])
    parser.add_argument('--out', type=Path, default=BASE/NAME)
    parser.add_argument('--workers', type=int, default=6)
    args = parser.parse_args()
    out = args.out
    pins = json.loads((LAUNCH/'registration_pins.json').read_text())['files']
    if any(digest(model.ROOT / path) != sha for path, sha in pins.items()):
        raise ValueError('Registration changed')
    if args.stage == 'forecast':
        out.mkdir(exist_ok=False)
        duration = json.loads((LAUNCH/'calibration.json').read_text())['duration']
        work = partial(forecast, out=out, duration=duration)
    else:
        seal = json.loads((out/'seal.json').read_text())
        if digest(out/'forecasts.json') != seal['sha256'] or (out/'observations.json').exists():
            raise ValueError('Invalid forecast seal or results already exist')
        work = partial(score, out=out)
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        results = list(executor.map(work, IDS))
    if args.stage == 'forecast':
        save(out/'forecasts.json', results)
        save(out/'seal.json', dict(sha256=digest(out/'forecasts.json'), histories=len(results),
                                   registration_sha256=digest(LAUNCH/'registration_pins.json')))
    else:
        save(out/'observations.json', [arm for hist in results for arm in hist])
    print(args.stage, 'complete for', len(results), 'histories', flush=True)


if __name__ == '__main__':
    main()
