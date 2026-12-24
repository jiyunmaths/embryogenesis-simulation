"""Apply matched cortical tension maps to one 64-cell developmental endpoint."""
import fcntl
import hashlib
import json
from pathlib import Path
import time
import traceback

import numpy as np
import torch

from embryo.fresh_regulatory_assays import observe
from embryo.model import occupancy
from embryo.reporting import write_json
from . import zygote_to_tissue as pilot

ROOT = pilot.ROOT.with_name('zygote-tension-belt-v1')
SOURCE = pilot.ROOT/'zero'/'latest.npz'
PROTOCOL = pilot.E.REPO/'docs/zygote_tension_belt_protocol.md'
ARMS = ('native', 'shuffled', 'uniform', 'belt_a', 'belt_b')
START, RELEASE, END, SAMPLE = 27., 28.5, 30., .075
TOL = .001


def digest(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def frame(first_axis):
    first = np.asarray(first_axis, dtype=float)
    first = first / np.linalg.norm(first)
    a = np.eye(3)[np.argmin(np.abs(first))]
    a -= (a @ first) * first
    a /= np.linalg.norm(a)
    return np.stack((a, np.cross(first, a), first))


def lengths(covariance, basis):
    squared = np.diag(basis @ np.asarray(covariance) @ basis.T)
    if not np.all(np.isfinite(squared) & (squared > 0.)):
        raise ValueError('Invalid projected tissue dimensions')
    return np.sqrt(squared)


def make_maps(native, exposure, centers, origin, basis):
    native, exposure = np.asarray(native), np.asarray(exposure)
    radial = centers - origin
    radial /= np.linalg.norm(radial, axis=1)[:, None]
    exposed = np.argsort(exposure, kind='stable')[-32:]
    groups = exposed.reshape(2, 16)
    mean = np.average(native, weights=exposure)
    maps = dict(native=native, uniform=np.full_like(native, mean))
    weighted = lambda x: np.average(x, weights=exposure)
    rng = np.random.default_rng(1307)
    for _ in range(10000):
        shuffled = native.copy()
        for group in groups:
            shuffled[group] = rng.permutation(native[group])
        if abs(weighted(shuffled)/mean-1) <= TOL:
            break
    else:
        raise ValueError('Unable to exposure-match the shuffle')
    maps['shuffled'] = shuffled
    checks = {}
    for k, arm in enumerate(('belt_a', 'belt_b')):
        latitude = np.abs(radial @ basis[k])
        # Compare the most equatorial and most polar quartiles of the exposed set.
        order = exposed[np.argsort(latitude[exposed], kind='stable')]
        def contrast(values):
            return float((np.mean(values[order[:8]])-np.mean(values[order[-8:]]))/mean)
        ordered = [np.sort(native[g])[::-1] for g in groups]
        best, best_score = None, -np.inf
        rng = np.random.default_rng(1308+k)
        for j in range(3000):
            candidate = native.copy()
            jitter = (j % 10)*.025
            for g, values in zip(groups, ordered, strict=True):
                ranks = np.argsort(latitude[g]+jitter*rng.standard_normal(len(g)))
                candidate[g[ranks]] = values
            if abs(weighted(candidate)/mean-1) <= TOL:
                score = -np.sum(exposure[exposed]*candidate[exposed]*latitude[exposed]**2)
                if score > best_score:
                    best, best_score = candidate, score
        if best is None or contrast(best) <= max(0., contrast(native), contrast(shuffled)):
            raise ValueError(f'No qualified tension belt for {arm}')
        maps[arm] = best
        checks[arm] = {name: contrast(m) for name, m in ((arm,best), ('native',native), ('shuffled',shuffled))}
    for arm in ('shuffled', 'belt_a', 'belt_b'):
        np.testing.assert_array_equal(np.sort(maps[arm]), np.sort(native))
    return maps, checks


def exposed_weights(sim):
    total = torch.zeros_like(sim.phase_carry[0])
    for field, residual in zip(sim.phi, sim.phase_carry, strict=True):
        total += occupancy(field.double()+residual)
    weights = []
    for field, residual in zip(sim.phi, sim.phase_carry, strict=True):
        p = field.double()+residual
        free = 1.-(2.*(total-occupancy(p))).clamp(0., 1.)
        weights.append(float((p*(1.-p)*free).sum()))
    return np.array(weights)


def measure(sim, coordinates):
    row = observe(sim, pilot.E.chemistry())
    tissue, _ = pilot.endpoint_metrics(sim, coordinates)
    quality = sim.audit()
    ref, fine = (np.asarray(row['paths'][str(k)]['concentrations']) for k in (1,2))
    error = float(np.max(abs(np.log(ref/fine))))
    if (quality['max_volume_error'] >= .05 or quality['min_radius'] < 4 or
            not error < .001 or sim.regulatory.max_budget_error >= 1e-8 or
            len(sim.ids) != 64 or sim.host.divisions):
        raise ValueError('Mechanical, chemistry or lineage gate failed')
    return dict(time=sim.time, tissue=tissue, centers=sim.geometry[:,1:4].cpu().numpy(),
                concentrations=fine, volumes=row['volumes'] if 'volumes' in row else sim.regulatory.v.cpu().numpy(),
                budget=sim.regulatory.max_budget_error, log_error=error, boundary=row['boundary_occupancy'],
                quality=quality)


def read(path):
    return json.loads(path.read_text())


def register(path, value):
    if path.exists():
        from embryo.reporting import json_value
        if read(path) != json_value(value):
            raise ValueError(f'Registration mismatch at {path}')
    else:
        write_json(path, value)


def run_arm(arm, setup):
    folder = ROOT/arm
    folder.mkdir(exist_ok=True)
    sim = pilot.TissueWave.restore(SOURCE)
    archived = read(pilot.ROOT/'zero'/'observations'/'115200.json')
    addresses = [sim.addresses[int(i)] for i in sim.ids]
    if sim.time != START or addresses != archived['addresses'] or sim.config.dt != pilot.original.DT:
        raise ValueError('Entry time, clock or addresses do not match')
    coordinates = sim.xyz.cpu().numpy()
    entry = measure(sim, coordinates)
    for value, ref in ((entry['tissue']['covariance'], archived['tissue']['covariance']),
                       (entry['concentrations'], archived['concentrations']), (entry['volumes'], archived['volumes'])):
        np.testing.assert_allclose(value, ref, rtol=1e-9, atol=1e-12)
    native, adhesion, chi, response = sim.coefficients()
    if chi != 0 or sim.feedback_spec['ca'] != .35:
        raise ValueError('Unexpected material inputs')
    if setup is None:
        exposure = exposed_weights(sim)
        axes = frame(read(pilot.ROOT/'cue.json')['axis'])
        maps, checks = make_maps(native.cpu().numpy(), exposure, entry['centers'],
                                np.asarray(entry['tissue']['centroid']), axes)
        setup = dict(addresses=addresses, exposure=exposure, axes=axes, tensions=maps,
                     belt_contrasts=checks, adhesion_response=response.cpu().numpy())
        register(ROOT/'assignments.json', setup)
        setup = read(ROOT/'assignments.json')
    if setup['addresses'] != addresses:
        raise ValueError('Material map and checkpoint use different cell ordering')
    np.testing.assert_array_equal(setup['tensions']['native'], native.cpu().numpy())
    np.testing.assert_array_equal(setup['adhesion_response'], response.cpu().numpy())
    assigned = torch.as_tensor(setup['tensions'][arm], device=sim.device, dtype=native.dtype)
    # Candidate.step reads tension directly and builds its rank-two adhesion from response.
    sim.coefficients = lambda: (assigned, adhesion, chi, response)
    rows = [entry]
    write_json(folder/'progress.json', dict(time=sim.time, phase='forcing'))
    cadence = round(SAMPLE/sim.config.dt)
    release_tick, end_tick = (round(t/sim.config.dt) for t in (RELEASE, END))
    for tick in range(sim.step_number+1, end_tick+1):
        if tick == release_tick+1:
            assigned = native
        sim.step()
        if tick % cadence == 0:
            rows.append(measure(sim, coordinates))
            write_json(folder/'trajectory.json', rows, indent=None)
            write_json(folder/'progress.json', dict(time=sim.time,
                       phase='forcing' if tick<=release_tick else 'release', wall=time.time()))
            print(arm, sim.time, flush=True)
    if len(rows) != 41:
        raise ValueError('Incomplete sampling')
    write_json(folder/'complete.json', dict(samples=len(rows), end=sim.time, max_log_error=max(r['log_error'] for r in rows)))
    return setup


def summarize():
    data = {arm: read(ROOT/arm/'trajectory.json') for arm in ARMS}
    axes = np.array(read(ROOT/'assignments.json')['axes'])
    times = np.arange(41)*SAMPLE+START
    for rows in data.values():
        np.testing.assert_allclose([r['time'] for r in rows], times, rtol=0, atol=1e-12)
    results = {}
    for k, belt in enumerate(('belt_a','belt_b')):
        effects = {}
        for arm, rows in data.items():
            dims = np.stack([lengths(r['tissue']['covariance'], axes) for r in rows])
            width = np.sqrt(np.mean(np.delete(dims,k,axis=1)**2,axis=1))
            effects[arm] = dict(axial=dims[:,k]/dims[0,k]-1., transverse=width/width[0]-1.,
                                ratio=(dims[:,k]/width)/(dims[0,k]/width[0])-1., rms=dims)
        current = effects[belt]
        margins = {arm:current['axial']-effects[arm]['axial'] for arm in ('native','shuffled','uniform')}
        passes = ((current['axial'] >= TOL) & (np.min(list(margins.values()), axis=0) >= TOL)
                  & (current['ratio'] > 0.))
        forced = bool(passes[16:21].all())
        results[belt] = dict(forced=forced, persists=bool(forced and passes[-5:].all()),
                             release_window_pass=bool(passes[-5:].all()), effects=effects,
                             excess_over_controls=margins)
    write_json(ROOT/'comparison.json', dict(history=1307, times=times, belts=results))


@torch.inference_mode()
def main():
    ROOT.mkdir(parents=True, exist_ok=True)
    torch.set_num_threads(1)
    with (ROOT/'runner.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        arm = 'registration'
        try:
            device = torch.cuda.get_device_name()
            if device != 'NVIDIA GeForce GTX 1080 Ti':
                raise ValueError('Use the original pilot GPU model')
            if not read(pilot.ROOT/'comparison.json')['branches']['zero']['audited']:
                raise ValueError('Input chemistry audit incomplete')
            register(ROOT/'registration.json', dict(history=1307, source=str(SOURCE), source_sha256=digest(SOURCE),
                     protocol_sha256=digest(PROTOCOL), code_sha256=digest(Path(__file__)), device=device,
                     arms=ARMS, start=START, release=RELEASE, end=END, dt=pilot.original.DT, sample=SAMPLE))
            setup = read(ROOT/'assignments.json') if (ROOT/'assignments.json').exists() else None
            for arm in ARMS:
                if (ROOT/arm/'complete.json').exists():
                    continue
                write_json(ROOT/'status.json', dict(stage='running', arm=arm, wall=time.time()))
                setup = run_arm(arm, setup)
            summarize()
            write_json(ROOT/'status.json', dict(stage='complete', wall=time.time()))
        except Exception:
            write_json(ROOT/'status.json', dict(stage='failed', arm=arm, traceback=traceback.format_exc()))
            raise


if __name__ == '__main__':
    main()
