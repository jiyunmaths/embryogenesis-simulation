"""Scan and validate withdrawal times within the early depletion signal."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.integrate import trapezoid

from . import fresh_lineage_depletion_ligand_segments as segments


prior = segments.prior
base, E, source, timing, integrator = segments.base, segments.E, segments.source, segments.timing, segments.integrator
OUT = segments.OUT.with_name('fresh-lineage-ligand-prefix-v1')
PROTOCOL = E.REPO/'docs/fresh_lineage_ligand_prefix_protocol.md'
SPACING = .0025


class Signal:
    def __init__(self, row, cuts):
        self.dt, self.cuts = row['dt'], cuts
        with np.load(prior.OUT/row['signals']['archive']) as archive:
            self.traces = {a: archive[a] for a in archive.files}
        self.offset = dict.fromkeys(self.traces, 0)

    def stages(self, left, right, addresses):
        n = max(1, int(np.ceil((right-left)/self.dt - 1.e-10)))
        dt = (right-left)/n
        times = left+dt*(np.arange(n)[:, None]+np.array([0., .5]))
        data = []
        for a in addresses:
            j = self.offset[a]
            data.append(self.traces[a][j:j+n])
            self.offset[a] += n
        trace = np.stack(data, axis=2)
        np.testing.assert_allclose(trace[..., 0], np.broadcast_to(times[..., None], trace.shape[:-1]),
                                   atol=1.e-12, rtol=0.)
        mask = times[..., None, None] < self.cuts
        return dt, np.where(mask, trace[..., 2, None], trace[..., 1, None])

    def check_end(self):
        if any(self.offset[a] != len(trace) for a, trace in self.traces.items()):
            raise ValueError('Incomplete ligand replay')


def markers(amounts, volumes, chemistry):
    # This classifier reads only N and G. Use the existing rule unchanged.
    padded = np.concatenate((amounts, np.zeros_like(amounts[:1])))
    return base.formation.marker_labels(padded, volumes, chemistry)


def scan(solver, sample, row, cuts):
    mother = row['mother']
    signal = Signal(row, cuts)
    y = sample['amounts'][:2, [sample['addresses'].index(mother)],
                          timing.CUES.index(row['cue']):timing.CUES.index(row['cue'])+1]
    y = y.repeat(len(cuts), axis=-1)
    active = [mother]
    birth = None
    retained = np.ones(len(cuts), dtype=bool)
    c = solver.c
    for i, geom in enumerate(solver.geometry, 1):
        if geom.t[-1] <= sample['time']:
            continue
        left = max(sample['time'], float(geom.t[0]))
        addresses = [solver.names[cell] for cell in geom.ids]
        slots = [addresses.index(a) for a in active]
        knots = np.r_[left, geom.t[geom.t>left]]
        volumes = np.stack([geom.sample(t)[0][slots] for t in knots])
        if len(active) == 2 and birth is None:
            birth = markers(y, volumes[0], c)
        for left, right, va, vb in zip(knots[:-1], knots[1:], volumes[:-1], volumes[1:], strict=True):
            dt, levels = signal.stages(left, right, active)
            v = va[:, None].copy()
            dv = (vb-va)[:, None]/len(levels)
            if len(active) == 2:
                retained &= np.all(markers(y, v[:, 0], c) == -1, axis=1)
            for f0, fm in levels:
                half = y+.5*dt*integrator.marker_derivatives(y, v, f0, c)
                y += dt*integrator.marker_derivatives(half, v+.5*dv, fm, c)
                v += dv
                if len(active) == 2:
                    retained &= np.all(markers(y, v[:, 0], c) == -1, axis=1)
        if i == 63:
            break
        event = solver.events[i]
        after = [solver.names[k] for k in event['ids_after']]
        next_active = [a for a in signal.traces if a in after]
        transfer = np.asarray(event['transfer'])[:, slots]
        kept = [after.index(a) for a in next_active]
        if np.any(transfer.sum(0) != transfer[kept].sum(0)):
            raise ValueError('Target transfer escaped the tracked family')
        y = transfer[kept]@y
        active = next_active
    signal.check_end()
    if birth is None or not np.isfinite(y).all() or y.min() <= 0.:
        raise ValueError('Invalid or incomplete family scan')
    return dict(birth=birth, end=markers(y, volumes[-1], c), passed=retained, amounts=y)


def full(solver, sample, row, cuts):
    signal = Signal(row, cuts)
    mother = row['mother']
    daughters = [mother+'0', mother+'1']
    kept = [j for j, a in enumerate(sample['addresses']) if a not in row['removed']]
    cue = timing.CUES.index(row['cue'])
    initial = sample['amounts'][:, kept, cue:cue+1].repeat(len(cuts), axis=-1)
    retained = np.ones(len(cuts), dtype=bool)
    end_amounts = None

    def step(left, right, addresses, *args):
        nonlocal end_amounts
        active = [a for a in signal.traces if a in addresses]
        slots = [addresses.index(a) for a in active]
        _, levels = signal.stages(left, right, active)

        def record(y, volumes, time):
            nonlocal end_amounts
            selected = y[:2, slots]
            retained[:] &= np.all(markers(selected, volumes[slots], solver.c) == -1, axis=1)
            end_amounts = selected

        post_birth = mother not in active
        if post_birth:
            record(args[0], args[1], left)
        return integrator.advance(*args, ligand_replay=(slots, levels),
                                  dose_observer=record if post_birth else None, start_time=left)

    result = solver.run(sample['time'], initial, tuple(row['removed']), stepper=step)
    signal.check_end()
    return dict(birth=np.stack([result['births'][mother][a] for a in daughters], axis=1),
                end=np.stack([result['labels'][a] for a in daughters], axis=1),
                passed=retained, amounts=end_amounts, budget=result['budget'])


def run(job):
    rows, crossover, reconnect = job
    start = rows[0]['time']
    cuts = np.r_[np.arange(start, crossover, SPACING), crossover]
    reduced = []
    setups = []
    for row in rows:
        solver, snapshots, _ = base.reference(row['history'], row['dt'], reconnect)
        sample = snapshots[round(start/source.DT)]
        setups.append((solver, sample, row))
        reduced.append(scan(solver, sample, row, cuts))
    passes = np.stack([r['passed'] for r in reduced])
    if np.any(passes[:, 0]) or not np.all(passes[:, -1]):
        raise ValueError('Zero or full early exposure control failed')
    first = int(np.flatnonzero(passes.all(0))[0])
    indices = np.unique([0, first-1, first, len(cuts)-1, *np.argmax(passes, axis=1)])
    audits = []
    for setup, expected in zip(setups, reduced, strict=True):
        check = full(*setup, cuts[indices])
        for key in ('birth', 'end', 'passed'):
            np.testing.assert_array_equal(check[key], expected[key][indices])
        target = expected['amounts'][..., indices]
        np.testing.assert_allclose(check['amounts'], target, rtol=1.e-12, atol=1.e-12)
        audits.append(dict(dt=setup[2]['dt'], budget=check['budget'],
                           max_endpoint_marker_amount_error=float(abs(check['amounts']-target).max())))
    row = rows[-1]
    with np.load(prior.OUT/row['signals']['archive']) as archive:
        t, one, two = archive[row['mother']].reshape(-1, 3).T
    excess = np.maximum(two-one, 0.)

    def area(end):
        mask = t < end
        return trapezoid(np.r_[excess[mask], np.interp(end, t, excess)], np.r_[t[mask], end])

    result = dict(history=row['history'], cue=row['cue'], mother=row['mother'],
                  removal=start, crossover=crossover, times=cuts, dts=[r['dt'] for r in rows],
                  passed=passes, birth=[r['birth'] for r in reduced], end=[r['end'] for r in reduced],
                  earliest_per_step=cuts[np.argmax(passes, axis=1)], first_confirmed=cuts[first],
                  preceding_tested=cuts[first-1], fraction_of_early_time=(cuts[first]-start)/(crossover-start),
                  fraction_of_ligand_excess=area(cuts[first])/area(crossover),
                  validated=cuts[indices], audits=audits)
    E.write_json(OUT/f"h{row['history']}-{row['mother']}.json", result)
    print(row['mother'], 'first confirmed', cuts[first]-start, 'preceding', cuts[first-1]-start, flush=True)
    return result


def main():
    OUT.mkdir(exist_ok=True)
    comparison = prior.OUT/'comparison.json'
    segments_file = segments.OUT/'comparison.json'
    splits = {r['mother']: r['crossover'] for r in E.R.read(segments_file)['runs']}
    reconnect_file = timing.OUT/'comparison.json'
    reconnect = E.R.read(reconnect_file)['earliest_tick']
    rows = E.R.read(comparison)['runs']
    jobs = [(sorted([r for r in rows if r['mother'] == a], key=lambda r: -r['dt']), t, reconnect)
            for a, t in splits.items()]
    if len(jobs) != 3 or any([r['dt'] for r in group] != list(timing.STEPS) for group, _, _ in jobs):
        raise ValueError('Expected both chemistry steps for each of three families')
    inputs = [comparison, segments_file, reconnect_file, Path(base.__file__), Path(integrator.__file__)]
    inputs.extend(prior.OUT/r['signals']['archive'] for r in rows)
    E.write_json(OUT/'registration.json', dict(spacing=SPACING, crossovers=splits,
        protocol_sha256=E.sha(PROTOCOL), code_sha256=E.sha(Path(__file__)),
        inputs={str(p): E.sha(p) for p in inputs}))
    with ProcessPoolExecutor(max_workers=len(jobs)) as pool:
        results = list(pool.map(run, jobs))
    E.write_json(OUT/'comparison.json', dict(families=results))


if __name__ == '__main__':
    main()
