"""Reset maternal N or G at the earliest confirmed ligand handoff."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from . import fresh_lineage_ligand_prefix as prefix


base, E, source, timing, integrator = prefix.base, prefix.E, prefix.source, prefix.timing, prefix.integrator
OUT = prefix.OUT.with_name('fresh-lineage-ligand-prefix-reset-v1')
PROTOCOL = E.REPO/'docs/fresh_lineage_ligand_prefix_reset_protocol.md'
ARMS = ('one_cell_signal', 'no_reset', 'reset_NANOG', 'reset_GATA6', 'reset_both')
RESETS = {2: (0,), 3: (1,), 4: (0, 1)}


def run(job):
    row, cut, reconnect = job
    history, dt, mother = (row[k] for k in ('history', 'dt', 'mother'))
    daughters = [mother+'0', mother+'1']
    solver, snapshots, _ = base.reference(history, dt, reconnect)
    sample = snapshots[round(row['time']/source.DT)]
    if sample['time'] != row['time']:
        raise ValueError('Removal snapshot changed')
    kept = [j for j, a in enumerate(sample['addresses']) if a not in row['removed']]
    cue = timing.CUES.index(row['cue'])
    initial = sample['amounts'][:, kept, cue:cue+1].repeat(len(ARMS), axis=-1)
    signal = prefix.Signal(row, np.array([row['time'], np.inf]))
    donor = signal.traces[mother].reshape(-1, 3)
    retained = np.ones(len(ARMS), dtype=bool)
    onset = np.full((len(daughters), len(ARMS)), np.nan)
    max_double_reset_error = 0.
    reset = None

    def step(left, right, addresses, y, va, vb, ga, gb, q, u, c, _levels, _duration, max_dt):
        nonlocal reset, max_double_reset_error
        active = [a for a in signal.traces if a in addresses]
        slots = [addresses.index(a) for a in active]
        sub_dt, donors = signal.stages(left, right, active)
        post_birth = mother not in active

        def record(state, volume, t):
            nonlocal max_double_reset_error
            if reset is not None:
                error = abs(state[:2, slots, 0]-state[:2, slots, 4]).max()
                max_double_reset_error = max(max_double_reset_error, float(error))
            if post_birth:
                labels = base.formation.marker_labels(state[:, slots], volume[slots], c).T
                retained[:] &= np.all(labels == -1, axis=0)
                onset[(labels == -1) & np.isnan(onset)] = t
                onset[labels != -1] = np.nan

        def integrate(a, b, ligand, use_prefix, cap=max_dt):
            if b <= a:
                return np.zeros(len(ARMS))
            w0, w1 = (a-left)/(right-left), (b-left)/(right-left)
            av, bv = va+(vb-va)*w0, va+(vb-va)*w1
            ag, bg = ga+(gb-ga)*w0, ga+(gb-ga)*w1
            values = np.repeat(ligand[..., :1], len(ARMS), axis=-1)
            if use_prefix:
                values[..., 1:] = ligand[..., 1:2]
            record(y, av, a)
            return integrator.advance(y, av, bv, ag, bg, q, u, c, None, b-a, cap,
                                      ligand_replay=(slots, values), dose_observer=record,
                                      start_time=a)

        if not left-1.e-12 <= cut < right-1.e-12:
            return integrate(left, right, donors, reset is None)
        if active != [mother] or reset is not None:
            raise ValueError('Expected one reset in the maternal epoch')
        edges = left+sub_dt*np.arange(len(donors)+1)
        edges[-1] = right
        j = int(np.argmin(abs(edges-cut)))
        aligned = abs(edges[j]-cut) < 1.e-12
        if aligned:
            handoff = edges[j]
            budget = integrate(left, handoff, donors[:j], True)
        else:
            j = int(np.searchsorted(edges, cut)-1)
            handoff = cut
            budget = integrate(left, edges[j], donors[:j], True)
            stage_times = [edges[j], .5*(edges[j]+handoff)]
            values = np.stack([np.interp(stage_times, donor[:, 0], f) for f in donor[:, 1:].T], axis=-1)
            budget += integrate(edges[j], handoff, values[None, :, None, :], True)
        slot = slots[0]
        volume = va[slot]+(vb[slot]-va[slot])*(handoff-left)/(right-left)
        before = y[:, slot].copy()
        for column, species in RESETS.items():
            y[list(species), slot, column] = y[list(species), slot, 0]
        after = y[:, slot].copy()
        if not np.array_equal(before[2], after[2]):
            raise ValueError('Marker reset changed ligand amount')
        reset = dict(time=handoff, volume=volume, before=before[:2].T/volume, after=after[:2].T/volume)
        if aligned:
            return budget+integrate(handoff, right, donors[j:], False)
        stage_times = [handoff, .5*(handoff+edges[j+1])]
        values = np.stack([np.interp(stage_times, donor[:, 0], f) for f in donor[:, 1:].T], axis=-1)
        budget += integrate(handoff, edges[j+1], values[None, :, None, :], False)
        return budget+integrate(edges[j+1], right, donors[j+1:], False)

    result = solver.run(sample['time'], initial, tuple(row['removed']), stepper=step)
    signal.check_end()
    if reset is None or max_double_reset_error > 1.e-12:
        raise ValueError('Reset application or double-reset control failed')
    arms = {}
    for col, arm in enumerate(ARMS):
        birth = [int(result['births'][mother][a][col]) for a in daughters]
        end = [int(result['labels'][a][col]) for a in daughters]
        arms[arm] = dict(birth=birth, end=end, passed=bool(retained[col]),
                         sustained_from=[float(t) if np.isfinite(t) else None for t in onset[:, col]])
    if arms['reset_both'] != arms['one_cell_signal']:
        raise ValueError('Double reset did not reproduce the one-cell signal outcomes')
    outcome = dict(history=history, mother=mother, cue=row['cue'], dt=dt, cut=cut, arms=arms, reset=reset,
                   budget=result['budget'], double_reset_error=max_double_reset_error)
    E.write_json(OUT/f'h{history}-{mother}-{dt:g}.json', outcome)
    print(mother, dt, {arm: (x['birth'], x['end'], x['passed']) for arm, x in arms.items()}, flush=True)
    return outcome


def main():
    OUT.mkdir(exist_ok=True)
    cutoff = prefix.OUT/'comparison.json'
    comparison = prefix.prior.OUT/'comparison.json'
    reconnect = timing.OUT/'comparison.json'
    cuts = {r['mother']: r['first_confirmed'] for r in E.R.read(cutoff)['families']}
    rows = E.R.read(comparison)['runs']
    if len(cuts) != 3 or len(rows) != 6:
        raise ValueError('Expected three locked handoffs and two timesteps')
    jobs = [(r, cuts[r['mother']], E.R.read(reconnect)['earliest_tick']) for r in rows]
    inputs = [cutoff, comparison, reconnect, Path(prefix.__file__), Path(base.__file__), Path(integrator.__file__)]
    inputs.extend(prefix.prior.OUT/r['signals']['archive'] for r in rows)
    E.write_json(OUT/'registration.json', dict(cuts=cuts, arms=ARMS,
        protocol_sha256=E.sha(PROTOCOL), code_sha256=E.sha(Path(__file__)),
        inputs={str(p): E.sha(p) for p in inputs}))
    with ProcessPoolExecutor(max_workers=len(jobs)) as pool:
        runs = list(pool.map(run, jobs))
    disagreements = []
    for coarse, fine in zip(runs[::2], runs[1::2], strict=True):
        if coarse['mother'] != fine['mother']:
            raise ValueError('Mismatched timestep runs')
        disagreements.extend([fine['mother'], arm] for arm in ARMS if any(
            coarse['arms'][arm][key] != fine['arms'][arm][key] for key in ('birth', 'end', 'passed')))
    E.write_json(OUT/'comparison.json', dict(runs=runs, disagreements=disagreements))


if __name__ == '__main__':
    main()
