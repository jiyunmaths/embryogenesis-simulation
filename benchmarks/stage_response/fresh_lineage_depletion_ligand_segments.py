"""Separate the early and late contributions to depletion-induced recruitment."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from . import fresh_lineage_depletion_ligand as prior


base, E, source, timing, integrator = prior.base, prior.E, prior.source, prior.timing, prior.integrator
OUT = prior.OUT.with_name('fresh-lineage-depletion-ligand-segments-v1')
PROTOCOL = E.REPO/'docs/fresh_lineage_depletion_ligand_segments_protocol.md'
ARMS = ('one_cell_signal', 'early_only', 'late_only', 'both')


def crossing(row):
    with np.load(prior.OUT/row['signals']['archive']) as archive:
        time, one, two = archive[row['mother']].reshape(-1, 3).T
    above = np.flatnonzero(two > one)
    if not len(above) or above[-1] == len(time)-1:
        raise ValueError('Expected a maternal ligand crossover before division')
    j = above[-1]
    return float(np.interp(0., (two-one)[j:j+2][::-1], time[j:j+2][::-1]))


def run(job):
    row, split, reconnect = job
    history, dt, cue, bit, mother = (row[k] for k in ('history', 'dt', 'cue', 'lineage', 'mother'))
    donor_file = prior.OUT/row['signals']['archive']
    daughters = (mother+'0', mother+'1')
    with np.load(donor_file) as archive:
        traces = {a: archive[a] for a in (mother, *daughters)}
    offsets = dict.fromkeys(traces, 0)
    scores = {a: [] for a in daughters}
    self_error = 0.
    solver, snapshots, _ = base.reference(history, dt, reconnect)
    sample = snapshots[round(row['time']/source.DT)]
    if sample['time'] != row['time']:
        raise ValueError('Removal snapshot changed')
    removed = tuple(row['removed'])
    kept = [j for j, a in enumerate(sample['addresses']) if a not in removed]
    cue_index = timing.CUES.index(cue)
    initial = sample['amounts'][:, kept, cue_index:cue_index+1].repeat(len(ARMS), axis=-1)

    def step(left, right, addresses, *args):
        nonlocal self_error
        y, va = args[:2]
        active = [a for a in traces if a in addresses]
        slots = [addresses.index(a) for a in active]
        n = max(1, int(np.ceil((right-left)/dt - 1.e-10)))
        t = left + (right-left)/n * (np.arange(n)[:, None] + np.array([0., .5]))
        stages = []
        for a in active:
            j = offsets[a]
            stages.append(traces[a][j:j+n])
            offsets[a] += n
        stages = np.stack(stages, axis=2)
        np.testing.assert_allclose(stages[..., 0], np.broadcast_to(t[..., None], stages.shape[:-1]),
                                   atol=1.e-12, rtol=0.)
        one, two = stages[..., 1], stages[..., 2]
        early = t[..., None] < split
        levels = np.stack((one, np.where(early, two, one), np.where(early, one, two), two), axis=-1)
        observed = []
        post_birth = mother not in active

        def check(f, fm):
            observed.append(np.stack((f[slots, -1], fm[slots, -1])))

        def record(values, volumes, time):
            marks = base.formation.marker_labels(values[:, slots], volumes[slots], solver.c)
            for a, labels in zip(active, marks.T, strict=True):
                scores[a].append(np.r_[time, labels])

        if post_birth:
            record(y, va, left)
        budget = integrator.advance(*args, ligand_replay=(slots, levels), ligand_observer=check,
                                    dose_observer=record if post_birth else None, start_time=left)
        self_error = max(self_error, float(np.max(abs(np.array(observed)-two))))
        return budget

    result = solver.run(sample['time'], initial, removed, stepper=step)
    if any(offsets[a] != len(trace) for a, trace in traces.items()):
        raise ValueError('Saved trajectory was not fully replayed')
    if self_error > 1.e-11:
        raise ValueError('Full two-cell signal replay changed native target ligand')
    original = E.R.read(prior.depletion.OUT/f'h{history}-{dt:g}.json')
    expected, = (r['doses']['2']['survivor_labels'] for r in original['rows']
                 if (r['cue'], r['lineage'], r['arm']) == (cue, bit, 'G_high'))
    if {a: int(v[-1]) for a, v in result['labels'].items()} != expected:
        raise ValueError('Full two-cell signal replay changed endpoint labels')
    scores = {a: np.array(records) for a, records in scores.items()}
    arms = {}
    for column, arm in enumerate(ARMS):
        birth = [int(result['births'][mother][a][column]) for a in daughters]
        end = [int(result['labels'][a][column]) for a in daughters]
        onset = {}
        for a, start_label, end_label in zip(daughters, birth, end, strict=True):
            time, label = scores[a][:, [0, column+1]].T
            if label[0] != start_label or label[-1] != end_label or abs(time[-1]-source.END) > 1.e-12:
                raise ValueError('Profile trace does not include birth and endpoint')
            outside = np.flatnonzero(label != -1)
            first = outside[-1]+1 if len(outside) else 0
            onset[a] = float(time[first]) if first < len(time) else None
        arms[arm] = dict(birth=birth, end=end, sustained_g_high_since=onset,
                         both_g_high_from_birth=all(np.all(scores[a][:, column+1] == -1) for a in daughters))
    for arm, control in (('one_cell_signal', 'one_cell_signal'), ('both', 'self_replay')):
        if any(arms[arm][k] != row['arms'][control][k] for k in ('birth', 'end')):
            raise ValueError('Full trajectory control changed the saved family scores')

    stem = f'h{history}-{cue}-l{bit}-{dt:g}'
    np.savez_compressed(OUT/f'{stem}-profiles.npz', **scores)
    outcome = dict(history=history, dt=dt, mother=mother, cue=cue, lineage=bit, removal=row['time'],
                   crossover=split, birth_time=float(scores[daughters[0]][0, 0]), arms=arms,
                   trace=f'{stem}-profiles.npz', columns=['time', *ARMS],
                   budget=result['budget'], full_replay_ligand_error=self_error)
    E.write_json(OUT/f'{stem}.json', outcome)
    print(history, mother, dt, {k: (v['birth'], v['end']) for k, v in arms.items()}, flush=True)
    return outcome


def main():
    OUT.mkdir(exist_ok=True)
    comparison = prior.OUT/'comparison.json'
    reconnect_file = timing.OUT/'comparison.json'
    reconnect = E.R.read(reconnect_file)['earliest_tick']
    rows = E.R.read(comparison)['runs']
    splits = {r['mother']: crossing(r) for r in rows if r['dt'] == min(timing.STEPS)}
    if len(splits) != 3 or len(rows) != 6:
        raise ValueError('Expected three families at two chemistry steps')
    jobs = [(r, splits[r['mother']], reconnect) for r in rows]
    inputs = {comparison, reconnect_file, Path(base.__file__), Path(integrator.__file__)}
    inputs.update(prior.OUT/r['signals']['archive'] for r in rows)
    inputs.update(prior.depletion.OUT/f"h{r['history']}-{r['dt']:g}.json" for r in rows)
    E.write_json(OUT/'registration.json', dict(crossovers=splits, arms=ARMS,
        protocol_sha256=E.sha(PROTOCOL), code_sha256=E.sha(Path(__file__)),
        inputs={str(p): E.sha(p) for p in sorted(inputs)}))
    with ProcessPoolExecutor(max_workers=len(jobs)) as pool:
        results = list(pool.map(run, jobs))
    fields = ('birth', 'end', 'both_g_high_from_birth')
    for coarse, fine in zip(results[::2], results[1::2], strict=True):
        if coarse['mother'] != fine['mother'] or any(
                coarse['arms'][arm][k] != fine['arms'][arm][k] for arm in ARMS for k in fields):
            raise ValueError('Family scores disagree across chemistry steps')
    E.write_json(OUT/'comparison.json', dict(runs=results, timestep_agreement=True))


if __name__ == '__main__':
    main()
