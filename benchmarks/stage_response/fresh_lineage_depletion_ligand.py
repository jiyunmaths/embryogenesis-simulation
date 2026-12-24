"""Replay the ligand seen by three additional mothers recruited by G-high loss."""
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np

from . import fresh_lineage_double_depletion as depletion
from . import zygote_single_cell_pulse as integrator


base, E, source, timing = depletion.base, depletion.E, depletion.source, depletion.timing
OUT = depletion.OUT.with_name('fresh-lineage-depletion-ligand-v1')
PROTOCOL = E.REPO/'docs/fresh_lineage_depletion_ligand_protocol.md'


def run(job):
    history, dt, cue, bit, mother, reconnect = job
    prior = E.R.read(depletion.OUT/f'h{history}-{dt:g}.json')
    row, = (r for r in prior['rows'] if (r['cue'], r['lineage'], r['arm']) == (cue, bit, 'G_high'))
    solver, snapshots, _ = base.reference(history, dt, reconnect)
    sample = snapshots[row['tick']]
    cue_index = timing.CUES.index(cue)
    if mother not in row['intermediate'] or mother in row['targets']:
        raise ValueError('Invalid intermediate mother')
    family = (mother, mother+'0', mother+'1')
    traces = {}
    family_states = {mode: {} for mode in ('one', 'two', 'replay')}
    differences = dict(self_replay_max_abs_ligand=0., max_abs_two_minus_one=0.,
                       integrated_two_minus_one=0., family_time=0.)

    def target_step(mode, left, right, addresses, *args):
        y, vb = args[0], args[2]
        active = tuple(a for a in family if a in addresses)
        slots = [addresses.index(a) for a in active]
        key = (left, right, active)
        stages = []

        def observe(f, midpoint):
            stages.append(np.stack((f[slots], midpoint[slots])))

        if mode == 'replay':
            # In each substep column 0 receives the two-cell donor as a self-control,
            # while column 1 receives the one-cell donor at the same lineage address.
            levels = np.concatenate((traces[key]['two'], traces[key]['one']), axis=-1)
            budget = integrator.advance(*args, ligand_observer=observe, ligand_replay=(slots, levels))
            actual = np.array(stages)
            error = np.max(abs(actual[..., :1]-traces[key]['two']))
            differences['self_replay_max_abs_ligand'] = max(differences['self_replay_max_abs_ligand'], error)
            delta = levels[:, 1, :, 0]-levels[:, 1, :, 1]
            differences['max_abs_two_minus_one'] = max(differences['max_abs_two_minus_one'], np.max(abs(delta)))
            differences['integrated_two_minus_one'] += delta.mean(axis=0).sum()*(right-left)
            differences['family_time'] += len(active)*(right-left)
        else:
            budget = integrator.advance(*args, ligand_observer=observe)
            values = np.array(stages)
            if not np.isfinite(values).all() or values.min() <= 0.:
                raise FloatingPointError('Invalid donor signal')
            traces.setdefault(key, {})[mode] = values
        markers = base.formation.marker_labels(y[:, slots], vb[slots], solver.c)
        scale = np.stack((vb[slots], vb[slots], solver.c['eta']*vb[slots]))
        for j, address in enumerate(active):
            family_states[mode][address] = dict(time=right, labels=markers[:, j],
                                                concentrations=y[:, slots[j]]/scale[:, j, None])
        return budget

    def solve(mode, count, variants=1):
        removed = tuple(row['targets'][:count])
        kept = [j for j, a in enumerate(sample['addresses']) if a not in removed]
        initial = sample['amounts'][:, kept, cue_index:cue_index+1].repeat(variants, axis=-1)

        def step(*args):
            return target_step(mode, *args)

        return solver.run(sample['time'], initial, removed, stepper=step)

    one = solve('one', 1)
    two = solve('two', 2)
    replay = solve('replay', 2, 2)

    def score(result, mode, column):
        birth = [int(result['births'][mother][a][column]) for a in family[1:]]
        end = [int(result['labels'][a][column]) for a in family[1:]]
        readout = {a: dict(time=entry['time'], label=int(entry['labels'][column]),
                            concentrations=entry['concentrations'][:, column])
                   for a, entry in family_states[mode].items()}
        return dict(birth=birth, end=end, family=readout,
                    persistent_g_high=birth == end == [-1, -1])

    arms = dict(one=score(one, 'one', 0), two=score(two, 'two', 0),
                self_replay=score(replay, 'replay', 0), one_cell_signal=score(replay, 'replay', 1))
    for dose, name, result in (('1', 'one', one), ('2', 'two', two)):
        ref = row['doses'][dose]
        labels = {a: int(v[0]) for a, v in result['labels'].items()}
        if labels != ref['survivor_labels'] or any(
                arms[name][k] != ref['resolved_intermediate_families'][mother][k] for k in ('birth', 'end')):
            raise ValueError('Native removal replay disagrees with the original run')
    if (differences['self_replay_max_abs_ligand'] > 1.e-11
            or any(two['labels'][a][0] != replay['labels'][a][0] for a in two['labels'])
            or any(arms['two'][k] != arms['self_replay'][k] for k in ('birth', 'end'))):
        raise ValueError('Self-replay did not reproduce native two-cell removal')

    # Save the actual signal at both solver stages for each live family member.
    fragments = {a: [] for a in family}
    for (left, right, active), records in traces.items():
        n = len(records['one'])
        times = left + (right-left)/n * (np.arange(n)[:, None]+np.array([0., .5]))
        for j, address in enumerate(active):
            fragments[address].append(np.stack((times, records['one'][:, :, j, 0],
                                                records['two'][:, :, j, 0]), axis=-1))
    key = f'h{history}-{cue}-l{bit}-{dt:g}'
    np.savez_compressed(OUT/f'{key}-signals.npz',
                        **{a: np.concatenate(parts) for a, parts in fragments.items()})
    result = dict(history=history, dt=dt, cue=cue, lineage=bit, mother=mother,
                  time=sample['time'], removed=row['targets'], arms=arms,
                  signals=dict(archive=f'{key}-signals.npz', columns=['time', 'one', 'two'], **differences),
                  budget=max(one['budget'], two['budget'], replay['budget']))
    E.write_json(OUT/f'{key}.json', result)
    print(history, cue, mother, dt, arms['one_cell_signal']['birth'], arms['one_cell_signal']['end'], flush=True)
    return result


def main():
    OUT.mkdir(exist_ok=True)
    comparison = depletion.OUT/'comparison.json'
    histories = E.R.read(comparison)['histories']
    reconnect = E.R.read(timing.OUT/'comparison.json')['earliest_tick']
    cases = []
    for h, history in histories.items():
        for row in history['rows']:
            if row['arm'] != 'G_high':
                continue
            one, two = (row['doses'][str(k)]['recruited_mothers'] for k in (1, 2))
            cases.extend((int(h), row['cue'], row['lineage'], a) for a in two if a not in one)
    if len(cases) != 3:
        raise ValueError('Expected the three additional G-high responses')
    jobs = [(h, dt, cue, bit, mother, reconnect)
            for (h, cue, bit, mother), dt in product(cases, timing.STEPS)]
    inputs = [comparison, depletion.OUT/'registration.json', Path(base.__file__),
              Path(integrator.__file__), timing.OUT/'comparison.json']
    inputs.extend(sorted({depletion.OUT/f'h{h}-{dt:g}.json' for h, dt, *_ in jobs}))
    E.write_json(OUT/'registration.json', dict(cases=jobs, protocol_sha256=E.sha(PROTOCOL),
        code_sha256=E.sha(Path(__file__)), inputs={str(p): E.sha(p) for p in inputs}))
    with ProcessPoolExecutor(max_workers=len(jobs)) as pool:
        results = list(pool.map(run, jobs))
    for coarse, fine in zip(results[::2], results[1::2], strict=True):
        for arm in fine['arms']:
            a, b = (r['arms'][arm] for r in (coarse, fine))
            if (a['birth'] != b['birth'] or a['end'] != b['end']
                    or a['family'][fine['mother']]['label'] != b['family'][fine['mother']]['label']):
                raise ValueError('Family scores disagree across chemistry steps')
    E.write_json(OUT/'comparison.json', dict(runs=results, timestep_agreement=True))


if __name__ == '__main__':
    main()
