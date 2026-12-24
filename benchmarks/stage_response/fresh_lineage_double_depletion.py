"""Compare one- and two-cell losses at a common time in each lineage."""
from concurrent.futures import ProcessPoolExecutor
from itertools import product, repeat
from pathlib import Path

import numpy as np

from . import fresh_lineage_compensation as base


E, source, timing = base.E, base.source, base.timing
OUT = base.OUT.with_name('fresh-lineage-double-depletion-v1')
PROTOCOL = E.REPO/'docs/fresh_lineage_double_depletion_protocol.md'


def select(history, tick, prior):
    coarse, fine = (base.reference(history, dt, tick)[1] for dt in timing.STEPS)
    previous = {(row['cue'], row['lineage']): row for row in prior}
    rows = []
    for cue, bit, arm in product(timing.CUES, ('0', '1'), base.CLASSES):
        i = timing.CUES.index(cue)
        target = base.CLASSES[arm]
        old = previous.get((cue, bit))
        row = dict(cue=cue, lineage=bit, arm=arm, original_tick=old['tick'] if old else None)
        for clock, sample in sorted(fine.items()):
            if old and clock < old['tick']:
                continue
            addresses = sample['addresses']
            slots = [j for j, address in enumerate(addresses) if address.startswith(bit)]
            labels = sample['labels'][i]
            pool = [j for j in slots if labels[j] == target]
            intermediate = sorted(addresses[j] for j in slots if labels[j] == 0)
            if len(pool) < 2 or not intermediate or not np.any(labels[slots] == -target):
                continue
            np.testing.assert_array_equal(addresses, coarse[clock]['addresses'])
            if not np.array_equal(labels[slots], coarse[clock]['labels'][i, slots]):
                continue
            preferred = old['removed'][arm] if old else None
            first = next((j for j in pool if addresses[j] == preferred),
                         min(pool, key=addresses.__getitem__))
            volume = sample['volumes']
            degree = sample['conductance'].sum(axis=1)
            second = min((j for j in pool if j != first), key=lambda j: (
                abs(np.log(volume[j] / volume[first])) + abs(np.log(degree[j] / degree[first])),
                addresses[j]))
            row.update(tick=clock, time=sample['time'], targets=[addresses[first], addresses[second]],
                       intermediate=intermediate, eligible_targets=len(pool))
            break
        rows.append(row)
    return history, rows


def run(case, tick, selections):
    history, dt = case
    solver, snapshots, sham = base.reference(history, dt, tick)
    rows = []
    for choice in selections[history]:
        if 'tick' not in choice:
            continue
        sample = snapshots[choice['tick']]
        arm = choice['arm']
        i = timing.CUES.index(choice['cue'])
        marked = dict(zip(sample['addresses'], sample['labels'][i], strict=True))
        target = base.CLASSES[arm]
        if any(marked[a] != target for a in choice['targets']) or any(
                marked[a] != 0 for a in choice['intermediate']):
            raise ValueError('Selected marker labels changed')
        arms = {}
        for count in (1, 2):
            removed = tuple(choice['targets'][:count])
            kept = [j for j, a in enumerate(sample['addresses']) if a not in removed]
            trajectory = solver.run(sample['time'], sample['amounts'][:, kept, i:i+1], removed)
            score = base.outcome(trajectory, sham, arm, dict(choice, removed={arm: removed}), i)
            score['recruited_mothers'] = [
                a for a, labels in score['resolved_intermediate_families'].items()
                if labels['birth'] == labels['end'] == [target, target]
                and labels['expected_end'] != [target, target]]
            score['absolute_share_error'] = abs(score['shares']['observed'] - score['shares']['sham'])
            score['survivor_labels'] = {a: int(v[0]) for a, v in trajectory['labels'].items()}
            arms[str(count)] = score
        rows.append(dict(choice, doses=arms))
    result = dict(history=history, dt=dt, rows=rows, sham_ligand_budget=sham['budget'])
    E.write_json(OUT/f'h{history}-{dt:g}.json', result)
    print(history, dt, len(rows), 'eligible paired depletions', flush=True)
    return result


def main():
    OUT.mkdir(exist_ok=True)
    comparison = timing.OUT/'comparison.json'
    tick = E.R.read(comparison)['earliest_tick']
    selection = base.OUT/'selection.json'
    prior = E.R.read(selection)
    cases = list(product(source.HISTORIES, timing.STEPS))
    inputs = [comparison, selection, base.OUT/'comparison.json', timing.OUT/'registration.json',
              Path(base.__file__)]
    inputs.extend(timing.OUT/f'h{h}-{dt:g}-{kind}' for h, dt in cases for kind in ('fine.json', 'inputs.npz'))
    E.write_json(OUT/'registration.json', dict(cases=cases, doses=[1, 2], reconnection_tick=tick,
        protocol_sha256=E.sha(PROTOCOL), code_sha256=E.sha(Path(__file__)),
        inputs={str(p): E.sha(p) for p in inputs}))
    with ProcessPoolExecutor(max_workers=len(cases)) as pool:
        selections = dict(pool.map(select, source.HISTORIES, repeat(tick),
                                   (prior[str(h)] for h in source.HISTORIES)))
        E.write_json(OUT/'selection.json', {str(h): rows for h, rows in selections.items()})
        print(sum('tick' in row for rows in selections.values() for row in rows),
              'eligible of 24 lineage-direction combinations', flush=True)
        runs = list(pool.map(run, cases, repeat(tick), repeat(selections)))
    histories = {}
    fields = ('survivor_labels', 'resolved_intermediate_families')
    for coarse, fine in zip(runs[::2], runs[1::2], strict=True):
        differences = []
        for a, b in zip(coarse['rows'], fine['rows'], strict=True):
            for dose, score in b['doses'].items():
                different = [k for k in fields if score[k] != a['doses'][dose][k]]
                if different:
                    differences.append(dict(cue=b['cue'], lineage=b['lineage'], arm=b['arm'],
                                            dose=dose, fields=different))
        histories[str(fine['history'])] = dict(fine, timestep_disagreements=differences)
    E.write_json(OUT/'comparison.json', dict(histories=histories))


if __name__ == '__main__':
    main()
