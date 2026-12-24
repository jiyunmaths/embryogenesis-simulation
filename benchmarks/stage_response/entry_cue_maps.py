"""Score paired first-cleavage redistributions on the same lineage addresses."""
from collections import Counter
from hashlib import file_digest
from pathlib import Path
import json

import numpy as np

from benchmarks.stage_response import entry_cue as E


ANCHORS = ('last_cleavage', 't24')
LABELS = {1: 'N', -1: 'G', 0: 'I'}


def digest(path):
    with Path(path).open('rb') as stream:
        return file_digest(stream, 'sha256').hexdigest()


def address_map(events, final):
    lineage = {events[0]['parent']: ''}
    for event in events:
        parent = lineage.pop(event['parent'])
        daughters = [parent + bit for bit in '01']
        if event['child_addresses'] != daughters or event['parent_address'] != parent:
            raise ValueError('Broken first-daughter lineage')
        lineage.update(zip(event['children'], daughters, strict=True))
    if lineage != dict(zip(final['ids'], final['addresses'], strict=True)):
        raise ValueError('Terminal lineage map differs from birth records')
    if set(lineage.values()) != {format(i, '05b') for i in range(32)}:
        raise ValueError('Incomplete cohort of 32 homologous descendants')
    return lineage


def cell_map(row, lineage, threshold):
    ids = row['ids']
    if len(ids) != 32 or set(ids) != set(lineage):
        raise ValueError('Unexpected cells at scoring time')
    scores = E.profiles(row['concentrations'], threshold)
    return {lineage[i]: LABELS[int(p)] for i, p in zip(ids, scores, strict=True)}


def counts(vals):
    return {v: sum(x == v for x in vals) for v in LABELS.values()}


def contrast(plus, minus, zero):
    addresses = sorted(zero)
    if set(plus) != set(addresses) or set(minus) != set(addresses):
        raise ValueError('Cue arms have different descendants')
    def bias(scores):
        return E.lineage_bias([{'N': 1, 'I': 0, 'G': -1}[scores[a]] for a in addresses], addresses)
    changes = {a: minus[a] + '>' + plus[a] for a in addresses if plus[a] != minus[a]}
    return dict(zero=counts(zero.values()), plus=counts(plus.values()), minus=counts(minus.values()),
                changed=len(changes), transitions=dict(Counter(changes.values())), addresses=changes,
                plus_vs_zero=sum(plus[a] != zero[a] for a in addresses),
                minus_vs_zero=sum(minus[a] != zero[a] for a in addresses),
                plus_bias=bias(plus), minus_bias=bias(minus), sign_effect=bias(plus)-bias(minus))


def score(arms):
    """arms keyed by history/clock/epsilon/side, each with lineage and both timed samples."""
    rows, cells = [], []
    for h in E.HISTORIES:
        for clock in E.CLOCKS:
            events = E.R.read(E.source(h, clock) / 'mechanical-events.json')
            for eps in E.EPSILONS[1:]:
                runs = [arms.get((h, clock, e, s)) for e, s in ((eps, 1), (eps, -1), (0., 1))]
                if any(run is None for run in runs):
                    continue
                for anchor, time in zip(ANCHORS, (events[-1]['time'], 24.)):
                    for lo, hi in E.THRESHOLDS:
                        maps = []
                        for run in runs:
                            row = run[anchor]
                            if not np.isclose(row['time'], time, rtol=0, atol=1e-12):
                                raise ValueError('Wrong event time at ' + anchor)
                            maps.append(cell_map(row, run['lineage'], (lo, hi)))
                        details = dict(history=h, clock=clock, eps=eps, anchor=anchor, time=time, threshold=f'{lo:g}/{hi:g}')
                        plus, minus, zero = maps
                        rows.append(dict(**details, **contrast(plus, minus, zero)))
                        cells.extend(dict(**details, address=a, plus=plus[a], minus=minus[a], zero=zero[a])
                                     for a in sorted(zero))
    return rows, cells


def from_reference(out):
    arms = {}
    for j in E.jobs():
        if j['method'] != 'BDF':
            continue
        folder = out / 'jobs' / E.key(j)
        if not (folder / 'result.json').exists():
            continue
        result = E.R.read(folder / 'result.json')
        if result['samples_sha256'] != digest(folder / 'samples.json'):
            raise ValueError('Damaged replay ' + E.key(j))
        samples = E.R.read(folder / 'samples.json')
        events = E.R.read(E.source(j['history'], j['clock']) / 'mechanical-events.json')
        lineage = address_map(events, {'ids': result['final_ids'], 'addresses': result['addresses']})
        arms[j['history'], j['clock'], j['eps'], j['side']] = dict(
            lineage=lineage, last_cleavage=result['last_cleavage'], t24=samples[-1])
    return arms


def save(out, name, arms):
    import csv
    rows, cells = score(arms)
    if cells:
        with (out / (name + '-descendants.csv')).open('w', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(cells[0]))
            writer.writeheader()
            writer.writerows(cells)
    E.write_json(out / (name + '-maps.json'), rows)
    return rows
