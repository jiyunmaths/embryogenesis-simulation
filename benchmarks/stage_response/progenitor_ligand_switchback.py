"""Timed withdrawal of the stronger ligand for the same 23 responder cells."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks.stage_response import progenitor_peer_ligand_replay as paired
from embryo.reporting import write_json

parent = paired.parent
check = paired.check
GRID = (0, 1, 2, 4, 6, 8, 10, 12, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60,
        80, 100, 200, 600, 1200, 2000)
RESOLUTION = .25
END = 2600
EXTENDED = 3400
OUT = paired.OUT.with_name('progenitor-ligand-switchback-v1')
NAME = '2026-11-23-progenitor-ligand-switchback'
REVIEW = paired.ROOT/'archive/study-reviews'/NAME
PINS = paired.ROOT/'archive/study-launches'/NAME/'registration_pins.json'


@dataclass
class Source:
    sol: object
    tag_index: int

    def ligand(self, t):
        return self.sol(t)[-3]

    def tag(self, t):
        i = 4*self.tag_index
        return self.sol(t)[i:i+4]


def source(data, row, roster, x, gains, level, folder, manifest, times, expected_ligand):
    spec = next(v for v in manifest['specs'] if v['arm'] == data['arm'] and v['focal'] == row['focal'])
    check(spec['tissue'] == data['tissue'] and spec['choice'] == 0, 'source mapping')
    tissue = manifest['tissues'][spec['tissue']]
    check(np.array_equal(tissue['ids'], roster), 'source roster')
    ids = parent.operations(roster, manifest['targets'])['G']
    clock, archived = paired.read_tissue(folder, spec['tissue'], tissue)
    check(np.array_equal(clock, times) and clock[-1] == END, 'source horizon')
    pool = parent.prev.ArrayPool([parent.model.make_cell(gains[i]) for i in ids], gains[ids],
                                 parent.model.params(), parent.model.ligand())
    start = np.r_[x[ids].ravel(), level, 0., 0.]
    check(np.array_equal(start, archived['G'][0]), 'source initial state')
    sol = solve_ivp(pool.rhs, (0., EXTENDED), start, method='BDF', jac=pool.jac, dense_output=True,
                    rtol=2e-12, atol=2e-14, max_step=5.)
    check(sol.success, sol.message)
    full = sol.sol(np.arange(0., EXTENDED+1, 5.)).T
    saved = full[:len(clock)]
    balance = pool.n*(full[:, -3]-level)-full[:, -2]+full[:, -1]
    errors = dict(archive=paired.max_error(saved[:, :-2], archived['G'][:, :-2], pool.units),
                  ligand=paired.max_error(saved[:, -3], expected_ligand, pool.units[-1]),
                  budget=float(abs(balance).max()/max(1., pool.n*level)),
                  bounds=paired.physical_excursion(full[:, :-2], np.maximum(start[:-2], pool.units)))
    check(errors['archive'] <= 1e-6 and errors['ligand'] <= 1e-6 and
          max(errors['budget'], errors['bounds']) <= 1e-9, 'source reproduction')
    return Source(sol.sol, list(ids).index(row['focal'])), errors


def marker_entry(t, y):
    return min(y[0]/2.202-.8, .1-y[1]/1.856)


marker_entry.direction = 1


def integrate(cell, src, span, start, method, events=None):
    alternate = method == 'Radau'
    result = solve_ivp(lambda t, y: cell.rhs(y, src.ligand(t)), span, start, method=method,
                       jac=lambda t, y: cell.jacobian(y, src.ligand(t)), dense_output=True,
                       events=events, rtol=5e-13 if alternate else 2e-12,
                       atol=5e-15 if alternate else 2e-14, max_step=5. if alternate else 10.)
    check(result.success, result.message)
    return result


def sample_path(prefix, tail, switch, times):
    before = times <= switch
    result = np.empty((len(times), 4))
    if before.any():
        result[before] = prefix(times[before]).T
    if (~before).any():
        result[~before] = tail(times[~before]).T
    return result


def settled(cell, src, times, states):
    label = paired.classify(states[-1]).item()
    for end in (times[-1]-200, times[-1]):
        mask = (times >= end-100) & (times <= end)
        section = states[mask]
        rates = [cell.rhs(y, f) for y, f in zip(section, src.ligand(times[mask]))]
        if (not (paired.classify(section) == label).all() or
                np.max(np.ptp(section, axis=0)/cell.upper_bounds) > 1e-6 or
                np.max(np.abs(rates)/cell.upper_bounds) > 1e-6):
            return False
    return True


def refine(times, evaluate, resolution=RESOLUTION):
    """Return all sampled G/non-G changes, including changes back to non-G."""
    ordered = sorted(set(times))
    pending = list(zip(ordered, ordered[1:]))
    brackets = []
    while pending:
        left, right = pending.pop()
        if evaluate(left) == evaluate(right):
            continue
        if right-left <= resolution:
            brackets.append((left, right))
        else:
            mid = (left+right)/2
            pending.extend(((left, mid), (mid, right)))
    return sorted(brackets)


def solve(task):
    folder, row, pair = task
    focal, history, spread = (row[k] for k in ('focal', 'history', 'spread'))
    tag_file = paired.OUT/row['trace']
    check(paired.digest(tag_file) == row['sha256'] and row['qualified'], 'tagged parent file')
    with np.load(tag_file) as saved:
        times = saved['times']
        check(int(saved['focal']) == focal and float(saved['gain']) == row['gain'], 'parent tag ID/gain')
        pos = list(saved['G_ids']).index(focal)
        archive = {s: (saved[f'{s}_G_ligand'], saved[f'{s}_G_receiver'][:, pos])
                   for s in paired.SOURCES}
    check(row['calls']['remove_all']['triple'] == 'CGN' and row['calls']['remove_all']['sham_stable']
          and row['calls']['native']['triple'][1] == 'C', 'prior endpoints')
    parent_folder = parent.OUT/f's{spread}-h{history}'
    manifest = json.loads((parent_folder/'done.json').read_text())
    x, gains, levels, labels = parent.load_spread(spread)
    host = np.arange(16*history, 16*history+16)
    targets = host[labels[host] == 'G'][:2]
    check(row['cell_id'] == focal%16 and gains[focal] == row['gain'] and labels[focal] == 'C'
          and np.array_equal(targets, manifest['targets']['G']), 'matched start and challenge')
    peers = host[(labels[host] == 'C') & (host != focal)]
    check(np.array_equal(peers, row['removed_peers']), 'removed peer IDs')
    sources, errors = {}, {}
    for name, ids in zip(paired.SOURCES, (host, np.setdiff1d(host, peers))):
        sources[name], errors[name] = source(pair[name], row, ids, x, gains, levels[history],
                                            parent_folder, manifest, times, archive[name][0])
    low, high = (sources[s] for s in paired.SOURCES)
    cell = parent.model.make_cell(gains[focal])
    initial = x[focal]
    sustained = integrate(cell, high, (0., EXTENDED), initial, 'LSODA', events=marker_entry)
    check(len(sustained.t_events[0]) > 0, 'expected sustained marker crossing')
    entry = float(sustained.t_events[0][0])
    cache = {}

    def run_at(switch):
        if switch in cache:
            return cache[switch]['label'] == 'G'
        # None denotes sustained elevated ligand. Every finite pulse has its own
        # original-ligand tail and starts it from the unmodified high-ligand state.
        if switch is None:
            src, split, post = high, np.inf, None
        else:
            src, split = low, switch
            post = integrate(cell, low, (switch, EXTENDED), sustained.sol(switch), 'LSODA').sol
        for end in (END, EXTENDED):
            clock = np.arange(0., end+1, 5.)
            if switch is not None:
                clock = np.union1d(clock, [switch])
            state = sample_path(sustained.sol, post, split, clock)
            is_settled = settled(cell, src, clock, state)
            if is_settled:
                break
        check(np.isfinite(state).all(), 'nonfinite receiver')
        label = str(paired.classify(state[-1]))
        cache[switch] = dict(time=clock, state=state, label=label, settled=bool(is_settled),
                             bound=paired.physical_excursion(state,np.maximum(initial,cell.upper_bounds)))
        return label == 'G'

    for switch in (*GRID, entry, None):
        run_at(switch)
    brackets = refine([*GRID, entry], run_at)
    refs = {0, GRID[-1], None, entry, *(t for pair_ in brackets for t in pair_)}
    ref_checks = []
    for switch in sorted(refs, key=lambda k: np.inf if k is None else k):
        rec = cache[switch]
        clock = rec['time']
        if switch is None:
            src = high
            ref = integrate(cell, high, (0., clock[-1]), initial, 'Radau').sol(clock).T
        else:
            src = low
            alt = integrate(cell, low, (switch, clock[-1]), high.tag(switch), 'Radau')
            ref = sample_path(high.tag, alt.sol, switch, clock)
        error = paired.max_error(ref, rec['state'], cell.upper_bounds)
        agree = str(paired.classify(ref[-1])) == rec['label'] and settled(cell, src, clock, ref)
        ref_checks.append(dict(switch=switch, error=error, agrees=bool(agree),
                               bound=paired.physical_excursion(ref,np.maximum(initial,cell.upper_bounds))))
    for name, switch in (('native', 0), ('remove_all', None)):
        c = cache[switch]
        errors[name]['tag'] = paired.max_error(c['state'][:len(times)], archive[name][1], cell.upper_bounds)
        check(errors[name]['tag'] <= 1e-6 and c['label']==row['calls'][name]['triple'][1],
              'unswitched tagged control')
    name = f"s{spread}-h{history}-cell{focal%16}"
    cases = []
    arrays = {}
    for switch in sorted(cache, key=lambda k: np.inf if k is None else k):
        rec = cache[switch]
        j = len(cases)
        arrays[f't{j}'], arrays[f'x{j}'] = rec['time'], rec['state']
        cases.append(dict(switch=switch, endpoint=rec['label'], stop=rec['time'][-1],
                          settled=rec['settled'], bound=rec['bound'], archive_index=j))
    path = folder/(name+'.npz')
    np.savez_compressed(path, **arrays)
    qualified = (all(c['settled'] and c['bound'] <= 1e-9 for c in cases) and
                 all(r['error'] <= 1e-6 and r['agrees'] and r['bound'] <= 1e-9 for r in ref_checks))
    record = dict(history=history, spread=spread, cell_id=focal%16, focal=focal, gain=gains[focal],
                  first_marker=entry, at_marker=cache[entry]['label'], brackets=brackets,
                  fixed_grid=[cache[t]['label'] for t in GRID], sustained=cache[None]['label'],
                  cases=cases, references=ref_checks, source_errors=errors, qualified=qualified,
                  trace=path.name, sha256=paired.digest(path))
    write_json(folder/(name+'.json'), record)
    return record


def main(folder, workers):
    for file in (PINS, paired.PINS, parent.PINS):
        for name, digest in json.loads(file.read_text())['files'].items():
            check(paired.digest(paired.ROOT/name) == digest, 'changed registration file '+name)
    check(json.loads((paired.REVIEW/'result.json').read_text())['qualified'], 'parent qualification')
    rows = json.loads((paired.REVIEW/'cells.json').read_text())
    def key(row):
        return (row['spread'], row['history'], row['focal'])
    pairs = {key(pair['native']): pair for pair in paired.cohort()}
    check(len(rows) == len(pairs) == 23 and set(map(key,rows)) == pairs.keys(), 'original tag inventory')
    folder.mkdir(parents=True, exist_ok=False)
    completed = []
    with ProcessPoolExecutor(workers) as pool:
        futures = [pool.submit(solve, (folder, row, pairs[key(row)])) for row in rows]
        for job in as_completed(futures):
            completed.append(job.result())
            write_json(folder/'progress.json', {'cells':len(completed)})
    completed.sort(key=lambda r:(r['history'], r['spread'], r['cell_id']))
    result = dict(cells=len(completed), histories=len({r['history'] for r in completed}),
                  qualified=all(r['qualified'] for r in completed),
                  grid=GRID, G_by_time=[sum(r['fixed_grid'][i]=='G' for r in completed) for i in range(len(GRID))],
                  at_first_marker=dict(Counter(r['at_marker'] for r in completed)),
                  sustained_G=sum(r['sustained']=='G' for r in completed),
                  trajectories=sum(len(r['cases']) for r in completed),
                  reference_count=sum(len(r['references']) for r in completed),
                  maximum_reference_error=max(x['error'] for r in completed for x in r['references']),
                  registration_sha256=paired.digest(PINS))
    write_json(folder/'result.json', result)
    REVIEW.mkdir(parents=True, exist_ok=True)
    write_json(REVIEW/'cells.json', completed)
    write_json(REVIEW/'result.json', result)
    check(result['qualified'], 'unqualified comparisons, inspect per-cell checks')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUT)
    parser.add_argument('--workers', type=int, default=8)
    args = parser.parse_args()
    main(args.output, args.workers)
