"""Replay both sides of the peer-removal experiment in the same edited tissue."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import gzip
import json
from pathlib import Path
import warnings

import numpy as np
from scipy.integrate import ODEintWarning, odeint, solve_ivp

from benchmarks.stage_response import progenitor_number as parent
from embryo.reporting import write_json

ROOT = parent.ROOT
OUT = parent.OUT.with_name('progenitor-peer-ligand-replay-v1')
REVIEW = ROOT / 'archive/study-reviews/2026-11-23-progenitor-peer-ligand-replay'
PINS = ROOT / 'archive/study-launches/2026-11-23-progenitor-peer-ligand-replay/registration_pins.json'
SOURCES = ('native', 'remove_all')
OPS = parent.OPS
check = parent.check
classify = parent.audit.classify
digest = parent.audit.digest


def cohort():
    pairs = defaultdict(dict)
    with gzip.open(parent.REVIEW / 'focals.jsonl.gz', 'rt') as stream:
        for line in stream:
            row = json.loads(line)
            if row['arm'] in SOURCES:
                key = (row['spread'], row['history'], row['focal'])
                pairs[key][row['arm']] = row
    selected = [pair for pair in pairs.values() if 'remove_all' in pair and
                pair['remove_all']['both'] and not pair['native']['both']]
    check(len(selected) == 23, 'parent responder inventory')
    return selected


def read_tissue(folder, index, tissue):
    clocks, paths = [], {op: [] for op in OPS}
    for i, block in enumerate(tissue['blocks']):
        path = folder / f"p{index}-t{block['end']}.npz"
        check(digest(path) == block['sha256'], 'changed source trajectory')
        with np.load(path) as data:
            left = clocks[-1][-1] if clocks else 0
            check(np.array_equal(data['times'], np.arange(left, block['end']+1, 5.)), 'source clock')
            start = 1 if i else 0
            clocks.append(data['times'][start:])
            for op in OPS:
                if i:
                    check(np.array_equal(data[op][0], paths[op][-1][-1]), 'source restart')
                paths[op].append(data[op][start:])
    return np.concatenate(clocks), {op: np.concatenate(parts) for op, parts in paths.items()}


def response(triple, intact_stable):
    return {'triple': triple, 'sham_stable': bool(intact_stable),
            'G': bool(intact_stable and triple[1] == 'G'),
            'N': bool(intact_stable and triple[2] == 'N'),
            'both': bool(intact_stable and triple[1:] == 'GN')}


def max_error(a, b, scale):
    return float(np.max(np.abs(a-b) / scale))


def physical_excursion(physical, upper):
    scaled = physical / upper
    return max(0., float(-scaled.min()), float(scaled.max()-1))


class ForcedTissue:
    """Evolve the retained cells; the source alone supplies extracellular ligand."""
    def __init__(self, pool, solution):
        self.pool = pool
        self.solution = solution

    def full(self, t, cells):
        return np.r_[cells, self.solution(t)[-3], 0., 0.]

    def rhs(self, t, cells):
        return self.pool.rhs(t, self.full(t, cells))[:-3]

    def jac(self, t, cells):
        return self.pool.jac(t, self.full(t, cells))[:-3, :-3]


def replay(clock, archived, source_ids, receiver_ids, pool, receiver, focal, x, initial_F):
    initial = np.r_[x[source_ids].ravel(), initial_F, 0., 0.]
    check(np.array_equal(initial, archived[0]), 'archived source initial state')
    where = np.searchsorted(source_ids, receiver_ids)
    check(np.array_equal(source_ids[where], receiver_ids), 'ID correspondence')
    cell_index = list(receiver_ids).index(focal)
    interval = (clock[0], clock[-1])
    tol = dict(rtol=2e-12, atol=2e-14, max_step=5.)
    donor = solve_ivp(pool.rhs, interval, initial, method='BDF', dense_output=True,
                      jac=pool.jac, **tol)
    check(donor.success, donor.message)
    simulated = donor.sol(clock).T
    ligand = simulated[:, -3]
    problem = ForcedTissue(receiver, donor.sol)
    with warnings.catch_warnings():
        warnings.simplefilter('error', ODEintWarning)
        forced = odeint(problem.rhs, x[receiver_ids].ravel(), clock, Dfun=problem.jac,
                        tfirst=True, rtol=tol['rtol'], atol=tol['atol'], hmax=5., mxstep=20000)
    physical = forced.reshape(len(clock), receiver.n, 4)
    tagged = physical[:, cell_index]
    cell = receiver.cells[cell_index]

    independent = solve_ivp(lambda t, y: cell.rhs(y, donor.sol(t)[-3]), interval, x[focal],
                            jac=lambda t, y: cell.jacobian(y, donor.sol(t)[-3]),
                            method='Radau', t_eval=clock, **tol)
    check(independent.success and np.array_equal(independent.t, clock), 'tag reference solve')
    check(all(np.isfinite(y).all() for y in (simulated, forced, independent.y)), 'nonfinite path')
    check(np.array_equal(physical[0], x[receiver_ids]), 'recipient initial state')
    saved_cells = archived[:, :-3].reshape(len(clock), pool.n, 4)[:, where]
    labels = classify(tagged)
    reference = classify(independent.y.T)
    saved = classify(saved_cells[:, cell_index])
    tag_checks = all(r[-1] == labels[-1] and (r == 'C').all() == (labels == 'C').all()
                     for r in (reference, saved))
    receiver_full = np.column_stack((forced, ligand, np.zeros((len(clock), 2))))
    velocity = receiver.rhs(0., receiver_full)[:, :-3]
    settled = True
    for end in (clock[-1]-200, clock[-1]):
        idx = (clock >= end-100) & (clock <= end)
        bands = classify(physical[idx])
        settled &= (np.all(bands == bands[-1]) and
                    np.max(np.abs(velocity[idx])/receiver.units[:-1]) <= 1e-6 and
                    np.max(np.ptp(forced[idx], axis=0)/receiver.units[:-1]) <= 1e-6)
    residual = pool.n*(ligand-initial_F)-simulated[:, -2]+simulated[:, -1]
    errors = {
        'source': max_error(simulated[:, :-2], archived[:, :-2], pool.units),
        'ligand': max_error(ligand, archived[:, -3], pool.units[-1]),
        'receiver_vs_archived': max_error(physical, saved_cells, cell.upper_bounds),
        'tag_vs_radau': max_error(tagged, independent.y.T, cell.upper_bounds),
        'budget': float(abs(residual).max()/max(1., pool.n*initial_F)),
        'bounds': max(physical_excursion(simulated[:, :-2], np.maximum(initial[:-2], pool.units)),
                      physical_excursion(physical, np.maximum(x[receiver_ids], cell.upper_bounds)),
                      physical_excursion(independent.y.T, np.maximum(x[focal], cell.upper_bounds))),
    }
    passed = bool(tag_checks and settled and all(v <= (1e-9 if k in ('bounds', 'budget') else 1e-6)
                                                 for k, v in errors.items()))
    return physical, ligand, dict(endpoint=str(labels[-1]), all_DP=bool((labels == 'C').all()),
                                  qualified=passed, settled=bool(settled), same_labels=bool(tag_checks),
                                  errors=errors)


def solve(task):
    out, pair = task
    base = pair['native']
    spread, history, focal = (base[k] for k in ('spread', 'history', 'focal'))
    name = f's{spread}-h{history}'
    folder = parent.OUT / name
    meta = json.loads((folder / 'done.json').read_text())
    check((meta['spread'], meta['history']) == (spread, history), 'parent manifest ID')
    x, gains, levels, labels = parent.load_spread(spread)
    host = np.arange(history*16, history*16+16)
    others = host[(labels[host] == 'C') & (host != focal)]
    check(labels[focal] == 'C' and len(others) > 0, 'eligible tag')
    retained = host[~np.isin(host, others)]
    receivers = parent.operations(retained, meta['targets'])
    for op in 'GN':
        check(np.array_equal(meta['targets'][op], host[labels[host] == op][:2]), 'challenge targets')
    cells = {i: parent.model.make_cell(gains[i]) for i in host}

    def make_pool(ids):
        return parent.prev.ArrayPool([cells[i] for i in ids], gains[ids],
                                     parent.model.params(), parent.model.ligand())

    output, calls, checks = {}, {}, {}
    arrays = {'gain': gains[focal], 'focal': focal}
    for op, ids in receivers.items():
        arrays[op+'_ids'] = ids
    for source, expected_ids in zip(SOURCES, (host, retained)):
        row = pair[source]
        check((row['spread'], row['history'], row['focal'], row['cell_id'], row['erk_gain']) ==
              (spread, history, focal, focal % 16, gains[focal]), 'matched tag and gain')
        tissue_index = row['tissue']
        check(any(v['tissue'] == tissue_index and v['focal'] == focal and v['arm'] == source and
                  v['choice'] == 0 for v in meta['specs']), 'source mapping')
        tissue = meta['tissues'][tissue_index]
        check(np.array_equal(tissue['ids'], expected_ids), 'source roster')
        clock, archived = read_tissue(folder, tissue_index, tissue)
        if 'times' in arrays:
            check(np.array_equal(clock, arrays['times']), 'source duration mismatch')
        arrays['times'] = clock
        checks[source] = {}
        for op, ids in parent.operations(expected_ids, meta['targets']).items():
            rx = receivers[op]
            phys, ligand, item = replay(clock, archived[op], ids, rx, make_pool(ids),
                                        make_pool(rx), focal, x, levels[history])
            arrays[f'{source}_{op}_ligand'] = ligand
            arrays[f'{source}_{op}_receiver'] = phys
            checks[source][op] = item
        outcome = response(''.join(checks[source][op]['endpoint'] for op in OPS),
                           checks[source]['sham']['all_DP'])
        outcome['parent_matches'] = (outcome['triple'] == row['triple'] and
                                     outcome['sham_stable'] == row['stable'])
        calls[source] = outcome
    original, edited = (calls[s] for s in SOURCES)
    mixed = response(edited['triple'][0]+original['triple'][1]+edited['triple'][2], edited['sham_stable'])
    delta = arrays['remove_all_G_ligand'] - arrays['native_G_ligand']
    early = clock <= 100
    output.update(history=history, spread=spread, cell_id=focal % 16, focal=focal, gain=gains[focal],
                  removed_peers=others.tolist(), calls=calls, G_only_original=mixed, checks=checks,
                  G_ligand_difference={'at_100': float(delta[clock == 100].item()),
                                       'mean_0_to_100': float(np.trapezoid(delta[early],clock[early])/100),
                                       'settled': float(delta[-1])})
    output['qualified'] = all(c['parent_matches'] for c in calls.values()) and all(
        c['qualified'] for opmap in checks.values() for c in opmap.values())
    name = f'{name}-cell{focal % 16}'
    path = out / (name+'.npz')
    np.savez_compressed(path, **arrays)
    output['trace'] = path.name
    output['sha256'] = digest(path)
    write_json(out / (name+'.json'), output)
    return output


def summarize(rows):
    def counts(outcomes):
        return {'triples': dict(Counter(r['triple'] for r in outcomes)),
                **{k: sum(r[k] for r in outcomes) for k in ('sham_stable', 'G', 'N', 'both')}}
    contrasts = {}
    for metric in rows[0]['G_ligand_difference']:
        values = np.array([r['G_ligand_difference'][metric] for r in rows])
        contrasts[metric] = dict(positive=int(sum(values > 0)), negative=int(sum(values < 0)),
                                 minimum=values.min(), median=np.median(values), maximum=values.max())
    checks = [item for r in rows for ops in r['checks'].values() for item in ops.values()]
    return {'cells': len(rows), 'histories': len({r['history'] for r in rows}),
            'preparations': len({(r['history'], r['spread']) for r in rows}),
            'qualified': all(r['qualified'] for r in rows),
            'recipient_trajectories': len(checks),
            'verified_trajectories': sum(c['qualified'] for c in checks),
            'calls': {s: counts([r['calls'][s] for r in rows]) for s in SOURCES},
            'G_only_original': counts([r['G_only_original'] for r in rows]),
            'G_ligand_removed_minus_original': contrasts,
            'maxima': {k: max(c['errors'][k] for c in checks) for k in checks[0]['errors']}}


def main(out, workers):
    for fname in (PINS, parent.PINS):
        for path, expected in json.loads(fname.read_text())['files'].items():
            check(digest(ROOT/path) == expected, 'changed input '+path)
    check(json.loads((parent.REVIEW/'result.json').read_text())['qualified'], 'unqualified parent')
    rows = cohort()
    out.mkdir(parents=True, exist_ok=False)
    with ProcessPoolExecutor(workers) as pool:
        results = list(pool.map(solve, [(out, pair) for pair in rows]))
    result = summarize(results)
    result['registration_sha256'] = digest(PINS)
    write_json(out/'result.json', result)
    REVIEW.mkdir(parents=True, exist_ok=True)
    write_json(REVIEW/'cells.json', results)
    write_json(REVIEW/'result.json', result)
    check(result['qualified'], 'one or more comparisons unresolved, see result.json')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUT)
    parser.add_argument('--workers', type=int, default=6)
    args = parser.parse_args()
    main(args.output, args.workers)
