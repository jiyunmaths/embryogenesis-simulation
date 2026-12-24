"""Independent saved-data audit and bounded outcomes for the moving-cue pilot."""
from copy import deepcopy
from datetime import datetime, timezone
from hashlib import file_digest
from itertools import combinations, product
import json
from pathlib import Path
import sys

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))
from embryo.moving_cue_assays import compare, clock_pair
from embryo.moving_cue_reference import VARIANTS
from embryo.regulatory_cue import folds


def _read(path):
    return json.loads(Path(path).read_text())


def _sha(path):
    with Path(path).open('rb') as stream:
        return file_digest(stream, 'sha256').hexdigest()


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _verify(path, expected, pins):
    path = Path(path).resolve()
    actual = _sha(path)
    _require(actual == expected, f'Changed audit input: {path}')
    pins[str(path)] = actual


def _cells(value):
    value = np.asarray(value, float)
    return value[0] if value.ndim == 3 and value.shape[0] == 1 else value


def _budget_error(states, n, initial):
    Q = states[:, 2*n:3*n].sum(1)
    q0 = initial['Q']; R0 = initial['R']
    P, B, U = (states[:, 3*n:3*n+3]-initial['PBU']).T
    R = states[:, -2]; T = states[:, -1]-initial['T']
    total = np.maximum(1., np.maximum(q0+R0, np.maximum(abs(P), abs(B)+abs(U))))
    tissue = np.maximum(1., np.maximum(q0, np.maximum(abs(P), np.maximum(abs(T), abs(B)+abs(U)))))
    return float(np.maximum.reduce((abs(Q+R-q0-R0-P+B+U)/total,
        abs(Q-q0-P+B+U-T)/tissue, abs(R-R0+T)/max(1., R0))).max())


def _reference(folder, source, history, events, config, pins):
    """Rebuild every online comparison and conservation witness from epoch files."""
    result = _read(folder/'result.json'); pins[str((folder/'result.json').resolve())] = _sha(folder/'result.json')
    _require(result['complete'] and result['passed'] and all(result['checks'].values()), f'Failed reference {folder}')
    for path, digest in result['source_sha256'].items():
        _verify(path, digest, pins)
    _require(len(result['files']) == len(events)+1, 'Reference epoch count differs from birth count')
    initial_file = _read(source/'initial-reference.json')
    initial = dict(Q=float(_cells(initial_file['initial_amounts'])[2].sum()),
        PBU=np.asarray(initial_file['initial_budgets'], float), R=float(result['metadata']['initial_reservoir_amount']),
        T=float(initial_file.get('initial_transfer', 0.)))
    if initial['PBU'].shape == (1, 3):
        initial['PBU'] = initial['PBU'][0]
    observations = [(r['time'], r['ids'], _cells(r['paths']['2']['concentrations']), i) for i, r in enumerate(history)]
    for event in events:
        for side in ('before', 'after'):
            v = np.asarray(event['volumes_'+side], float)
            observations.append((event['time'], event['ids_'+side],
                _cells(event['paths']['2'][side])/np.stack((v, v, config['chemistry']['eta']*v)), None))
    matched = set(); rebuilt = deepcopy(history); maximum = 0.; budget = 0.; samples_checked = 0
    with np.load(source/'native-geometry.npz', allow_pickle=False) as geometry:
        for epoch, output in enumerate(result['files']):
            _verify(output['path'], output['sha256'], pins)
            with np.load(output['path'], allow_pickle=False) as data:
                times = data['times']; ids = data['ids'].tolist(); states = data['amount_states']
            n = len(ids); volumes = geometry[f'volumes_{epoch}']
            np.testing.assert_array_equal(times, geometry[f'times_{epoch}'])
            np.testing.assert_array_equal(ids, geometry[f'ids_{epoch}'])
            _require(states.shape == (len(times), 3*n+5) and volumes.shape == (len(times), n), 'Malformed reference native output')
            _require(np.isfinite(states).all() and np.all(states[:, :3*n] > 0) and np.all(states[:, -2] > 0), 'Nonpositive reference states')
            for start in range(0, len(times), 1024):
                budget = max(budget, _budget_error(states[start:start+1024], n, initial))
            for index, (time, living, online, row_index) in enumerate(observations):
                if living != ids or not times[0] <= time <= times[-1]:
                    continue
                knot = int(np.argmin(abs(times-time)))
                _require(abs(times[knot]-time) < 1e-9 and index not in matched, 'Ambiguous or missing reference observation')
                scale = np.stack((volumes[knot], volumes[knot], config['chemistry']['eta']*volumes[knot]))
                amounts = states[knot, :3*n].reshape(3, n); y = amounts/scale
                maximum = max(maximum, float(abs(np.log(y/online)).max()))
                matches = [s for s in result['samples'] if s['observation'] == index]
                _require(len(matches) == 1 and matches[0]['ids'] == ids and matches[0]['time'] == time, 'Reference sample indexing differs')
                np.testing.assert_allclose(matches[0]['concentrations'], y, rtol=1e-13, atol=0)
                if row_index is not None:
                    rebuilt[row_index]['paths']['2']['concentrations'] = [y.tolist()]
                    rebuilt[row_index]['paths']['2']['amounts'] = [amounts.tolist()]
                matched.add(index); samples_checked += 1
    _require(len(matched) == len(observations), 'Not all observation/birth sides were independently checked')
    metadata = result['metadata']; witness = metadata['budget_witness']
    witness_states = np.asarray(witness['state'], float)[None, :]; witness_n = (witness_states.shape[1]-5)//3
    witnessed = _budget_error(witness_states, witness_n, initial)
    _require(abs(witnessed-metadata['budget_error']) < 1e-12, 'Reference budget witness does not reproduce its maximum')
    _require(budget <= metadata['budget_error']+1e-12 and budget < config['limits']['budget'], 'Reference conservation failure')
    _require(abs(maximum-result['errors']['online']) < 1e-12 and maximum < config['limits']['online_reference_log'], 'Independent online comparison failed')
    _require(metadata['internal_states_checked'] > 0 and metadata['minimum_amount'] > 0, 'Missing adaptive-step audit')
    return dict(variant=result['variant'], online_log=maximum, native_budget=budget,
        budget_witness_error=witnessed, samples_checked=samples_checked, metadata=metadata, files=result['files']), rebuilt


def _solver_pair(first, second):
    maximum = 0.; reservoir = 0.; knots = 0
    _require(len(first['files']) == len(second['files']), 'Solver epoch counts differ')
    for left, right in zip(first['files'], second['files']):
        with np.load(left['path'], allow_pickle=False) as a, np.load(right['path'], allow_pickle=False) as b:
            np.testing.assert_array_equal(a['times'], b['times']); np.testing.assert_array_equal(a['ids'], b['ids'])
            x, y = a['amount_states'], b['amount_states']; n = len(a['ids'])
        _require(x.shape == y.shape, 'Solver native state shapes differ')
        for start in range(0, len(x), 1024):
            maximum = max(maximum, float(abs(np.log(x[start:start+1024, :3*n]/y[start:start+1024, :3*n])).max()))
            reservoir = max(reservoir, float(abs(np.log(x[start:start+1024, -2]/y[start:start+1024, -2])).max()))
        knots += len(x)
    return dict(first=first['variant'], second=second['variant'], amount_log=maximum, reservoir_log=reservoir, native_knots=knots)


def _delivery(history, references, config):
    cutoff = folds(config['chemistry']['alpha'], config['chemistry']['K'])[1]+config['fold_margin']
    online = [history[-1]['cue']['paths'][str(p)]['delivery'] for p in (1, 2)]
    ref = [r['metadata']['local_ligand_bounds']['delivery'] for r in references]
    minima = [s['delivery_minimum_ligand'] for s in online]+[s['minimum'] for s in ref]
    minimum = min([x for x in minima if x is not None], default=None)
    checked = all(s['delivery_stage_samples'] > 0 for s in online) and all(s['checked'] > 0 for s in ref)
    return dict(delivered=bool(checked and all(x is not None for x in minima) and minimum > cutoff), minimum_ligand=minimum,
        required_above=cutoff, checked=checked,
        recovery_reference_bounds=[r['metadata']['local_ligand_bounds']['recovery'] for r in references])


def review(root):
    """Audit one completed registered pilot; write review.json, never launch work."""
    root = Path(root).resolve(); protocol = _read(root/'protocol.json'); config = protocol['config']; limits = config['limits']
    pins = {str(root/'protocol.json'): _sha(root/'protocol.json')}
    for name in ('preflight.json', 'frozen/screen.json'):
        prerequisite = _read(root/name)
        _require(prerequisite['passed'], f'Failed prerequisite {name}')
        pins[str(root/name)] = _sha(root/name)
    histories = {}; references = {}; reference_rows = {}; results = {}; solver_pairs = {}; deliveries = {}
    jobs = protocol['jobs']; required = set(product(('no_division', 'division'), ('sham', 'high'), ('fine', 'refined')))
    _require(len(jobs) == 8 and {(j['mode'], j['case'], j['clock']) for j in jobs} == required, 'Exactly eight registered paths required')
    for job in jobs:
        key = job['key']; folder = root/'paths'/key; result = _read(folder/'result.json')
        pins[str(folder/'result.json')] = _sha(folder/'result.json')
        _require(result['passed'] and result['checks'] and all(result['checks'].values()), f'Failed GPU path {key}')
        for name, digest in result['files'].items():
            _verify(folder/name, digest, pins)
        for probe in result['probes']:
            _require(probe['passed'] and probe['restart_exact'] and probe['midpoint_restart_exact']
                     and probe['original_arithmetic_checked'] and probe['original_force_errors']
                     and max(probe['original_force_errors'].values()) < limits['prefix'], f'Failed checkpoint probe {key}')
            _verify(probe['checkpoint'], probe['checkpoint_sha256'], pins)
            if Path(probe['checkpoint']).stem == 'prewithdraw':
                _require(probe['withdrawal_crossed'] and probe['exact_withdrawal_observed']
                         and probe['postwithdraw_stock_and_transfer_exact'], f'Withdrawal probe did not cross withdrawal {key}')
        stems = {Path(p['checkpoint']).stem for p in result['probes']}
        _require(set(result['required_probes']) == stems and {'initial', 'prewithdraw', 'final'} <= stems,
                 f'Missing required checkpoint probes {key}')
        if job['mode'] == 'division':
            _require('active' in stems, f'Missing active cytokinesis probe {key}')
        history = _read(folder/'history.json'); events = _read(folder/'events.json')
        mechanical = _read(folder/'mechanical-events.json')
        expected_births = 32 if job['mode'] == 'division' else 0
        _require(len(events) == len(mechanical) == expected_births, f'Incomplete division intervention {key}')
        _require(len(history[0]['ids']) == 32 and len(history[-1]['ids']) == 32+expected_births
                 and not history[-1]['dividing_ids'], f'Wrong endpoint generation or active furrows {key}')
        _require(result['visited_counts'] == list(range(32, 33+expected_births)), f'Missing observed generation counts {key}')
        if expected_births:
            _require({e['parent_address'] for e in mechanical} == set(history[0]['addresses'])
                     and max(e['time'] for e in mechanical) <= config['cleavage_deadline'], f'Incomplete or late maternal wave {key}')
        histories[key] = history; results[key] = result; references[key] = []; reference_rows[key] = {}
        for variant in VARIANTS:
            audited, rows = _reference(root/'references'/f'{key}__{variant}', folder, history, events, config, pins)
            _require(audited['variant'] == variant, f'Wrong reference variant {key}')
            references[key].append(audited); reference_rows[key][variant] = rows
        solver_pairs[key] = [_solver_pair(a, b) for a, b in combinations(references[key], 2)]
        _require(all(max(p['amount_log'], p['reservoir_log']) < limits['solver_log'] for p in solver_pairs[key]), f'Solver comparison failed {key}')
        if job['case'] == 'high':
            deliveries[key] = _delivery(history, references[key], config)
    clocks = {}; outcomes = {}
    lookup = {(j['mode'], j['case'], j['clock']): j['key'] for j in jobs}
    for mode, case in product(('no_division', 'division'), ('sham', 'high')):
        fine, refined = [lookup[mode, case, c] for c in ('fine', 'refined')]
        pair = clock_pair(histories[fine], histories[refined], limits)
        events = [{e['parent_address']: e for e in _read(root/'paths'/key/'mechanical-events.json')} for key in (fine, refined)]
        same = set(events[0]) == set(events[1]); timing = max((abs(events[0][a]['time']-events[1][a]['time']) for a in events[0]), default=0.) if same else None
        with np.load(root/'paths'/fine/'endpoint-occupied.npz') as a, np.load(root/'paths'/refined/'endpoint-occupied.npz') as b:
            field = float(abs(a['occupied']-b['occupied']).max())
        pair.update(same_lineage_tree=same, event_time_error=timing, endpoint_field_error=field)
        pair['passed'] = bool(pair['passed'] and same and timing < limits['event_time'] and field < limits['endpoint_occupied_field'])
        clocks[f'{mode}__{case}'] = pair
    for mode in ('no_division', 'division'):
        by_clock = {}; numerical = {}
        for clock in ('fine', 'refined'):
            high, sham = lookup[mode, 'high', clock], lookup[mode, 'sham', clock]
            source = histories[sham][0]
            by_clock[clock] = compare(histories[high], histories[sham], source, config['chemistry'])
            numerical[clock] = [compare(reference_rows[high][a], reference_rows[sham][b], source, config['chemistry'])
                                for a, b in product(VARIANTS, repeat=2)]
        _require(by_clock['fine']['targets'] == by_clock['refined']['targets'], 'Source target memberships differ between clocks')
        resolved = {}
        for metric in ('target_cue_end_scores', 'target_late_mean_scores'):
            values = [np.asarray(by_clock[c][metric]) for c in ('fine', 'refined')]
            clock_error = abs(values[0]-values[1])
            solver_error = np.maximum.reduce([np.ptp(np.vstack([values[i]]+[r[metric] for r in numerical[c]]), axis=0)
                                              for i, c in enumerate(('fine', 'refined'))])
            uncertainty = np.maximum(clock_error, solver_error)
            threshold = np.maximum(config['effect_floor'], config['numerical_factor']*uncertainty)
            positive = (values[0] > threshold)&(values[1] > threshold)
            negative = (values[0] < -threshold)&(values[1] < -threshold)
            resolved[metric] = dict(fine=values[0].tolist(), refined=values[1].tolist(), clock_discrepancy=clock_error.tolist(),
                solver_discrepancy=solver_error.tolist(), uncertainty=uncertainty.tolist(), threshold=threshold.tolist(),
                positive=positive.tolist(), negative=negative.tolist(), unresolved=(~(positive|negative)).tolist())
        delivered = all(deliveries[lookup[mode, 'high', c]]['delivered'] for c in ('fine', 'refined'))
        cellwise = all(clocks[f'{mode}__{case}']['cell_specific_claims_qualified'] for case in ('high', 'sham'))
        any_resolved = any(any(r['positive']) or any(r['negative']) for r in resolved.values())
        status = 'cue_not_delivered' if not delivered else 'resolved_family_response' if any_resolved else 'no_resolved_directional_response'
        outcomes[mode] = dict(delivery_verified=delivered, status=status,
            clocks=by_clock, resolved=resolved, individual_cell_readouts_qualified=cellwise,
            autonomous_identity_established=False, steady_state_established=False)
    accepted = all(p['passed'] for p in clocks.values())
    answer = dict(reviewed_utc=datetime.now(timezone.utc).isoformat(), independent_histories=[config['history']],
        passed=accepted, numerical_accepted=accepted, paths=8, reference_paths=32,
        clocks=clocks, deliveries=deliveries, outcomes=outcomes, solver_comparisons=solver_pairs,
        reference_audits={k:[{q:v for q,v in r.items() if q != 'files'} for r in rr] for k,rr in references.items()},
        independent_review_sha256=_sha(__file__), pinned_sha256=pins,
        biological_identity_established=False, next_study_queued=False)
    temporary = root/'review.json.tmp'; temporary.write_text(json.dumps(answer, indent=2, allow_nan=False)+'\n')
    temporary.replace(root/'review.json')
    return answer
