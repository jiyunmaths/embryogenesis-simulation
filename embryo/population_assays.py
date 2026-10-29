"""Population interventions for the shared frozen-network assay framework.

No mechanics or new chemistry solver: Network supplies the existing RHS and
Jacobian. Graph deletion/augmentation and fixed-reference measurements are
reusable independently of this study's input adapter.
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from itertools import combinations, product
import json
import multiprocessing
from pathlib import Path
import shutil
import time

import numpy as np
import scipy
from scipy.integrate import solve_ivp
from scipy.sparse.csgraph import connected_components

from .frozen_assays import digest, write
from .frozen_network import Network


def conductance(delta, volumes):
    d = np.asarray(delta, float)
    v = np.asarray(volumes, float)
    if d.shape != (len(v), len(v)) or not np.isfinite(d).all() or not np.all(v > 0):
        raise ValueError('Invalid graph dimensions, entries or volumes')
    if not np.isfinite(v).all():
        raise ValueError('Nonfinite volumes')
    g = v[:, None] * d
    np.fill_diagonal(g, 0.)
    scale = max(1., np.max(abs(g)), np.max(abs(d)))
    if (np.min(g) < 0 or np.max(abs(g-g.T)) > 1e-10*scale or
            np.max(abs(d.sum(1))) > 1e-10*scale or
            np.max(abs(v@d)) > 1e-10*scale):
        raise ValueError('Nonconservative or asymmetric graph')
    return (g+g.T)/2


def intervene(delta, volumes, state, ids, selected=(), operation='sham'):
    """Delete nodes, or append explicit donor-neighborhood graph copies."""
    v = np.asarray(volumes, float)
    ids = np.asarray(ids, int)
    y = np.asarray(state, float).reshape(2, len(v))
    if len(set(ids)) != len(v) or not np.isfinite(y).all() or np.any(y <= 0):
        raise ValueError('Invalid IDs or chemical state')
    if len(set(selected)) != len(selected) or any(i not in ids for i in selected):
        raise ValueError('Selected IDs must be unique existing nodes')
    g = conductance(delta, v)
    s = np.array([int(np.flatnonzero(ids == i)[0]) for i in selected], int)
    expected = np.zeros(2)
    if operation == 'sham':
        if len(s):
            raise ValueError('Sham cannot select nodes')
        new_g, new_v, new_y = g.copy(), v.copy(), y.copy()
        new_ids, origin_ids = ids.copy(), ids.copy()
        added = np.zeros(len(v), bool)
    elif operation == 'remove':
        keep = np.flatnonzero(~np.isin(np.arange(len(v)), s))
        if not len(s) or not len(keep):
            raise ValueError('Removal needs selected and surviving nodes')
        new_g, new_v, new_y = g[np.ix_(keep, keep)], v[keep], y[:, keep]
        new_ids = origin_ids = ids[keep]
        added = np.zeros(len(keep), bool)
        expected = -y[:, s]@v[s]
    elif operation == 'add':
        if not len(s):
            raise ValueError('Addition requires donors')
        new_g = np.block([[g, g[:, s]], [g[s, :], np.zeros((len(s), len(s)))]])
        new_v, new_y = np.r_[v, v[s]], np.column_stack([y, y[:, s]])
        new_ids = np.r_[ids, np.arange(ids.max()+1, ids.max()+1+len(s))]
        origin_ids = np.r_[ids, ids[s]]
        added = np.r_[np.zeros(len(v), bool), np.ones(len(s), bool)]
        expected = y[:, s]@v[s]
    else:
        raise ValueError('Unknown graph intervention '+operation)
    new_d = (new_g-np.diag(new_g.sum(1)))/new_v[:, None]
    conductance(new_d, new_v)
    change = new_y@new_v-y@v
    error = float(np.max(abs(change-expected))/max(1., np.max(abs(y@v)), np.max(abs(expected))))
    if error > 1e-12:
        raise ValueError('Intervention amount accounting failed')
    return dict(delta=new_d, volumes=new_v, initial=new_y.ravel(), ids=new_ids,
                origin_ids=origin_ids, added=added, amount_change=change,
                expected_amount_change=expected, amount_error=error,
                components=int(connected_components(new_g > 0, directed=False, return_labels=False)))


def labels(activator, center, deadband):
    score = np.log(np.asarray(activator))-center
    return np.where(score > deadband, 1, np.where(score < -deadband, -1, 0))


def choose_pairs(ids, roles, count, seed):
    ids, roles = np.asarray(ids), np.asarray(roles)
    hi, lo = sorted(ids[roles == 1].tolist()), sorted(ids[roles == -1].tolist())
    candidates = dict(high=list(combinations(hi, 2)), low=list(combinations(lo, 2)),
                      mixed=[tuple(sorted(pair)) for pair in product(hi, lo)])
    rng = np.random.default_rng(seed)
    result = []
    for kind, pairs in candidates.items():
        pairs = sorted(set(pairs))
        indices = sorted(rng.choice(len(pairs), min(count, len(pairs)), replace=False))
        result.extend(dict(pair_class=kind, selected=list(pairs[i])) for i in indices)
    return result


def model_for(graph, config):
    return Network(graph['delta'], graph['volumes'], beta=config['beta'],
                   da=config['da'], db=config['db'], kappa=config['kappa'])


def solve_pair(graph, config, rho, duration):
    model = model_for(graph, config)
    times = np.linspace(0, duration, int(round(duration/config['interval']))+1)
    paths, endpoints, evaluations = {}, {}, {}
    for method in ['Radau', 'BDF']:
        solution = solve_ivp(lambda t, y: model.rhs(y, rho), (0, duration), graph['initial'],
                             method=method, jac=lambda t, y: model.jacobian(y, rho),
                             t_eval=times, rtol=config['rtol'], atol=config['atol'])
        if not solution.success or not np.isfinite(solution.y).all() or np.any(solution.y <= 0):
            raise RuntimeError('Invalid '+method+' trajectory: '+solution.message)
        paths[method] = solution.y.T
        endpoints[method] = model.measurements(solution.y[:, -1], rho)
        evaluations[method] = solution.nfev
    error = float(np.max(abs(np.log(paths['Radau']/paths['BDF']))))
    return times, paths, endpoints, dict(solver_log=error, evaluations=evaluations)


def settled(endpoint, limits):
    return bool(endpoint['residual'] < limits['residual'] and
                endpoint['growth'] < limits['growth'] and
                endpoint['log_contrast'] > limits['contrast'])


def composition(times, path, endpoint, graph, baseline, center, deadband, config):
    n = len(graph['volumes'])
    role = labels(path[:, :n], center, deadband)
    reference = labels(np.asarray(baseline)[:len(baseline)//2], center, deadband)
    late = times >= times[-1]-config['late_window']-1e-9
    late_stable = bool(np.all(role[late] == role[-1]) and np.all(role[late] != 0))
    p0, p_initial, p_final = float(np.mean(reference == 1)), float(np.mean(role[0] == 1)), float(np.mean(role[-1] == 1))
    e0, ef = abs(p_initial-p0), abs(p_final-p0)
    best = float(np.min(abs(np.arange(n+1)/n-p0)))
    usable = settled(endpoint, config['limits']) and late_stable and bool(np.all(reference != 0))
    if not usable:
        classification = 'unresolved'
    elif e0 <= best+1e-12:
        classification = 'preserved' if ef <= best+1e-12 else 'drifted'
    elif ef <= best+1e-12:
        classification = 'restored'
    elif ef < e0-1e-12:
        classification = 'partially_improved'
    elif ef > e0+1e-12:
        classification = 'worsened'
    else:
        classification = 'unchanged'
    switches = {}
    for group, mask in [('original', ~graph['added']), ('added', graph['added'])]:
        switches['low_to_high_'+group] = int(np.sum(mask & (role[0] == -1) & (role[-1] == 1)))
        switches['high_to_low_'+group] = int(np.sum(mask & (role[0] == 1) & (role[-1] == -1)))
    return dict(classification=classification, usable=usable, late_labels_stable=late_stable,
                baseline_fraction=p0, immediate_fraction=p_initial, final_fraction=p_final,
                initial_error=e0, final_error=ef, best_attainable_error=best,
                error_reduction=e0-ef, recovery_fraction=(e0-ef)/e0 if e0 > 1e-12 else None,
                final_high=int(np.sum(role[-1] == 1)), final_low=int(np.sum(role[-1] == -1)),
                final_unresolved=int(np.sum(role[-1] == 0)), final_labels=role[-1].tolist(),
                late_min_contrast=float(np.std(np.log(path[late, :n]), axis=1).min()), **switches)


def signature(outcome):
    return outcome['classification'], tuple(outcome['final_labels'])


def worker(task):
    root, job, config = task
    folder = Path(root)/job['key']
    folder.mkdir()
    started = time.monotonic()
    rho = job['rho']
    baselines, records = {}, []
    for clock, row in job['sources'].items():
        graph = intervene(row['delta'], row['volumes'], row['chemistry'], row['ids'])
        times, paths, end, check = solve_pair(graph, config, rho, config['baseline_duration'])
        baselines[clock] = dict(graph=graph, times=times, paths=paths, endpoints=end, check=check)
        np.savez_compressed(folder/('baseline_'+clock+'.npz'), times=times, **paths, **graph)
    reference = baselines['fine']['paths']['Radau'][-1]
    center = float(np.mean(np.log(reference[:len(reference)//2])))
    ids = np.array(job['sources']['fine']['ids'])
    baseline_error = float(np.max(abs(np.log(baselines['coarse']['paths']['Radau']/baselines['fine']['paths']['Radau']))))
    baseline_ok = baseline_error < config['limits']['clock_log']
    for b in baselines.values():
        baseline_ok &= b['check']['solver_log'] < config['limits']['solver_log']
        for method in ['Radau', 'BDF']:
            baseline_ok &= settled(b['endpoints'][method], config['limits'])
            for band in config['deadbands']:
                target = labels(reference[:len(ids)], center, band)
                observed = labels(b['paths'][method][-1, :len(ids)], center, band)
                baseline_ok &= bool(np.all(target != 0) and np.array_equal(observed, target))
    pairs = choose_pairs(ids, labels(reference[:len(ids)], center, config['primary_deadband']),
                         config['pairs_per_class'], config['selection_seed']+job['history'])
    baseline_record = dict(center=center, source_clock_log_error=baseline_error, passed=bool(baseline_ok),
                           clocks={k:dict(endpoints=b['endpoints'], **b['check']) for k,b in baselines.items()})
    write(folder/'baseline.json', baseline_record)
    write(folder/'selections.json', pairs)
    if not baseline_ok:
        result = dict(key=job['key'], history=job['history'], rho=rho, baseline=baseline_record,
                      passed=False, reason='baseline_unresolved', cases=[], seconds=time.monotonic()-started)
        write(folder/'result.json', result)
        return result
    interventions = [dict(pair_class='sham', selected=[], operation='sham')]
    interventions += [dict(**p, operation=op) for p in pairs for op in ['remove','add']]
    for index, intervention in enumerate(interventions):
        clock_data = {}
        for clock, b in baselines.items():
            row = job['sources'][clock]
            initial = b['paths']['Radau'][-1]
            graph = intervene(row['delta'], row['volumes'], initial, row['ids'],
                              intervention['selected'], intervention['operation'])
            times, paths, end, check = solve_pair(graph, config, rho, config['duration'])
            outcomes = {method:{str(band):composition(times, path, end[method], graph, reference,
                                                       center, band, config) for band in config['deadbands']}
                        for method,path in paths.items()}
            primary = str(config['primary_deadband'])
            same = signature(outcomes['Radau'][primary]) == signature(outcomes['BDF'][primary])
            numerical = check['solver_log'] < config['limits']['solver_log'] and same
            name = f'{index:02d}_{clock}'
            np.savez_compressed(folder/(name+'.npz'), times=times, **paths, **graph,
                                reference=reference, center=center)
            record = dict(case=name, history=job['history'], rho=rho, clock=clock,
                          **intervention, components=graph['components'], amount_error=graph['amount_error'],
                          endpoints=end, outcomes=outcomes, numerically_passed=bool(numerical),
                          **check, arrays_sha256=digest(folder/(name+'.npz')))
            write(folder/(name+'.json'), record)
            records.append(record)
            clock_data[clock] = dict(paths=paths, record=record)
        a,b = clock_data['coarse'],clock_data['fine']
        error = float(np.max(abs(np.log(a['paths']['Radau']/b['paths']['Radau']))))
        agree = signature(a['record']['outcomes']['Radau'][primary]) == signature(b['record']['outcomes']['Radau'][primary])
        for item in [a['record'],b['record']]:
            item.update(clock_log_error=error, clock_outcomes_agree=agree,
                        clock_passed=bool(agree and error < config['limits']['clock_log']))
            write(folder/(item['case']+'.json'),item)
        write(folder/'progress.json',dict(completed=len(records), total=2*len(interventions),
                                          seconds=time.monotonic()-started))
    passed = all(r['numerically_passed'] and r['clock_passed'] for r in records)
    result = dict(key=job['key'],history=job['history'],rho=rho,baseline=baseline_record,
                  passed=passed, cases=records, seconds=time.monotonic()-started)
    write(folder/'result.json',result)
    return result


def prepare(config_path, root):
    root = Path(root)
    if root.exists():
        raise FileExistsError(root)
    config = json.loads(Path(config_path).read_text())
    parent = Path(config['parent'])
    assessment = json.loads(Path(config['assessment']).read_text())
    if not assessment['accepted_frozen_contact_law_comparison']:
        raise ValueError('Accepted compact parent required')
    for name,path in [('protocol',parent/'protocol.json'), ('summary',parent/'summary.json'),
                      ('review',Path(config['parent_review']))]:
        if digest(path) != assessment[name+'_sha256']:
            raise ValueError('Changed parent '+name)
    prior = json.loads((parent/'protocol.json').read_text())
    if digest(parent/'snapshots.json') != prior['snapshots_sha256']:
        raise ValueError('Changed parent compact snapshots')
    snapshots = json.loads((parent/'snapshots.json').read_text())
    jobs = []
    for history in config['histories']:
        sources = {}
        for clock in config['clocks']:
            rows = [s['row'] for s in snapshots if s['history']==history and s['clock']==clock
                    and s['branch']==config['branch'] and s['age']==config['age']]
            if len(rows)!=1 or len(rows[0]['ids'])!=16 or rows[0]['dividing_ids']:
                raise ValueError('Missing unique mature source')
            sources[clock] = {k:rows[0][k] for k in ['ids','volumes','delta','chemistry']}
        if sources['coarse']['ids'] != sources['fine']['ids']:
            raise ValueError('Clock identity mismatch')
        for rho in config['rho_values']:
            jobs.append(dict(key=f'h{history}_rho{rho:g}',history=history,rho=rho,sources=sources))
    files = [Path(__file__), Path('embryo/frozen_assays.py'),Path('embryo/frozen_network.py'),
             Path('embryo/kinetics.py'),Path('embryo/continuation.py'),
             Path('tests/test_population_assays.py'),Path(config['design']),Path(config_path)]
    inputs = [Path(config['assessment']),Path(config['parent_review']),parent/'protocol.json',
              parent/'summary.json',parent/'snapshots.json']
    protocol = dict(config=config,jobs=jobs,created_utc=datetime.now(timezone.utc).isoformat(),
                    independent_histories=config['histories'],new_histories=0,
                    source_sha256={str(p.resolve()):digest(p) for p in files},
                    input_sha256={str(p.resolve()):digest(p) for p in inputs},
                    versions=dict(numpy=np.__version__,scipy=scipy.__version__))
    root.mkdir(parents=True)
    for path in files:
        destination = root/'source_snapshot'/path.resolve().relative_to(Path.cwd())
        destination.parent.mkdir(parents=True,exist_ok=True)
        shutil.copy2(path,destination)
    write(root/'protocol.json',protocol)
    write(root/'status.json',dict(state='prepared',completed_families=0,total_families=len(jobs),
                                  protocol_sha256=digest(root/'protocol.json')))
    print(f'Prepared {len(jobs)} history–kinetics families; no intervention outcomes examined',flush=True)


def verify(protocol):
    for group in ['source_sha256','input_sha256']:
        for path,sha in protocol[group].items():
            if digest(path)!=sha:
                raise ValueError('Changed pinned input '+path)


def run(root):
    root=Path(root)
    protocol=json.loads((root/'protocol.json').read_text())
    status=json.loads((root/'status.json').read_text())
    if status['state']!='prepared' or status['protocol_sha256']!=digest(root/'protocol.json'):
        raise ValueError('Unrun registered protocol required')
    verify(protocol)
    started=time.monotonic()
    results=[]
    write(root/'status.json',dict(state='running',completed_families=0,total_families=len(protocol['jobs']),
                                 started_utc=datetime.now(timezone.utc).isoformat()))
    try:
        with ProcessPoolExecutor(protocol['config']['workers'],mp_context=multiprocessing.get_context('spawn')) as pool:
            futures=[pool.submit(worker,(str(root),job,protocol['config'])) for job in protocol['jobs']]
            for future in as_completed(futures):
                result=future.result();results.append(result)
                write(root/'status.json',dict(state='running',completed_families=len(results),total_families=len(futures),
                                             seconds=time.monotonic()-started))
                print(result['key'],'finished',len(result['cases']),'paths; numerical gates',result['passed'],flush=True)
        verify(protocol)
        results.sort(key=lambda r:r['key'])
        write(root/'summary.json',dict(results=results,passed=all(r['passed'] for r in results),
                                      seconds=time.monotonic()-started,protocol_sha256=digest(root/'protocol.json')))
        write(root/'status.json',dict(state='completed_pending_review',completed_families=len(results),
                                     total_families=len(results),seconds=time.monotonic()-started))
    except Exception as error:
        write(root/'status.json',dict(state='stopped',completed_families=len(results),error=repr(error)))
        raise
