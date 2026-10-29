"""Read saved observations only; do not import or modify the running solver."""
from pathlib import Path
import datetime as dt
import hashlib
import json
import statistics
import numpy as np

root = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-mechanics')
repo = Path('/home/sji/Documents/Programming/Python/embryogenesis-simulation')
captured = dt.datetime.now().astimezone()
hashes = {}

def read(path):
    data = path.read_bytes()
    hashes[str(path.relative_to(root))] = hashlib.sha256(data).hexdigest()
    return json.loads(data)

def moran(w, scores):
    z = np.asarray(scores) - np.mean(scores)
    return float(len(z) * (z @ w @ z) / (w.sum() * (z @ z)))

def durable(rows):
    first = np.asarray(rows[0]['support'], bool)
    gained, lost = set(), set()
    for end in range(6, len(rows)+1):
        block = np.asarray([r['support'] for r in rows[end-6:end]], bool)
        gained.update(map(tuple, np.argwhere(np.triu(block.all(0) & ~first, 1))))
        lost.update(map(tuple, np.argwhere(np.triu(~block.any(0) & first, 1))))
    return dict(gain_count=len(gained), loss_count=len(lost))

protocol = read(root/'protocol.json')
status = read(root/'status.json')
prefixes = read(root/'prefixes.json')
short = read(root/'stage-e6.json')
jobs = protocol['jobs']
history, results, progress, summaries = {}, {}, {}, []
errors = dict(moran=0., topology_moran=0., position_moment=0., axis_ratio=0., log_sd=0., conservation_residual=0., conductance_sum=0.)
boundary, conservation, min_chemical = 0., 0., float('inf')
components_ok, lineage_ok = True, True
for job in jobs:
    key = job['key']; folder = root/key
    rows = read(folder/'history.json'); history[key] = rows
    progress[key] = read(folder/'progress.json')
    if (folder/'result.json').exists():
        results[key] = read(folder/'result.json')
        assert results[key]['history_sha256'] == hashes[f'{key}/history.json']
    for row in rows:
        v = np.array(row['volumes']); delta = np.array(row['delta'])
        g = v[:, None]*delta; np.fill_diagonal(g, 0.)
        assert np.max(np.abs(g-g.T)) < 1e-12
        assert np.array_equal(g > 0, np.array(row['support']))
        for name, scores in [('retained_scores', job['scores']), ('current_scores', np.log(row['chemistry'][0]))]:
            scores = np.asarray(scores); z = scores - scores.mean()
            derived = dict(moran=moran(g, scores), topology_moran=moran((g > 0).astype(float), scores),
                           position_moment=float(np.linalg.norm(z@np.array(row['centers']))/np.sqrt(len(z)*(z@z))))
            for metric, value in derived.items():
                errors[metric] = max(errors[metric], abs(value-row[name][metric]))
        ev = np.linalg.eigvalsh(np.array(row['shape_covariance']))
        errors['axis_ratio'] = max(errors['axis_ratio'], abs(np.sqrt(ev[-1]/ev[0])-row['axis_ratio']))
        errors['log_sd'] = max(errors['log_sd'], abs(np.std(np.log(row['chemistry'][0]))-row['log_activator_sd']))
        residual = float(max(np.max(abs(v@delta)), np.max(abs(delta.sum(1)))))
        errors['conservation_residual'] = max(errors['conservation_residual'], abs(residual-row['conservation_residual']))
        errors['conductance_sum'] = max(errors['conductance_sum'], abs(g.sum()/2-row['conductance_sum']))
        conservation = max(conservation, residual)
        boundary = max(boundary, row['boundary_occupancy'])
        min_chemical = min(min_chemical, float(np.min(row['chemistry'])))
        components_ok &= all(n == 1 for n in row['nondividing_components']) and not row['dividing_ids']
        lineage_ok &= row['ids'] == rows[0]['ids'] and row['parents'] == rows[0]['parents']
    first, last = rows[0], rows[-1]
    changes = durable(rows)
    if key in results:
        assert all(results[key]['contact_changes'][k] == v for k, v in changes.items())
    summaries.append(dict(job=key, completed=key in results, elapsed=last['elapsed'], samples=len(rows),
        retained_moran_start=first['retained_scores']['moran'], retained_moran_last=last['retained_scores']['moran'],
        current_moran_last=last['current_scores']['moran'], topology_moran_last=last['retained_scores']['topology_moran'],
        position_moment_start=first['retained_scores']['position_moment'], position_moment_last=last['retained_scores']['position_moment'],
        axis_ratio_start=first['axis_ratio'], axis_ratio_last=last['axis_ratio'],
        log_sd_start=first['log_activator_sd'], log_sd_last=last['log_activator_sd'],
        conductance_ratio_last=last['conductance_sum']/first['conductance_sum'], contact_changes=changes))

assert max(errors.values()) < 1e-10, errors
pairs = {p.name: read(p) for p in sorted(root.glob('*-e60-pair.json'))}
assert prefixes['passed'] and all(r['passed'] for r in prefixes['results'])
assert short['passed'] and all(r['passed'] for r in short['paths']+short['pairs'])
assert all(r['passed'] for r in results.values()) and all(r['passed'] for r in pairs.values())
pair_max = {group: {k: max(r[group][k] for r in pairs.values()) for k in next(iter(pairs.values()))[group]}
            for group in ['errors', 'organization_errors']}
pair_max['effective_phase_error'] = max(r['effective_phase_error'] for r in pairs.values())

late_comparisons = []
for job in jobs:
    key = job['key']
    if job['level'] != 'refined' or key not in results:
        continue
    rows = history[key]; control = history[f"h{job['history']}_passive_refined"]
    matched = [(a,b) for a,b in zip(rows, control) if a['elapsed'] >= 48-1e-10]
    assert len(matched) == 41 and all(abs(a['elapsed']-b['elapsed']) < 1e-10 for a,b in matched)
    late = [a for a,b in matched]
    im = [a['retained_scores']['moran'] for a in late]
    excess = [a['retained_scores']['moran']-b['retained_scores']['moran'] for a,b in matched]
    axis_excess = [a['axis_ratio']-b['axis_ratio'] for a,b in matched]
    late_comparisons.append(dict(history=job['history'], branch=job['branch'],
        retained_moran_range=[min(im),max(im)], retained_moran_excess_range=[min(excess),max(excess)],
        axis_ratio_excess_range=[min(axis_excess),max(axis_excess)],
        final_axis_ratio=late[-1]['axis_ratio'], final_retained_moran=im[-1],
        final_cutoff_moran={k:v['retained_moran'] for k,v in late[-1]['cutoff_topology'].items()},
        contact_changes=durable(rows),
        sorting_necessary_conditions_pass=bool(min(im)>0 and min(excess)>=.1 and all(durable(rows).values())),
        shape_excess_condition_pass=bool(min(axis_excess)>=.05)))

durations = {level: [results[j['key']]['seconds'] for j in jobs if j['level']==level and j['key'] in results]
             for level in ['fine','refined']}
medians = {k:statistics.median(v) for k,v in durations.items()}
active = status['job']; ap = progress[active]
pending = [j for j in jobs if j['key'] not in results and j['key'] != active]
active_remaining = (60-ap['elapsed'])*ap['seconds']/(ap['elapsed']-6)
remaining_seconds = active_remaining+sum(medians[j['level']] for j in pending)
# Allow five minutes for restores, pair comparisons, final summary and I/O.
eta_seconds = remaining_seconds+300
weighted_progress = sum(history[j['key']][-1]['elapsed']/j['dt'] for j in jobs)/sum(60/j['dt'] for j in jobs)
audits = [p['audit'] for p in progress.values()]+[r['audit'] for r in results.values()]
audit_max = {k:(min if k=='min_radius' else max)(a[k] for a in audits) for k in audits[0]}
report = dict(captured_local=captured.isoformat(), root=str(root), protocol_sha256=hashes['protocol.json'],
    scope='Interim saved-observation audit; not complete-study or spatial-convergence acceptance.',
    status=status, active_progress=ap, complete_paths=len(results), complete_pairs=len(pairs),
    total_paths=len(jobs), total_independent_histories=3, scientific_step_fraction=weighted_progress,
    prefix_paths_passed=len(prefixes['results']), short_pairs_passed=len(short['pairs']),
    physical_audit=audit_max, maximum_boundary_occupancy=boundary, minimum_chemical=min_chemical,
    maximum_transport_residual=conservation, cell_components_ok=components_ok, lineage_ok=lineage_ok,
    independent_recomputation_errors=errors, completed_pair_maxima=pair_max,
    path_summaries=summaries, completed_refined_late_comparisons=late_comparisons,
    eta=dict(segment_seconds_by_clock=durations, median_seconds_by_clock=medians,
        active_remaining_seconds=active_remaining, pending_paths=[j['key'] for j in pending],
        remaining_seconds_with_five_minute_overhead=eta_seconds,
        finish_local=(captured+dt.timedelta(seconds=eta_seconds)).isoformat(),
        method='Clock-specific median observed 6-to-60 durations, current active pace, plus five minutes overhead.',
        caveat='Assumes unchanged load and no failed gates; human final review is additional.'),
    evidence_sha256=hashes)
dest=repo/'docs/lab_notebook'/f"{captured:%Y-%m-%d}-moving-mechanics-interim-{captured:%H%M%S}.json"
dest.write_text(json.dumps(report,indent=2)+'\n')
print('SAVED',dest)
print(json.dumps({k:v for k,v in report.items() if k not in ['path_summaries','evidence_sha256','eta']},indent=2))
print('ETA',json.dumps(report['eta']))
for row in summaries:
    if row['job'].endswith('refined'): print('PATH',json.dumps(row))
