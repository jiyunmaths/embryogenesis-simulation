"""Verify the fixed-start trajectories and score paired depletion effects."""
import argparse
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from benchmarks.stage_response import progenitor_matched_erk as run
from benchmarks.stage_response import progenitor_repair_scoring as audit
from embryo.reporting import write_json


def response(initial, keep, treated, sham, target):
    after = initial[keep]
    tagged = after == 'C'
    end, control = treated[tagged], sham[keep][tagged]
    opposite = 'N' if target == 'G' else 'G'
    gain = int(np.count_nonzero(end == target) - np.count_nonzero(control == target))
    new_opposite = int(np.count_nonzero((end == opposite) & (control != opposite)))
    out = {
        'tagged': int(tagged.sum()), 'net_tagged_target': gain, 'new_opposite': new_opposite,
        'direction': bool(gain > 0 and new_opposite == 0) if tagged.any() else None,
        'raw_direction': bool((end == target).any() and not (end == opposite).any()) if tagged.any() else None,
        'sham_cells_changed': int(np.count_nonzero(sham != initial)),
        'sham_tags_changed': int(np.count_nonzero(control != 'C'))}
    start, immediate, final, reference = map(audit.n_share, (initial, after, treated, sham))
    if start is None or immediate is None:
        return out
    gap = abs(immediate-start)
    out['start_gap'] = float(gap)
    if reference is not None:
        out['sham_drift'] = float(abs(reference-start))
    if final is not None:
        for key, ref in [('original', start), ('adjusted', reference)]:
            if ref is None:
                continue
            residual = abs(final-ref)
            out[key+'_gap'] = float(residual)
            if gap:
                out[key+'_closed'] = float(1-residual/gap)
    return out


def paired_interval(differences, draws, statistic):
    """Resample whole history IDs, retaining the eligible spreads in each."""
    if not differences:
        return {'n': 0, 'estimate': None, 'interval': None}
    values = np.full((run.model.POPS_PER_SPREAD, run.model.SPREADS), np.nan)
    for (spread, pop), value in differences.items():
        values[pop, spread] = value
    observed = statistic(values)
    blocks = values[draws].reshape(len(draws), -1)
    valid = np.isfinite(blocks).any(axis=1)
    interval = np.quantile(statistic(blocks[valid], axis=1), [.025, .975])
    return {'n': len(differences), 'histories': int(np.isfinite(values).any(axis=1).sum()),
            'estimate': float(observed), 'interval': interval.tolist()}


def med(rows, field, scale=1):
    values = [r[field] for r in rows if field in r]
    return float(np.median(values)*scale) if values else None


def two_way(cases, field):
    out = {}
    for key in cases['G'].keys() & cases['N'].keys():
        g, n = (cases[t][key][field] for t in 'GN')
        if g is not None and n is not None:
            out[key] = g and n
    return out


def summaries(cases):
    summary = {}
    for gain, ops in cases.items():
        table = {}
        for target, members in ops.items():
            rows = list(members.values())
            directions = [r['direction'] for r in rows if r['direction'] is not None]
            displaced = [r for r in rows if r.get('start_gap', 0) > 0]
            table[target] = {
                'feasible': len(rows), 'eligible': len(directions), 'success': sum(directions),
                'shams_changing_any_cell': sum(r['sham_cells_changed'] > 0 for r in rows),
                'shams_changing_tags': sum(r['sham_tags_changed'] > 0 for r in rows),
                'median_sham_drift_pp': med(rows, 'sham_drift', 100),
                'zero_starting_gap': sum(r.get('start_gap') == 0 for r in rows),
                'undefined_starting_gap': sum('start_gap' not in r for r in rows),
                'displaced': len(displaced), 'median_start_gap_pp': med(displaced, 'start_gap', 100)}
            for target_type in ['original', 'adjusted']:
                key = target_type+'_closed'
                valid = [r for r in displaced if key in r]
                table[target][target_type] = {
                    'evaluable': len(valid), 'closer': sum(r[key] > 0 for r in valid),
                    'exact': sum(r[key] == 1 for r in valid), 'farther': sum(r[key] < 0 for r in valid),
                    'median_end_gap_pp': med(valid, target_type+'_gap', 100),
                    'median_closed': med(valid, key)}
        both = two_way(ops, 'direction')
        raw = two_way(ops, 'raw_direction')
        summary[gain] = {'operations': table, 'two_way': [sum(both.values()), len(both)],
                         'raw_two_way': [sum(raw.values()), len(raw)],
                         'by_spread': [[sum(v for (s, _), v in both.items() if s == i),
                                        sum(s == i for s, _ in both)] for i in range(run.model.SPREADS)]}
    draws = np.random.default_rng(20261122).integers(0, 24, (4000, 24))
    contrasts = {}
    for comparator in ['mean', 'unit']:
        both_v = two_way(cases['variable'], 'direction')
        both_c = two_way(cases[comparator], 'direction')
        audit.check(both_v.keys() == both_c.keys(), 'unequal two-way eligibility')
        differences = {k: int(v)-int(both_c[k]) for k, v in both_v.items()}
        contrasts[comparator] = {
            'paired_risk_difference': paired_interval(differences, draws, np.nanmean),
            'variable_only': sum(v == 1 for v in differences.values()),
            'comparator_only': sum(v == -1 for v in differences.values()),
            'both': sum(v and both_c[k] for k, v in both_v.items()),
            'neither': sum(not v and not both_c[k] for k, v in both_v.items()),
            'gap_closure_differences': {}}
        for op in 'GN':
            var, control = cases['variable'][op], cases[comparator][op]
            audit.check(var.keys() == control.keys(), 'unequal removal eligibility')
            contrast = {}
            for target_type in ['original', 'adjusted']:
                field = target_type+'_closed'
                differences = {k: v[field]-control[k][field] for k, v in var.items()
                               if field in v and field in control[k]}
                contrast[target_type] = paired_interval(differences, draws, np.nanmedian)
            contrasts[comparator]['gap_closure_differences'][op] = contrast
    return {'arms': summary, 'variable_minus_uniform': contrasts}


def score(folder):
    done = json.loads((folder/'completed.json').read_text())
    audit.check(done['pin_sha256'] == audit.digest(run.PINS), 'changed registration')
    for name, expected in json.loads(run.PINS.read_text())['files'].items():
        audit.check(audit.digest(run.model.ROOT/name) == expected, 'changed pin '+name)
    parents = run.parent_rows()
    scales = run.model.make_cell().upper_bounds
    limits = {'physical_slack': 1e-9, 'budget_relative': 1e-9, 'end_rate': 1e-6,
              'solver_difference': 1e-6, 'parent_difference': 1e-6}
    maxima = dict.fromkeys(limits, 0.)
    exceptions, rows = [], []
    totals = Counter()
    cases = {t: {g: defaultdict(dict) for g in run.GAINS} for t in run.TEMPLATES}

    def verify(key, value, loc):
        maxima[key] = max(maxima[key], float(value))
        if value > limits[key] or not np.isfinite(value):
            exceptions.append([loc, key, float(value)])

    for template, s, p in run.groups():
        gains = run.model.gains(s, p)
        diagonal = 'variable' if template == 'adapted' else 'unit'
        with np.load(run.parent_case(parents, template, s, p)) as parent:
            initial = parent['y_op'][:65]
        x = initial[:64].reshape(16, 4)
        baseline = audit.classify(x)
        bdf = {}
        for method in run.methods(p):
            totals['files'] += 1
            end = {}
            with np.load(run.path_for(folder, template, s, p, method)) as f:
                audit.check(np.array_equal(f['original'], initial) and np.array_equal(gains, f['gains']),
                            'different starting state or gain draw')
                audit.check(np.array_equal(f['times'], np.arange(0., 601., 5.)), 'sampling clock')
                specs = list(run.specifications(baseline, gains))
                audit.check(len(f.files) == 3+3*len(specs), 'unexpected trajectory inventory')
                for name, keep, assigned in specs:
                    loc = f'{template}/{s}/{p}/{method}/{name}'
                    target = name[-1] if name[-1] in 'GN' else None
                    omitted = np.flatnonzero(baseline == target)[:2] if target else []
                    survivors = np.setdiff1d(np.arange(16), omitted)
                    expected_ids = np.arange(16) if 'sham' in name else survivors
                    audit.check(np.array_equal(keep, expected_ids), 'incorrect retained cells: '+loc)
                    if name.startswith('mean'):
                        audit.check(np.allclose(assigned, gains[survivors].mean(), rtol=1e-15, atol=0),
                                    'incorrect matched scalar gain: '+loc)
                    elif name.startswith('variable'):
                        audit.check(np.array_equal(assigned, gains[expected_ids]), 'variable gain: '+loc)
                    else:
                        audit.check(np.all(assigned == 1), 'unit gain: '+loc)
                    path = f[name]
                    n = len(keep)
                    labels = audit.classify(path[:, :4*n].reshape(-1, n, 4))
                    end[name] = labels[-1]
                    y0 = np.r_[x[keep].ravel(), initial[-1], 0., 0.]
                    audit.check(np.array_equal(f[name+'_indices'], keep) and
                                np.array_equal(f[name+'_gains'], assigned) and
                                np.array_equal(path[0], y0) and path.shape == (121, 4*n+3) and
                                np.isfinite(path).all(), 'invalid trace: '+loc)
                    pool = run.model.X.Pool([run.model.make_cell(v) for v in assigned], run.model.ligand())
                    for key, value in run.model.X.path_checks(pool, f['times'], path, y0).items():
                        verify(key, value, loc)
                    if np.any(labels[-21:] != labels[-1]):
                        exceptions.append([loc, 'late_marker_change'])
                    scale = np.r_[np.tile(scales, n), 1.]
                    if method == 'BDF':
                        bdf[name] = path[:, :-2]
                        if name.startswith(diagonal+'_'):
                            op = name.split('_')[-1]
                            op = 'sham' if op == 'sham' else 'remove_'+op
                            with np.load(run.parent_case(parents, template, s, p, op)) as previous:
                                old = previous['y'][:, :-2]
                            verify('parent_difference', np.max(np.abs(old-bdf[name])/scale), loc)
                            if np.any(audit.classify(old[:, :4*n].reshape(-1, n, 4)) != labels):
                                exceptions.append([loc, 'parent_class_disagreement'])
                            totals['parent_replays'] += 1
                    else:
                        verify('solver_difference', np.max(np.abs(path[:, :-2]-bdf[name])/scale), loc)
                        previous_end = audit.classify(bdf[name][-1, :4*n].reshape(n, 4))
                        if np.any(previous_end != labels[-1]):
                            exceptions.append([loc, 'solver_endpoint_disagreement'])
                        totals['solver_pairs'] += 1
                    totals['trajectories'] += 1
            if method == 'BDF':
                for target in 'GN':
                    removed = np.flatnonzero(baseline == target)[:2]
                    if len(removed) < 2:
                        totals['infeasible_removals'] += 1
                        continue
                    keep = np.flatnonzero(~np.isin(np.arange(16), removed))
                    for gain in run.GAINS:
                        sham = end[run.sham_key(gain, target)]
                        treated = end[gain+'_'+target]
                        result = response(baseline, keep, treated, sham, target)
                        cases[template][gain][target][s, p] = result
                        rows.append(dict(template=template, spread=s, history=p, gain=gain, target=target,
                                         original=baseline.tolist(), kept=keep.tolist(), treated=treated.tolist(),
                                         sham=sham.tolist(), **result))
    audit.check(totals['files'] == done['groups'] and totals['trajectories'] == done['trajectories'],
                'incomplete experiment')
    return {'counts': dict(totals), 'qualified': not exceptions, 'exceptions': exceptions,
            'maxima': maxima, 'limits': limits, 'by_template': {k: summaries(v) for k, v in cases.items()}}, rows


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path)
    parser.add_argument('--report', type=Path, required=True)
    args = parser.parse_args()
    summary, details = score(args.folder)
    write_json(args.report, summary)
    write_json(args.report.with_name('preparations.json'), details)
