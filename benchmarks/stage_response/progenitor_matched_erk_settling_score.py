"""Audit saved continuation blocks and replace the three matched sets in the cohort."""
import argparse
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

from benchmarks.stage_response import progenitor_matched_erk_score as scoring
from benchmarks.stage_response import progenitor_matched_erk_settling as study
from embryo.reporting import write_json


def verify_path(branch, out, blocks, records, old):
    name = branch[-1]
    keep = old[name+'_indices']
    initial = old[name][0]
    prefix_end = old[name][-1]
    gain = old[name+'_gains']
    pool = study.parent.model.X.Pool([study.parent.model.make_cell(v) for v in gain], study.parent.model.ligand())
    n = len(keep)
    comparison_scale = np.r_[np.tile(study.parent.model.make_cell().upper_bounds, n), 1.]
    check = study.audit.check
    initial_labels = study.audit.classify(prefix_end[:4*n].reshape(n, 4))
    last = {'BDF': prefix_end}
    windows = []
    ever_changed = False
    max_discrepancy = 0.
    for end in blocks:
        path = study.filename(out, end, branch)
        rec = records[end][branch]
        check(study.audit.digest(path) == rec['sha256'], 'changed continuation: '+str(path))
        with np.load(path) as saved:
            times = saved['times']
            check(np.array_equal(times, np.arange(end-study.BLOCK, end+1, 5)), 'clock')
            if len(last) == 1:
                prefix = saved['reference_prefix']
                check(np.array_equal(prefix[0], initial) and prefix.shape == old[name].shape,
                      'reference prefix initial state or shape')
                prefix_error = np.max(np.abs(prefix[:, :-2]-old[name][:, :-2])/comparison_scale)
                check(prefix_error <= 1e-6 and np.array_equal(study.marker_history(prefix, n),
                                                             study.marker_history(old[name], n)), 'parent replay')
                last['Radau'] = prefix[-1]
            checks = []
            for method in ('BDF', 'Radau'):
                trace = saved[method]
                check(np.array_equal(trace[0], last[method]) and
                      trace.shape == (len(times), 4*n+3) and np.all(np.isfinite(trace)), 'restart')
                cumulative = n*(trace[:, -3]-initial[-3])-(trace[:, -2]-trace[:, -1])
                check(np.max(np.abs(cumulative))/max(1., n*abs(initial[-3])) <= 1e-9, 'cumulative budget')
                increments = trace[:, -3:]-trace[0, -3:]
                residual = n*increments[:, 0]-increments[:, 1]+increments[:, 2]
                check(np.max(np.abs(residual))/max(1., n*abs(trace[0,-3])) <= 1e-9, 'block budget')
                phys = trace[:, :-2]/np.maximum(pool.scale(), initial[:-2])
                check(phys.min() >= -1e-9 and phys.max() <= 1+1e-9, 'physical box')
                labels = study.marker_history(trace, n)
                ever_changed |= bool(np.any(labels != initial_labels))
                tail = times >= end-study.WINDOW
                check(tail.sum() == 21, 'tail sampling')
                rates = np.array([pool.physical_rhs(v) for v in trace[tail]])/pool.scale()
                max_rate = float(np.max(np.abs(rates)))
                span = float(np.max(np.ptp(trace[tail, :-2], axis=0)/pool.scale()))
                stable_classes = bool(np.all(labels[tail] == labels[-1]))
                checks.append({'rate': max_rate, 'span': span, 'constant_classes': stable_classes,
                               'settled': max_rate <= 1e-6 and span <= 1e-6 and stable_classes})
                check(all(value == rec['solvers'][method][k] for k, value in checks[-1].items()),
                      'window recount')
                last[method] = trace[-1]
            disagreement = np.max(np.abs(saved['BDF'][:, :-2]-saved['Radau'][:, :-2])/comparison_scale)
            check(disagreement <= 1e-6 and np.array_equal(study.marker_history(saved['BDF'][-1:], n),
                                                         study.marker_history(saved['Radau'][-1:], n)), 'solver pair')
            max_discrepancy = max(max_discrepancy, float(disagreement))
            windows.append({'end': end, 'pass': all(c['settled'] for c in checks),
                            'rate': max(c['rate'] for c in checks), 'span': max(c['span'] for c in checks)})
    final = study.audit.classify(last['BDF'][:4*n].reshape(n, 4))
    return {'windows': windows, 'ever_changed_class': ever_changed, 'original': initial_labels.tolist(),
            'final': final.tolist(), 'changed_final': int((final != initial_labels).sum()),
            'max_solver_difference': max_discrepancy,
            'first_window_pass': next(w['end'] for w in windows if w['pass']),
            'first_confirmed': next(b['end'] for a,b in zip(windows,windows[1:]) if a['pass'] and b['pass'])}


def cohort(rows):
    prepared = {k: {g: defaultdict(dict) for g in study.parent.GAINS} for k in study.parent.TEMPLATES}
    for r in rows:
        prepared[r['template']][r['gain']][r['target']][r['spread'], r['history']] = r
    return {k: scoring.summaries(v) for k,v in prepared.items()}


def score(out):
    check = study.audit.check
    pins = json.loads(study.PINS.read_text())
    for name, expected in pins['files'].items():
        check(study.audit.digest(study.ROOT/name) == expected, 'changed input: '+name)
    complete = json.loads((out/'completed.json').read_text())
    check(complete['pin_sha256'] == study.audit.digest(study.PINS), 'pin manifest')
    blocks = list(range(study.START+study.BLOCK, complete['stop']+1, study.BLOCK))
    keys = set(study.branches())
    check(len(keys) == complete['paths'] and len(blocks) >= 2, 'incomplete path inventory')
    records = {}
    for end in blocks:
        rows = json.loads((out/f't{end}'/'checks.json').read_text())
        records[end] = {tuple(r['branch']): r for r in rows}
        check(len(rows) == len(keys) and records[end].keys() == keys, 'incomplete block')
    data = {}
    affected = set(study.affected())
    for group in sorted(affected):
        with np.load(study.parent.path_for(study.SOURCE, *group, 'BDF')) as old:
            for branch in sorted(k for k in keys if k[:3] == group):
                data[branch] = verify_path(branch, out, blocks, records, old)
    all_pass = [all(r['windows'][i]['pass'] for r in data.values()) for i in range(len(blocks))]
    check(next(i for i in range(1,len(all_pass)) if all_pass[i] and all_pass[i-1]) == len(blocks)-1,
          'incorrect stopping checkpoint')
    baseline = json.loads((study.PRIOR/'result.json').read_text())
    rows = json.loads((study.PRIOR/'preparations.json').read_text())
    check(cohort(rows) == baseline['by_template'], 'could not reproduce original cohort')
    latest, changes = [], []
    for r in rows:
        group = (r['template'], r['spread'], r['history'])
        if group not in affected:
            latest.append(r)
            continue
        arm, target = r['gain'], r['target']
        treatment = data[(*group, arm+'_'+target)]
        sham = data[(*group, study.parent.sham_key(arm, target))]
        check(r['treated'] == treatment['original'] and r['sham'] == sham['original'], 'mismatched original rows')
        initial, keep = np.array(r['original']), np.array(r['kept'])
        before = scoring.response(initial, keep, np.array(r['treated']), np.array(r['sham']), target)
        check(all(r[k] == v for k,v in before.items()), 'original score mismatch')
        updated = scoring.response(initial, keep, np.array(treatment['final']), np.array(sham['final']), target)
        # Construct afresh so an undefined final share cannot inherit an old score.
        clean = {k: r[k] for k in ('template','spread','history','gain','target','original','kept')}
        latest.append(dict(clean, treated=treatment['final'], sham=sham['final'], **updated))
        changes.append({'preparation': group, 'arm': arm, 'target': target, 'before': before, 'after': updated})
    summary = cohort(latest)
    return {'qualified_followup': True, 'stop': complete['stop'], 'blocks': complete['blocks'],
            'paths': {'/'.join(map(str,k)):v for k,v in data.items()}, 'affected_rows': changes,
            'cohort_rows': len(rows), 'cohort_identical_to_600': summary == baseline['by_template'],
            'by_template': summary}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path)
    parser.add_argument('report', type=Path)
    args = parser.parse_args()
    write_json(args.report, score(args.folder))
