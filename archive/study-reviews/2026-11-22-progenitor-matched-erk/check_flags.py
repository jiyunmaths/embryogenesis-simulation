"""Post-run solver replay of the three flagged paths at the original horizon."""
import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response import progenitor_matched_erk as run
from benchmarks.stage_response.progenitor_repair_scoring import classify
from embryo.reporting import write_json


def main():
    here = Path(__file__).resolve().parent
    report = json.loads((here/'result.json').read_text())
    rows = json.loads((here/'preparations.json').read_text())
    data = run.PARENT.parent/run.NAME
    records = []
    flagged = set()
    for loc in sorted({e[0] for e in report['exceptions']}):
        template, s, p, method, name = loc.split('/')
        flagged.add((template, int(s), int(p)))
        with np.load(run.path_for(data, template, int(s), int(p), method)) as f:
            original = f[name]
            gain = f[name+'_gains']
            n = len(gain)
        pool = run.model.X.Pool([run.model.make_cell(g) for g in gain], run.model.ligand())
        ts, path = run.model.X.integrate(pool, original[0], 0., run.model.FOLLOW, 'Radau')
        a = classify(original[:, :4*n].reshape(-1, n, 4))
        b = classify(path[:, :4*n].reshape(-1, n, 4))
        changed = ts[1:][np.any(b[1:] != b[:-1], axis=1)]
        checks = run.model.X.path_checks(pool, ts, path, original[0])
        scale = np.r_[np.tile(run.model.make_cell().upper_bounds, n), 1.]
        records.append({'path': loc, 'max_normalized_difference': float(np.max(abs(path[:, :-2]-original[:, :-2])/scale)),
                        'all_sampled_classes_agree': bool(np.array_equal(a, b)),
                        'last_sampled_marker_change': float(changed[-1]) if changed.size else None,
                        'Radau_end_rate': checks['end_rate']})
    counts = {}
    for template in run.TEMPLATES:
        counts[template] = {}
        for arm in ('variable', 'mean'):
            by_prep = {}
            for r in rows:
                if (r['template'] != template or r['gain'] != arm or r['direction'] is None or
                    (template, r['spread'], r['history']) in flagged):
                    continue
                by_prep.setdefault((r['spread'], r['history']), []).append(r['direction'])
            both = [all(v) for v in by_prep.values() if len(v) == 2]
            counts[template][arm] = [sum(both), len(both)]
    write_json(here/'flagged_path_audit.json', {'replays': records, 'two_way_excluding_flagged_preparations': counts})


if __name__ == '__main__':
    main()
