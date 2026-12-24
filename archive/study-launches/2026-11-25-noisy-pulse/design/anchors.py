"""All 200 noise-off anchors and the six noise-off conditions: deterministic replays of outcomes Codex already published. No random stream is used."""
import json, sys
import numpy as np
from benchmarks.stage_response import noisy_pulse as N
N.warm(); jobs = N.all_jobs(conds=[(a, None) for a in N.ARMS]); rows, fail = N.execute(jobs, 4, {})
ok, v = N.anchor_gate(rows); r = [x for q in rows for rep in q['rest'] for x in rep]
print(json.dumps(dict(anchor=ok, per_arm=v, failures=fail, rest_rate=max(x[0] for x in r), eigenvalue=max(x[1] for x in r), settled=all(s == (True, True) for q in rows for s in q['settle']),
      identical_fresh=all(q.get('identical') for q in rows if q['job'][0] == 'fresh'), coarse_equal=all(np.array_equal(q['cls'][:, -1], q['coarse'][:, -1]) for q in rows),
      tail=all((np.concatenate([q['cls'], q['coarse']])[:, -101:] == np.concatenate([q['cls'], q['coarse']])[:, -1:]).all() for q in rows))))
