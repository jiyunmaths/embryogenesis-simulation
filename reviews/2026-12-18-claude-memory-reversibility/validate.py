import sys, time, numpy as np
sys.path.insert(0, 'reviews/2026-12-18-claude-memory-reversibility')
import replay as R
for arm in ('control', 'late_half'):
    for h in R.HIST:
        rows = R.load(h, arm); t0 = time.time()
        traj = R.replay(rows, int(h), R.FROZEN, 1.15)
        diff = [int((np.array(x['labels']) != np.array(r['labels'])).sum()) for x, r in zip(traj, rows)]
        mem = max(float(np.max(np.abs(np.array(x['memory']) - np.array(r['commitment'])))) for x, r in zip(traj, rows))
        print(arm, h, 'frames', len(rows), 'max label diffs in a frame', max(diff), 'diffs at t=27', diff[-1], 'max |memory error| %.2e' % mem, '%.0fs' % (time.time() - t0), flush=True)
