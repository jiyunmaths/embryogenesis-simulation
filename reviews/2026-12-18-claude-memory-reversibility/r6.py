"""Block from 24.5 (128 cells, the R6 start) to 33.875: does a constant fade lose PrE families when the embryo (Saiz 2016, 120-150 cells) does not?"""
import sys, numpy as np
sys.path.insert(0, 'reviews/2026-12-18-claude-memory-reversibility')
import replay as R
laws = {'frozen': dict(R.FROZEN), 'fade 20': dict(R.FROZEN, fade=20.), 'fade 10': dict(R.FROZEN, fade=10.), 'fade 6': dict(R.FROZEN, fade=6.), 'fade 3': dict(R.FROZEN, fade=3.)}
print('block from t 24.5 (128 cells): G-high ICM families lost at 33.875 / roots, and PrE share of ICM-class cells at 33.875 minus at 24.5 (points)')
for name, law in laws.items():
    lost = roots = 0; dsh = []
    for h in R.HIST:
        rows = [r for r in R.load(h, 'control') if r['t'] >= 24.5 - 1e-9]
        rows = R.extend(rows, 33.875)
        traj = R.replay(rows, int(h), law, 0.)
        s = R.summarise(traj, rows, [33.875])
        lost += s['33.875']['G_lost']; roots += s['roots']['G']
        a = np.array(traj[0]['labels']); icm0 = np.array([c == 'I' for c in rows[0]['cls']])
        b = np.array(traj[-1]['labels']); icm1 = np.array([c == 'I' for c in rows[-1]['cls']])
        dsh.append(100 * (((b == -1) & icm1).sum() / icm1.sum() - ((a == -1) & icm0).sum() / icm0.sum()))
    print(f'  {name:8s} lost {lost:2d}/{roots} ({100*lost/roots:4.1f}%)   PrE share change per history {[round(x,1) for x in dsh]} mean {np.mean(dsh):+.1f}')
