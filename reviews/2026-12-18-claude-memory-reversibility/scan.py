import sys, json, time
sys.path.insert(0, 'reviews/2026-12-18-claude-memory-reversibility')
import replay as R
from concurrent.futures import ProcessPoolExecutor

LAWS = {'frozen': dict(R.FROZEN)}
for s in (2.6, 2.4, 2.3, 2.2, 2.1, 2.0): LAWS[f'strength {s}'] = dict(R.FROZEN, strength=s)
for c in (.9, .8, .75, .7, .65, .6): LAWS[f'ceiling {c}'] = dict(R.FROZEN, ceiling=c)
for f in (1, 2, 3, 4, 6, 10, 20): LAWS[f'fade {f}'] = dict(R.FROZEN, fade=float(f))
JOBS = [(h, name, law, arm, gain, t_end) for name, law in LAWS.items() for h in R.HIST
        for arm, gain, t_end in (('control', 0., 34.), ('control', 1.15, 27.), ('late_half', 1.15, 27.))]

if __name__ == '__main__':
    t0 = time.time()
    with ProcessPoolExecutor(3) as ex:
        res = list(ex.map(R.one, JOBS))
    out = [dict(history=h, law=n, arm=a, gain=g, summary=s) for h, n, a, g, s, _ in res]
    json.dump(out, open('reviews/2026-12-18-claude-memory-reversibility/scan.json', 'w'))
    print(len(out), 'runs', round(time.time() - t0), 's')
