import json, collections
B = '/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/cavity-growth-rescue-v1/'
def end(seed, arm, dt=0.0625, t=None):
    r = json.load(open(f'{B}{seed}-{dt:g}-{arm}.json')); s = r['snapshots']
    f = s[-1] if t is None else next(x for x in s if abs(x['t']-t) < 1e-9)
    return f['labels'], r
cnt = lambda L: tuple(sum(v == k for v in L.values()) for k in (0, 1, -1))
c, _ = end(1313, 'control'); s, _ = end(1313, 'slow'); cr, _ = end(1313, 'control_replay'); sr, _ = end(1313, 'slow_replay')
print('1313 end U/N/G control', cnt(c), 'slow', cnt(s), 'control_replay', cnt(cr), 'slow_replay', cnt(sr))
print('control_replay == slow_replay labels:', cr == sr, sum(cr[a] != sr[a] for a in cr))
d_s = {a for a in c if c[a] != s[a]}; d_cr = {a for a in c if c[a] != cr[a]}; d_sr = {a for a in c if c[a] != sr[a]}
print('slow targets', len(d_s), 'sham changes', len(d_cr), collections.Counter((c[a], cr[a]) for a in d_cr), 'overlap with slow targets', len(d_s & d_cr))
print('slow_replay changes', len(d_sr), collections.Counter((c[a], sr[a]) for a in d_sr), 'overlap', len(d_s & d_sr), 'same set as sham', d_cr == d_sr)
print('sham-only addresses', sorted(d_cr - d_s)); print('32-cell clones of sham changes', collections.Counter(a[:5] for a in d_cr))
# clones in control: label by 32-cell ancestor at end
by = collections.defaultdict(list)
for a, v in c.items(): by[a[:5]].append(v)
print('control end, 32-cell clones (N count of 4):', {k: sum(x == 1 for x in v) for k, v in sorted(by.items())})
by = collections.defaultdict(list)
for a, v in s.items(): by[a[:5]].append(v)
print('slow end:', {k: sum(x == 1 for x in v) for k, v in sorted(by.items())})
for t in (12., 16.5625, 20., 24.5625, 27., 34.5):
    print(t, {arm: cnt(end(1313, arm, t=t)[0]) for arm in ('control', 'slow', 'control_replay', 'slow_replay')})
# coarse step
for seed in (1311, 1312, 1313):
    for arm in ('control', 'slow', 'control_replay', 'slow_replay'):
        try:
            L, r = end(seed, arm, .125); print(seed, .125, arm, r['qualified'], cnt(L), 'vs fine control', sum(L[a] != end(seed, 'control')[0][a] for a in L))
        except FileNotFoundError: print(seed, .125, arm, 'missing')
for seed in (1311, 1312, 1314, 1315):
    print(seed, 'fine end', {arm: cnt(end(seed, arm)[0]) for arm in ('control', 'slow', 'control_replay', 'slow_replay')})
