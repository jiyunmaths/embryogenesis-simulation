import sys, json, gzip, glob, numpy as np
sys.path.insert(0, '/tmp/claude-1000/s/496707558058/scratchpad/screen')
import screen_lib as S
out = {}
print('== frozen circuit on the grid: PrE % at full and half Fgf4 dose vs size of the per-cell spread in perceived signal')
for gm in (0., .01, .02, .03, .05, .075, .1, .15):
    a = S.ours_read(1., 1., gamma=gm, gain=1.15); b = S.ours_read(.5, 1., gamma=gm, gain=1.15)
    kept = b['pre']/a['pre'] if a['pre'] else float('nan')
    out[f'ours-{gm}'] = dict(full=a, half=b, kept=kept)
    print(f'  spread ±{100*gm:4.1f}%: full {100*a["pre"]:5.1f}  half {100*b["pre"]:5.1f}  kept {kept:.2f}   (half: undecided {100*b["und"]:.1f})')
print('== Bessonnard circuit at half Fgf4 dose with a larger spread')
for gm in (.2, .3):
    a = S.bess_read(S.P, gamma=gm); b = S.bess_read(dict(S.P, vsf=.3), gamma=gm)
    out[f'bess-{gm}'] = dict(full=a, half=b)
    print(f'  spread ±{100*gm:4.1f}%: full PrE {100*a["pre"]:5.1f}  half PrE {100*b["pre"]:5.1f}')
# spread of perceived signal across cells in the 3D runs
print('== 3D model: cell-to-cell spread of the signal each cell reads (coefficient of variation, half-range)')
O = '/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/half-dose-v1/runs/'
for name in ('fgf4_half-1501', 'gata6_half-1501', 'gata6_half-1503'):
    r = json.load(open(O + name + '.json')); rows = r['rows']
    for lo, hi in ((0, 4), (4, 7), (7, 9.5), (9.5, 16.5), (16.5, 24.5), (24.5, 27.1)):
        f = [np.asarray(x['f'], float) for x in rows if lo <= x['t'] < hi and x.get('f') is not None]
        if not f: continue
        cv = np.mean([v.std()/v.mean() for v in f]); hr = np.mean([(np.percentile(v, 90)-np.percentile(v, 10))/2/v.mean() for v in f])
        print(f'  {name:16s} t {lo:4.1f}-{hi:4.1f} cells {len(f[-1]):3d}: CV {100*cv:4.1f}%  10-90% half-range {100*hr:4.1f}%')
W = 'output/coupled-lead-cavity-withdrawal-v1/1501-0.0625/control-ligand.json.gz'
x = json.load(gzip.open('/home/sji/Documents/Programming/Python/embryogenesis-simulation/' + W))
e = x['17.000000000']; dl = np.asarray(e['delivered'], float); v = dl.mean(0)
print(f'  cavity-study control, t 17 (64 cells): CV {100*v.std()/v.mean():.1f}%  10-90% half-range {100*(np.percentile(v,90)-np.percentile(v,10))/2/v.mean():.1f}%')
print('  (a uniform spread of ±g has CV g/sqrt(3): ±10% -> CV 5.8%)')
json.dump(out, open(sys.argv[1], 'w'), indent=1, default=float)
