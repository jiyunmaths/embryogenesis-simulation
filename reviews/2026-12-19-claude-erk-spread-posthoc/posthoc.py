"""POST HOC description of erk-spread-v1 (not part of the registered scoring).
The registered verifier scores only S1 (false: control 1501 failed at t 12.5) and leaves S2-S13 unscoreable.  This reads
summary.json (written by the study, checked against the pinned verifier) and tabulates the 14 clean runs.
Usage: python3 -I posthoc.py"""
import json
D = '/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/erk-spread-v1/'
st = json.load(open(D + 'summary.json'))['stats']; R = st['runs']; F = st['frozen']
seeds = ['1501', '1502', '1503', '1504', '1505']; ks = seeds[1:]
def row(name, r):
    return f"{name:20s} ICM {r['icm']:3d}  GATA6 {r['gata6']:3d}  NANOG {r['nanog']:3d}  undecided {r['undecided']:2d}  PrE {r['pre']:.3f}  EPI {r['epi']:.3f}"
print('1. Shares at t 27 (PrE = GATA6-high share of ICM-class cells)')
for k in seeds:
    print('--', k); print(row('frozen control', F[k]))
    for a in ('spread_control', 'spread_fgf4_half', 'spread_gata6_half'):
        n = f'{a}-{k}'; print(row(a, R[n]) if n in R else f'{a:20s} (run failed: no file)')
print('\n2. Kept ratio = arm PrE / the same history\'s spread control (1501 has no spread control)')
for a in ('spread_fgf4_half', 'spread_gata6_half'):
    q = [R[f'{a}-{k}']['pre'] / R[f'spread_control-{k}']['pre'] for k in ks]
    g = [R[f'{a}-{k}']['gata6'] for k in ks]
    print(a, ' '.join(f'{k}:{x:.2f}({n} cells)' for k, x, n in zip(ks, q, g)),
          f'| ratio of summed shares {sum(R[a+"-"+k]["pre"] for k in ks)/sum(R["spread_control-"+k]["pre"] for k in ks):.2f}')
print('   (1501 against the frozen control, not registered: fgf4_half %.2f, gata6_half %.2f)' %
      (R['spread_fgf4_half-1501']['pre'] / F['1501']['pre'], R['spread_gata6_half-1501']['pre'] / F['1501']['pre']))
print('\n3. Spread control minus frozen control, PrE share:', ' '.join(f"{k}:{R['spread_control-'+k]['pre']-F[k]['pre']:+.3f}" for k in ks))
print('\n4. 64-89-cell table [NANOG, GATA6, undecided] %, embryo 17/35/48')
for k in ks:
    print(k, 'spread', [round(x, 1) for x in R['spread_control-' + k]['stages']['64-89']], 'frozen', [round(x, 1) for x in F[k]['stages']['64-89']])
print('\n5. Settling time and 10%/90% times (units): spread | frozen')
for k in ks:
    c = R['spread_control-' + k]; print(k, f"settle {c['settle']:.2f} t10 {c['t10']} t90 {c['t90']} | frozen settle {F[k]['settle']:.2f} t10 {F[k]['t10']:.2f} t90 {F[k]['t90']:.2f}")
print('\n6. Half Fgf4 at 32-63 cells [NANOG, GATA6, undecided] %')
for k in seeds: print(k, [round(x, 1) for x in R['spread_fgf4_half-' + k]['stages']['32-63']])
print('\n7. Lineage agreement with the 32-cell ancestor: observed | shuffled 95th percentile')
for k in ks:
    c = R['spread_control-' + k]['clone']; f = F[k]['clone']
    print(k, f"spread {c['agree']:.2f}|{c['shuffled95']:.2f}  frozen {f['agree']:.2f}|{f['shuffled95']:.2f}")
print('\n8. Strictly inside at 128 cells: spread | frozen')
for k in ks: print(k, round(R['spread_control-' + k]['at128']['strict'], 1), round(F[k]['at128']['strict'], 1))
print('\n9. Cavity water (pL) and inner-mass cosine at the end, all 14 clean runs')
for n, r in sorted(R.items()):
    if n not in st['unclean']: print(f"{n:24s} {r['water']:.0f} pL  cos {r['end']['cos']:.3f}")
