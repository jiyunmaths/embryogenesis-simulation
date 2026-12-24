"""POST HOC look at polarity-sign-swap-v1 (written after the outcomes were read; nothing here is scored).

Reads the study's run records and Codex's single-pair records.  Asks:
- which pairs did not enter in native_k, and which entered in swap_k, by the sisters' native polarity;
- how the pair outcomes move against Codex's reference-sign runs;
- how long after the birth the inward sister first entered.
"""
import json
from collections import Counter
from pathlib import Path
from statistics import median

B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT, SINGLE = B / 'polarity-sign-swap-v1', B / 'te-icm-single-pair-swap-v1'

codex = {}
for p in sorted(SINGLE.glob('1*.json')):
    r = json.loads(p.read_text())
    codex[r['seed'], r['strength'], r['mother']] = r
runs = {}
for p in sorted((OUT / 'runs').glob('*.json')):
    r = json.loads(p.read_text())
    runs[r['seed'], r['strength'], r['mother'], r['arm']] = r

pairs = sorted(codex)
rows = []
for p in pairs:
    n, s, c = runs[(*p, 'native_k')], runs[(*p, 'swap_k')], codex[p]
    i = c['inward']
    rows.append(dict(pair=p, birth=c['birth'], p_in=n['native_polarity'][i], p_out=n['native_polarity'][1 - i],
                     nk=n['inside'][i] > 0, sk=s['inside'][i] > 0, cn=c['control_inside'][i] > 0,
                     cs=c['single_inside'][i] > 0, nk_first=n['first_inside'][i], sk_first=s['first_inside'][i],
                     cs_first=c['first_inside'][i], nk_ever=n['ever_inside'][i], sk_ever=s['ever_inside'][i],
                     out_ever=(n['ever_inside'][1 - i], s['ever_inside'][1 - i])))

print('POST HOC.  78 pairs.\n')
print('native polarity of the pair (inward, outward):')
print('  inward  median %.2f, range %.2f-%.2f' % (median(r['p_in'] for r in rows), min(r['p_in'] for r in rows),
                                                  max(r['p_in'] for r in rows)))
print('  outward median %.2f, range %.2f-%.2f' % (median(r['p_out'] for r in rows), min(r['p_out'] for r in rows),
                                                  max(r['p_out'] for r in rows)))
print('  pairs with the inward sister the less polar:', sum(r['p_in'] < r['p_out'] for r in rows))

print('\nnative_k entry by the inward sister\'s native polarity:')
for lo, hi in ((0, .25), (.25, .5), (.5, .75), (.75, 1.01)):
    g = [r for r in rows if lo <= r['p_in'] < hi]
    print('  p_in %.2f-%.2f: %2d pairs, %2d entered' % (lo, min(hi, 1), len(g), sum(r['nk'] for r in g)))

print('\nnative_k pairs that did not enter:')
for r in rows:
    if not r['nk']:
        print('  %s birth %.2f  p_in %.3f p_out %.3f  ever inside %s  codex native %s' % (
            r['pair'], r['birth'], r['p_in'], r['p_out'], r['nk_ever'], r['cn']))

print('\nswap_k pairs that entered (inward sister given the outward sister\'s polarity):')
for r in rows:
    if r['sk']:
        print('  %s birth %.2f  assigned to inward %.3f (her native %.3f)  first %.4g  native_k entered %s' % (
            r['pair'], r['birth'], r['p_out'], r['p_in'], r['sk_first'], r['nk']))
print('  swap_k ever inside but not at t 9.5:', sum(r['sk_ever'] and not r['sk'] for r in rows),
      '| native_k ever inside but not at t 9.5:', sum(r['nk_ever'] and not r['nk'] for r in rows))
print('  outward sister ever inside (native_k, swap_k):',
      sum(r['out_ever'][0] for r in rows), sum(r['out_ever'][1] for r in rows))

print('\npair outcome table, inward sister entered (reference sign -> corrected sign):')
print('  native :', dict(Counter((r['cn'], r['nk']) for r in rows)))
print('  swap   :', dict(Counter((r['cs'], r['sk']) for r in rows)))
print('  all four (codex native, codex swap, native_k, swap_k):')
for k, v in sorted(Counter((r['cn'], r['cs'], r['nk'], r['sk']) for r in rows).items()):
    print('   ', k, v)

print('\ntime from the birth to first entry, inward sister:')
for name, key, flag in (('native_k', 'nk_first', 'nk'), ('swap_k', 'sk_first', 'sk'), ('codex swap', 'cs_first', 'cs')):
    d = [r[key] - r['birth'] for r in rows if r[flag] and r[key] is not None]
    if d:
        print('  %-10s n %2d  median %.3f  range %.3f-%.3f' % (name, len(d), median(d), min(d), max(d)))
for b in (6.0, 6.75):
    d = [r['nk_first'] - r['birth'] for r in rows if r['nk'] and r['birth'] == b]
    print('  native_k, birth %.2f: n %2d median %.3f' % (b, len(d), median(d)))
