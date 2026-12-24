import json, collections
S = json.load(open('scan.json'))
by = collections.defaultdict(dict)
for r in S: by[r['law']][(r['history'], r['arm'], r['gain'])] = r['summary']
H = ['1501', '1502', '1503', '1504', '1505']
print('%-14s | block lost G fam t27 | t34 (per history)      pooled t34 | dPrE share t27 vs control (mean) | control lost | late-half lost' % 'law')
for law, d in by.items():
    roots = sum(d[(h, 'control', 0.)]['roots']['G'] for h in H)
    l27 = sum(d[(h, 'control', 0.)]['27.0']['G_lost'] for h in H); l34 = [d[(h, 'control', 0.)]['34.0']['G_lost'] for h in H]
    dshare = []
    for h in H:
        b = d[(h, 'control', 0.)]['27.0']; c = d[(h, 'control', 1.15)]['27.0']
        dshare.append(100 * (b['G_cells_icm'] / b['icm'] - c['G_cells_icm'] / c['icm']))
    cl = sum(d[(h, 'control', 1.15)]['27.0']['G_lost'] for h in H); hl = sum(d[(h, 'late_half', 1.15)]['27.0']['G_lost'] for h in H)
    print('%-14s | %2d/%d (%4.1f%%) | %s  %4.1f%% | %5.1f (%s) | %d | %d' % (
        law, l27, roots, 100 * l27 / roots, l34, 100 * sum(l34) / roots, sum(dshare) / 5, ' '.join('%+.0f' % x for x in dshare), cl, hl))
