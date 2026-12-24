import json, collections
S = json.load(open('scan.json'))
by = collections.defaultdict(dict)
for r in S: by[r['law']][(r['history'], r['arm'], r['gain'])] = r['summary']
H = ['1501', '1502', '1503', '1504', '1505']
def sh(x):
    n = x['icm']; return 100 * x['G_cells_icm'] / n, 100 * x['N_cells_icm'] / n, 100 * (n - x['G_cells_icm'] - x['N_cells_icm']) / n
print('ICM-class share changes, block at t=34 minus archived control at t=27 (points); mean over 5 histories [min..max of PrE]')
for law in ['frozen', 'strength 2.4', 'strength 2.3', 'ceiling 0.8', 'ceiling 0.75', 'fade 20', 'fade 10', 'fade 6', 'fade 4', 'fade 3', 'fade 2']:
    d = by[law]; dg, dn, du = [], [], []
    for h in H:
        b = sh(d[(h, 'control', 0.)]['34.0']); c = sh(d[(h, 'control', 1.15)]['27.0'])
        dg.append(b[0] - c[0]); dn.append(b[1] - c[1]); du.append(b[2] - c[2])
    m = lambda x: sum(x) / len(x)
    print('%-13s PrE %+6.1f [%+.0f..%+.0f]  EPI %+6.1f  unresolved %+6.1f' % (law, m(dg), min(dg), max(dg), m(dn), m(du)))
# frozen vs 3D archived late-MEK effects (G count share of inner marker class, t=34)
print('frozen replay PrE change per history at t=27 vs control:', [round(100*(by['frozen'][(h,'control',0.)]['27.0']['G_cells_icm']/by['frozen'][(h,'control',0.)]['27.0']['icm'] - by['frozen'][(h,'control',1.15)]['27.0']['G_cells_icm']/by['frozen'][(h,'control',1.15)]['27.0']['icm']),1) for h in H])
print('3D model late MEK (t=34, inhibited minus control PrE fraction):', {'1501': -2.0, '1502': -5.9, '1503': 6.9, '1505': -12.6}, '(1504 branch failed its conservation gate)')
