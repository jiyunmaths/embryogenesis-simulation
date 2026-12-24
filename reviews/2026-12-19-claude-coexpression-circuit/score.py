"""Scoring of prediction.md (sha256 in prediction.sha256) against grid.json and bgrid.json.
The five criteria are applied exactly as registered.  Usage: python3 -I score.py"""
import json
G = json.load(open('grid.json')); B = json.load(open('bgrid.json'))
ALL = dict(G, **B)

def crit(rec):
    w, h, z, kept = rec['wild'], rec['half'], rec['null'], rec['kept']
    c = {1: w['unres_max'] >= .5 and w['unres_end'] < .25,
         2: .40 <= kept <= .60,
         3: .40 <= w['pre_end'] <= .60,
         4: None if w['auc'] is None else (.57 <= w['auc'] <= .76),
         5: z['pre_end'] == 0.}
    return c
print('Five embryo criteria, as registered.  "." = fails, "+" = passes, "?" = not scoreable.\n')
print(f"{'circuit | noise | gain':30s} {'c1 stage':>9s} {'c2 dose':>8s} {'c3 wild':>8s} {'c4 AUC':>7s} {'c5 null':>8s}  passed")
rows = []
for k, rec in ALL.items():
    c = crit(rec)
    mark = lambda v: '?' if v is None else ('+' if v else '.')
    p = sum(1 for v in c.values() if v)
    rows.append((k, p, c, rec))
    print(f"{k:30s} {mark(c[1]):>9s} {mark(c[2]):>8s} {mark(c[3]):>8s} {mark(c[4]):>7s} {mark(c[5]):>8s}  {p}/5")
best = max(r[1] for r in rows)
print(f"\nbest: {best}/5, reached by " + ', '.join(k for k, p, _, _ in rows if p == best))
print('\nDuration of the progenitor stage (units with at least half the cells unresolved); the embryo keeps its')
print('double-positive stage about 15 frozen-model units (24 h at 1.6 h per unit):')
for k, p, c, rec in rows:
    if '|ou|' in k:
        print(f"   {k:30s} stage {rec['wild']['stage']:5.1f}   unresolved at the end {rec['wild']['unres_end']:.2f}")
print('\nRegistered items:')
A115 = ALL['A frozen|ou|1.15']; A115f = ALL['A frozen|fixed|1.15']
print(f"   Q7: frozen at its own gain 1.15, kept(fixed) {A115f['kept']:.2f} vs kept(OU) {A115['kept']:.2f},"
      f" difference {abs(A115f['kept'] - A115['kept']):.2f} -> {'TRUE' if abs(A115f['kept']-A115['kept'])>.10 else 'FALSE'}")
B115 = ALL['B|ou|1.15']
print(f"   Q4: Bessonnard OU, unresolved max {B115['wild']['unres_max']:.2f} -> {'TRUE' if B115['wild']['unres_max']>=.5 else 'FALSE'}")
print(f"   Q5: Bessonnard OU at its published gain, kept {B115['kept']:.2f} -> {'TRUE' if B115['kept']<.25 else 'FALSE'}")
print(f"   Q6: no circuit passes all five -> {'TRUE' if best < 5 else 'FALSE'}")
print(f"   Q8: at least one passes four -> {'TRUE' if best >= 4 else 'FALSE'}")
soft = [rec['wild']['stage'] for k, _, _, rec in rows if k.startswith('C soft|ou')]
froz = [rec['wild']['stage'] for k, _, _, rec in rows if k.startswith('A frozen|ou')]
print(f"   Q9: soft keeps coexpression over a wider band: soft stage {min(soft):.1f}-{max(soft):.1f} vs"
      f" frozen {min(froz):.1f}-{max(froz):.1f} -> {'TRUE' if min(soft) > max(froz) else 'FALSE'}")
