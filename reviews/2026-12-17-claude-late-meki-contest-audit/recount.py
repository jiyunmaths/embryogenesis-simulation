"""Independent recount of the late Saiz evaluation embryos (audit of late-meki-contest-v1).
Reads the source table and the split metadata directly; imports nothing from the contest or the benchmark."""
import csv, hashlib, json, statistics as st
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
SRC = ROOT / 'source' / 'FGF_all_pooled_trans.csv'
print('source sha256', hashlib.sha256(SRC.read_bytes()).hexdigest())
records = [r for r in json.loads((ROOT / 'prepared' / 'split.json').read_text())['records'] if r['split'] == 'evaluation']
ids = {r['Embryo_ID']: r for r in records}
cells, total = defaultdict(list), Counter()
with SRC.open(newline='') as f:
    reader = csv.DictReader(f)
    cols = reader.fieldnames
    for row in reader:
        if row['Embryo_ID'] in ids:
            total[row['Embryo_ID']] += 1
            if row['TE_ICM'] == 'ICM':
                cells[row['Embryo_ID']].append(row)
print('columns', cols)
emb = {}
for e, rows in sorted(cells.items()):
    c = Counter(r['Identity.km'] for r in rows)
    seen, dup = set(), 0
    for r in rows:
        dup += r['Cell_ID'] in seen
        seen.add(r['Cell_ID'])
    uniq = Counter({k: 0 for k in c})
    done = set()
    for r in rows:
        if r['Cell_ID'] not in done:
            uniq[r['Identity.km']] += 1
            done.add(r['Cell_ID'])
    emb[e] = dict(icm=len(rows), counts=dict(c), p=c['EPI'] / len(rows), p_unique=uniq['EPI'] / len(done), dup=dup, rows=total[e],
                  cellcount=rows[0].get('Cellcount'), decided=c['EPI'] / max(c['EPI'] + c['PRE'], 1), pre=c['PRE'] / len(rows))
    r = ids[e]
    print(f"{e:16s} {r['Regime']} {r['Treatment']:8s} {r['Experiment']:11s} cells {emb[e]['cellcount']:>4s} ICM {len(rows):3d} "
          f"EPI {c['EPI']:3d} PRE {c['PRE']:3d} DP {c['DP']:2d} DN {c['DN']:2d} | EPI/ICM {emb[e]['p']:.3f} PRE/ICM {emb[e]['pre']:.3f} dup {dup}")
out = {}
for key in ('p', 'p_unique', 'pre', 'decided'):
    lit = defaultdict(lambda: defaultdict(list))
    for e, v in emb.items():
        r = ids[e]
        lit[(r['Regime'], r['Experiment'])][r['Treatment']].append(v[key])
    rows = {k: (st.mean(a['Control']), st.mean(a['PD03_1'])) for k, a in sorted(lit.items())}
    out[key] = {}
    for regime in ('R4', 'R6'):
        sub = {k[1]: v for k, v in rows.items() if k[0] == regime}
        c, t = st.mean(v[0] for v in sub.values()), st.mean(v[1] for v in sub.values())
        eff = [v[1] - v[0] for v in sub.values()]
        out[key][regime] = dict(control=c, treated=t, effect=t - c, litters={k: [v[0], v[1], v[1] - v[0]] for k, v in sub.items()},
                                effect_se=(st.stdev(eff) / len(eff)**.5 if len(eff) > 1 else None))
        print(key, regime, 'control %.4f treated %.4f effect %+.4f' % (c, t, t - c), '| litters', {k: [round(x, 3) for x in v] for k, v in out[key][regime]['litters'].items()},
              '| SE of effect', None if out[key][regime]['effect_se'] is None else round(out[key][regime]['effect_se'], 3))
json.dump(dict(embryos=emb, summary=out), open(Path(__file__).with_name('recount.json'), 'w'), indent=1)
