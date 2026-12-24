"""Independent re-scoring of blastocyst-live-lens-nucleation-v1 from the saved run files.

Written after registration and before any run had finished.  It does not import the runner.  Read-outs
are recomputed from each run's saved trace and event list, not taken from the runner's summary fields.
"""
import json
from pathlib import Path

OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-live-lens-nucleation-v1')
SEEDS, CONFIGS, DTS = (1311, 1312, 1313, 1314, 1315), ('base', 'sealed', 'narrow'), (.25, .125)
P = dict(L1=.75, L2=.70, L3=.55, L4=.80, L5=.65, L6=.55, L7=.85, L8=.70, L9=.50)


def read(s, c, d):
    p = OUT / 'runs' / f'{s}-{c}-dt{d:g}.json'
    if not p.exists():
        return None
    r = json.loads(p.read_text())
    if 'error' in r:
        return dict(valid=False, error=r['error'])
    tr, ev = r['trace'], r['events']
    at = lambda t: next((x for x in tr if abs(x['t'] - t) < 1e-9), None)
    opens = [e for e in ev if e['event'] == 'open']
    out = dict(first=opens[0] if opens else None, mark=at(21.), end=at(22.),
               crossing=next((x['t'] for x in tr if x['crossing']), None), opened=len({tuple(e['pair']) for e in opens}),
               closes=sum(e['event'] == 'close' for e in ev), labels=r['labels_end'], labels18=r['labels_18'],
               peak_open=max(x['open'] for x in tr), wall=r['wall'], dropped=r['dropped_pl'], remaps=r['remap_events'],
               realloc=r['reallocated_pl'])
    out['valid'] = r['budget_error'] < 1e-8 and not r['status'] and out['mark'] is not None and out['end'] is not None
    return out


def main():
    T = {(s, c, d): read(s, c, d) for s in SEEDS for c in CONFIGS for d in DTS}
    ok = lambda r: r is not None and r['valid']
    both = lambda c: [s for s in SEEDS if ok(T[(s, c, .25)]) and ok(T[(s, c, .125)])]
    fine = lambda c: [T[(s, c, .125)] for s in SEEDS if ok(T[(s, c, .125)])]
    fp = lambda r: tuple(r['first']['pair']) if r['first'] else None
    same = {c: sum(fp(T[(s, c, .25)]) is not None and fp(T[(s, c, .25)]) == fp(T[(s, c, .125)]) for s in both(c)) for c in CONFIGS}
    out = dict.fromkeys(P)
    out['L1'] = all(ok(r) for r in T.values())
    st = dict(valid=sum(ok(r) for r in T.values()), same_pair=same)
    if len(both('sealed')) >= 4:
        out['L2'] = same['sealed'] >= 4
        st['sealed_outer_inner'] = sum(r['first'] is not None and r['first']['kind'] == 1 for r in fine('sealed'))
        out['L5'] = st['sealed_outer_inner'] >= 4
    if len(both('base')) >= 4:
        out['L3'] = same['base'] <= 3
        st['same_labels'] = sum(T[(s, 'base', .25)]['labels'] == T[(s, 'base', .125)]['labels'] for s in both('base'))
        out['L9'] = st['same_labels'] >= 4
    single = [r['end']['share'] >= .8 for c in ('base', 'sealed') for r in fine(c)]
    if len(single) >= 8:
        out['L4'] = all(single)
    if len(fine('narrow')) >= 4:
        st['narrow_open'] = [r['end']['open'] for r in fine('narrow')]
        out['L6'] = sum(n >= 3 for n in st['narrow_open']) >= 4
    if len(fine('base')) >= 4:
        out['L7'] = all(T[(s, 'base', d)]['crossing'] is not None for s in SEEDS for d in DTS if ok(T[(s, 'base', d)]))
    prs = [(T[(s, c, .25)], T[(s, c, .125)]) for c in CONFIGS for s in both(c)]
    if len(prs) >= 12:
        gaps = [abs(a['first']['t'] - b['first']['t']) if a['first'] and b['first'] else None for a, b in prs]
        st['max_gap'] = max((g for g in gaps if g is not None), default=None)
        out['L8'] = all(g is not None and g <= .1 for g in gaps)
    sc = {k: v for k, v in out.items() if v is not None}
    summ = json.loads((OUT / 'summary.json').read_text())
    res = dict(stats=st, outcomes=out, brier=sum((P[k] - v)**2 for k, v in sc.items()) / len(sc) if sc else None,
               reported_outcomes=summ['outcomes'], reported_brier=summ['brier'], agree_with_runner=summ['outcomes'] == out,
               errors={f'{k}': v['error'][:200] for k, v in T.items() if v is not None and 'error' in v},
               missing=[str(k) for k, v in T.items() if v is None])
    (OUT / 'verification.json').write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))
    for c in CONFIGS:
        for s in SEEDS:
            for d in DTS:
                r = T[(s, c, d)]
                if not ok(r):
                    print(c, s, d, 'INVALID'); continue
                f, m, e = r['first'], r['mark'], r['end']
                lab = lambda x: '-'.join(x['label']) if x.get('label') else None
                print(c, s, d, 'first', None if not f else (round(f['t'], 3), '-'.join(f['pair']), 'k%d' % f['kind'], round(f['radius'], 2)),
                      '| t21 open %d %.2f pL sh %.2f %s' % (m['open'], m['water'] * 2.68, m['share'], lab(m)),
                      '| t22 open %d %.2f pL sh %.2f %s k%s r%s' % (e['open'], e['water'] * 2.68, e['share'], lab(e), e.get('kind'), round(e.get('radius', 0), 2)),
                      '| cross', r['crossing'], '| opened %d closes %d peak %d' % (r['opened'], r['closes'], r['peak_open']),
                      '| drop %.3g remaps %d | lab18=%s' % (r['dropped'], r['remaps'], T[(s, c, .25)]['labels18'] == T[(s, c, .125)]['labels18'] if ok(T[(s, c, .25)]) and ok(T[(s, c, .125)]) else None),
                      '| wall %.0f' % r['wall'])
    for s in SEEDS:
        a, b = T[(s, 'base', .25)], T[(s, 'base', .125)]
        if ok(a) and ok(b):
            print(s, 'labels differing at t=22 between steps:', sum(x != y for x, y in zip(a['labels'], b['labels'])), 'at t=18:', sum(x != y for x, y in zip(a['labels18'], b['labels18'])))


if __name__ == '__main__':
    main()
