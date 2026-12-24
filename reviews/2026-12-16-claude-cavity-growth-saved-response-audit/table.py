"""Independent recount of the five-history table (own code; reads only the saved runs)."""
import json, sys
import numpy as np
B = '/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/cavity-growth-rescue-v1/'
START, STOP, DT = 9.125, 20.0, 0.0625

def load(seed, arm, dt=DT):
    r = json.load(open(f'{B}{seed}-{dt:g}-{arm}.json'))
    fr = []
    for s, w, e in zip(r['snapshots'], r['raw'], r['reading']):
        a = w['addresses']; assert list(s['labels']) == a and s['t'] == w['t'] == e['t']
        fr.append(dict(t=s['t'], water=s['water_pl'], lab=s['labels'], inn=dict(zip(a, s['inner'])),
                       raw=dict(zip(a, w['raw'])), read=dict(zip(a, e['read'])), st=dict(zip(a, s['state']))))
    return r, fr

def anc(a, d):
    while a not in d: a = a[:-1]
    return a

def at(fr, t): return next(f for f in fr if abs(f['t'] - t) < 1e-12)

out = {}
for seed in (1311, 1312, 1313, 1314, 1315):
    rc, c = load(seed, 'control'); rs, s = load(seed, 'slow')
    ct = un = ab = sg = 0.; aball = 0.
    for i in range(1, len(c)):
        p, q, z = c[i-1], c[i], s[i]
        if not (START <= p['t'] < STOP): continue
        h = q['t'] - p['t']
        for a in q['lab']:
            d = z['raw'][a] - q['raw'][a]
            ct += h; aball += h*abs(d)
            if p['lab'][anc(a, p['lab'])] == 0: un += h; ab += h*abs(d); sg += h*d
    end_c, end_s = c[-1]['lab'], s[-1]['lab']
    ch = {a: (end_c[a], end_s[a]) for a in end_c if end_c[a] != end_s[a]}
    row = dict(water20=(at(c, STOP)['water'], at(s, STOP)['water']), water_end=(c[-1]['water'], s[-1]['water']),
               unresolved_pct=100*un/ct, mean_abs_raw_unres=ab/un if un else None, mean_signed_raw_unres=sg/un if un else None,
               mean_abs_raw_all=aball/ct, endpoint_changes=len(ch),
               dirs={f'{k[0]}->{k[1]}': v for k, v in __import__('collections').Counter(ch.values()).items()},
               n_end=len(end_c), inner_end=(sum(c[-1]['inn'].values()), sum(s[-1]['inn'].values())),
               qualified=(rc['qualified'], rs['qualified']))
    # replay arms
    for arm in ('control_replay', 'slow_replay'):
        try:
            rr, f = load(seed, arm); e = f[-1]['lab']
            row[arm] = dict(q=rr['qualified'], vs_control=sum(e[a] != end_c[a] for a in e), vs_slow=sum(e[a] != end_s[a] for a in e))
        except FileNotFoundError: row[arm] = None
    # transient differences
    row['max_transient_label_diff'] = max(sum(x['lab'][a] != y['lab'][a] for a in x['lab']) for x, y in zip(c, s))
    row['first_label_diff'] = next((x['t'] for x, y in zip(c, s) if x['lab'] != y['lab']), None)
    # labels of control at start / t20 ; ICM
    for t in (START, 16.5625, STOP, c[-1]['t']):
        f, g = at(c, t), at(s, t)
        cnt = lambda fr_: tuple(sum(v == k for v in fr_['lab'].values()) for k in (0, 1, -1))
        row[f'UNG@{t}'] = (cnt(f), cnt(g), 'inner', sum(f['inn'].values()), sum(g['inn'].values()))
    # source and raw at t=20
    for t in (9.75, 10.9375, STOP):
        f, g = at(c, t), at(s, t)
        src = lambda fr_: sum(2.**-len(a)*fr_['st'][a][0] for a in fr_['lab'])
        row[f'src%@{t}'] = 100*(src(g)/src(f)-1); row[f'draw@{t}'] = float(np.mean(list(g['raw'].values())) - np.mean(list(f['raw'].values())))
    if ch:
        tg = sorted(ch); f0 = at(c, START)
        row['targets'] = tg
        row['sister_pairs'] = len({a[:-1] for a in tg}), all((a[:-1]+('1' if a[-1]=='0' else '0')) in ch for a in tg)
        ancs = sorted({anc(a, f0['lab']) for a in tg})
        row['anc_at_start'] = {a: (f0['lab'][a], f0['inn'][a]) for a in ancs}
        row['target_inner_end'] = dict(control=[c[-1]['inn'][a] for a in tg], slow=[s[-1]['inn'][a] for a in tg])
        ever = lambda fr_: sum(any(f['inn'][anc(a, f['lab'])] for f in fr_ if START <= f['t'] <= STOP) for a in tg)
        row['targets_ever_inside_during'] = dict(control=ever(c), slow=ever(s))
        row['anc_draw@9.75'] = {a: at(s, 9.75)['raw'][anc(a, at(s, 9.75)['lab'])] - at(c, 9.75)['raw'][anc(a, at(c, 9.75)['lab'])] for a in ancs}
        # endpoint marker levels of targets
        row['target_state_end'] = {a: (np.round(c[-1]['st'][a], 2).tolist(), np.round(s[-1]['st'][a], 2).tolist()) for a in tg[:4]}
    out[seed] = row
    print(seed); [print('  ', k, v) for k, v in row.items()]
json.dump(out, open(sys.argv[1], 'w'), indent=1, default=str)
