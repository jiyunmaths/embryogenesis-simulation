"""Independent re-scoring of blastocyst-live-implicit-maintenance-v1 from the saved rows.

Written after registration and before the run finished; it does not change the registered scoring.
It recomputes each gate, the clock agreement, the verdicts and forecasts from the raw saved rows and
branch files (not via the runner's functions), and compares the live dt 0.5 trajectory with the v4
prescribed-geometry replay at common times.  Run from the repository root.
"""
import json
from pathlib import Path

OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-live-implicit-maintenance-v1')
V4 = Path('archive/study-reviews/2026-12-05-implicit-hydraulic-replay-v4/BDF-0.005-1-48/summary.json')
LIVE = Path('archive/study-reviews/2026-12-05-persistent-cavity-compartments/qualified/persistent/branches')
REPLAY_MIN = 85.422435


def load(tag):
    p = OUT / 'runs' / f'{tag}.json'
    return json.loads(p.read_text()) if p.exists() else None


def my_gate(r):
    if r is None or r.get('error'):
        return dict(passed=False, reason=None if r is None else r.get('error'))
    rows = sorted(r['rows'] + r['boundary'], key=lambda x: x['t'])
    lab = rows[0]['label']
    fails = [x['t'] for x in rows if x['share'] < 0.8 or x['label'] != lab or (x['clearance'] or 0) < 0.01]
    cross = max([s['crossings'] for s in r['stats']] + [0])
    film = r['film_error'] is not None and abs(r['film_error']) <= 1e-10
    return dict(passed=not fails and cross == 0 and r['native_rejections'] == 0 and film, label=lab,
                n_rows=len(rows), first_fail=fails[0] if fails else None,
                min_share=min(x['share'] for x in rows), final_share=rows[-1]['share'],
                final_label=rows[-1]['label'], crossings=cross, film_ok=film)


def my_agree(a, b):
    if a is None or b is None or a.get('error') or b.get('error'):
        return None
    oa = {round(x['t'], 9): x for x in a['rows'] if x.get('kind') == 'observation'}
    ob = {round(x['t'], 9): x for x in b['rows'] if x.get('kind') == 'observation'}
    common = sorted(set(oa) & set(ob))
    d = max(abs(oa[t]['share'] - ob[t]['share']) * 100 for t in common)
    same = all(oa[t]['label'] == ob[t]['label'] for t in common)
    return dict(agree=same and d <= 0.1, max_pp=d, same_label=same, n=len(common))


def main():
    runs = {(d, h): load(f'dev{d:g}-max{h:g}') for d in (0.5, 0.25) for h in (0.005, 0.0025)}
    gates = {k: my_gate(v) for k, v in runs.items()}
    agree = {d: my_agree(runs[(d, 0.005)], runs[(d, 0.0025)]) for d in (0.5, 0.25)}
    verd = {}
    for d in (0.5, 0.25):
        a, b = gates[(d, 0.005)], gates[(d, 0.0025)]
        if agree[d] is None or not agree[d]['agree'] or a['passed'] != b['passed']:
            verd[d] = 'unresolved'
        else:
            verd[d] = 'yes' if a['passed'] else 'no'
    out = dict(M1=None if verd[0.5] == 'unresolved' else verd[0.5] == 'yes',
               M2=None if verd[0.25] == 'unresolved' else verd[0.25] == 'yes')
    g = gates[(0.5, 0.005)]
    out['M3'] = None if 'min_share' not in g else abs(g['min_share'] * 100 - REPLAY_MIN) <= 1.0
    out['M4'] = None if None in agree.values() else all(x['agree'] for x in agree.values())
    lm = []
    for d in (0.5, 0.25):
        r = runs[(d, 0.005)]
        if r is None or not r.get('branch'):
            lm.append(None)
            continue
        mine = json.loads(Path(r['branch']).read_text())
        ref = json.loads((LIVE / f'{d:g}-1.json').read_text())
        lm.append(mine['snapshots'][-1]['labels'] == ref['snapshots'][-1]['labels'] and
                  [f['final_match'] for f in mine['families']] == [f['final_match'] for f in ref['families']])
    out['M5'] = None if None in lm else all(lm)
    # live vs prescribed replay at dt 0.5, max step 0.005
    cmp = None
    r = runs[(0.5, 0.005)]
    if r is not None and not r.get('error'):
        rep = {round(x['t'], 9): x for x in json.loads(V4.read_text())['samples']}
        live = {round(x['t'], 9): x for x in r['rows'] if x.get('kind') == 'observation'}
        common = sorted(set(rep) & set(live))
        cmp = dict(n=len(common),
                   max_share_difference_pp=max(abs(rep[t]['share'] - live[t]['share']) * 100 for t in common),
                   same_label=all(rep[t]['label'] == live[t]['label'] for t in common),
                   live_end=live[common[-1]]['share'], replay_end=rep[common[-1]]['share'])
    summ = json.loads((OUT / 'summary.json').read_text())
    rep_out = (summ.get('score') or {}).get('outcomes')
    res = dict(independent=out, reported=rep_out, agree_with_runner=rep_out == out, verdicts=verd,
               reported_verdicts=(summ.get('score') or {}).get('verdicts'), gates={f'{k}': v for k, v in gates.items()},
               clock_agreement=agree, live_vs_replay=cmp, check=summ.get('check'),
               reproduction=summ.get('reproduction_to_t43'))
    (OUT / 'verification.json').write_text(json.dumps(res, indent=1, default=str))
    print(json.dumps(res, indent=1, default=str)[:6000])


if __name__ == '__main__':
    main()
