"""Independent check of polarity-sign-swap-v1.  Written before any outcome was read.

Reads the run records and Codex's single-pair records (te-icm-single-pair-swap-v1) directly, checks each record's
intervention (assigned polarity, sign switch at the birth, k), recomputes every count and forecast with its own code
and compares with summary.json.  Imports nothing from the study.
"""
import json
from collections import defaultdict
from pathlib import Path

B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT, SINGLE = B / 'polarity-sign-swap-v1', B / 'te-icm-single-pair-swap-v1'
ARMS = ('native_k', 'swap_k')
P = dict(S1=.85, S2=.80, S3=.70, S4=.90, S5=.60, S6=.75, S7=.65, S8=.45)
LIMIT = 8


def main():
    s = json.loads((OUT / 'summary.json').read_text())
    codex = {}
    for p in sorted(SINGLE.glob('1*.json')):
        r = json.loads(p.read_text())
        codex[r['seed'], r['strength'], r['mother']] = r
    runs = {}
    for p in sorted((OUT / 'runs').glob('*.json')):
        r = json.loads(p.read_text())
        runs[r['seed'], r['strength'], r['mother'], r['arm']] = r
    ok = lambda r: r is not None and 'error' not in r
    tidy = lambda r: ok(r) and not r['quality']['lens_status'] and r['quality']['surface_area_max'] == 0.
    bad = []
    for k, r in runs.items():
        if not ok(r):
            print('failed', k, r['error'][:120])
            continue
        native = r['native_polarity']
        want = native[::-1] if r['arm'] == 'swap_k' else native
        if r['assigned'] != want or r['switch_time'] != r['birth'] or r['felt_steps'] <= 0 or abs(r['k'] - .725) > 1e-12:
            bad.append(k)
        if r['inward'] != codex[k[:3]]['inward'] or r['sisters'] != codex[k[:3]]['sisters']:
            bad.append(k)
    print('records with a wrong intervention:', bad)
    full = [p for p in sorted(codex) if all(ok(runs.get((*p, a))) for a in ARMS)]
    print('pairs', len(codex), 'with both arms', len(full), 'runs', len(runs), 'clean', sum(tidy(r) for r in runs.values()))

    def tally(get):
        inward = sum(1 for p in full if get(p)[codex[p]['inward']] > 0)
        outward = sum(1 for p in full if get(p)[1 - codex[p]['inward']] > 0)
        return inward, outward, sum(sum(get(p)) for p in full)

    t = {a: tally(lambda p, a=a: runs[(*p, a)]['inside']) for a in ARMS}
    t['codex_native'] = tally(lambda p: codex[p]['control_inside'])
    t['codex_swap'] = tally(lambda p: codex[p]['single_inside'])
    print('\narm | inward lineages with inside descendants | outward lineages | inside descendants')
    for a, v in t.items():
        print(a, '|', *v)
    hist = defaultdict(lambda: [0, 0, 0])
    strata = defaultdict(lambda: [0, 0, 0])
    for p in full:
        i = codex[p]['inward']
        for row in (hist[p[0]], strata[p[1], codex[p]['birth']]):
            row[0] += 1
            row[1] += runs[(*p, 'native_k')]['inside'][i] > 0
            row[2] += runs[(*p, 'swap_k')]['inside'][i] > 0
    print('\nhistory | pairs | native_k inward | swap_k inward')
    for h, v in sorted(hist.items()):
        print(h, '|', *v)
    print('\nstrength, birth | pairs | native_k | swap_k')
    for g, v in sorted(strata.items()):
        print(g, '|', *v)
    o = dict.fromkeys(P)
    o['S1'] = len(runs) == 2 * len(codex) and all(tidy(r) for r in runs.values())
    if len(codex) - len(full) <= LIMIT:
        (ni, no, nt), (si, so, st) = t['native_k'], t['swap_k']
        o['S2'] = si < ni
        o['S3'] = ni > t['codex_native'][0]
        o['S4'] = si < t['codex_swap'][0]
        o['S5'] = so >= 1
        o['S6'] = no == 0
        o['S7'] = sum(1 for v in hist.values() if v[2] < v[1]) >= 4
        o['S8'] = nt - st >= 10
    scored = {k: v for k, v in o.items() if v is not None}
    brier = sum((P[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    print('\nforecast | probability | outcome | summary.json')
    for k in P:
        print(k, '|', P[k], '|', o[k], '|', s['outcomes'][k])
    print('Brier', brier, 'summary', s['brier'], '| scored', len(scored), '| on the forecast side',
          sum((P[k] >= .5) == v for k, v in scored.items()), 'of', len(scored))
    arms = s['stats']['arms']
    same = (o == s['outcomes'] and not bad and (brier is None) == (s['brier'] is None)
            and (brier is None or abs(brier - s['brier']) < 1e-12)
            and all([arms[a]['inward'], arms[a]['outward'], arms[a]['inside']] == list(t[a]) for a in ARMS)
            and all([arms[a]['inward'], arms[a]['outward'], arms[a]['inside']] == list(t[a]) for a in ('codex_native', 'codex_swap')))
    print('MATCH' if same else 'MISMATCH')


if __name__ == '__main__':
    main()
