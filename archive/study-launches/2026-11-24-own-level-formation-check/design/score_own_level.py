"""Score own-level-formation-check-v1 from result.json. Written 24 Nov 2026, before registration and before any scored movie value existed."""
import json
import sys
from pathlib import Path

ITEMS = ('A1', 'A2', 'A3', 'B1_nominal', 'B1_robust', 'B2_nominal', 'B2_robust', 'B3_nominal', 'B3_robust', 'B4_nominal', 'B4_robust', 'B5', 'C1', 'checks_pass')


def outcomes(items, qualified):
    """C1 is not scored when no test embryo supplies levels."""
    out = {k: bool(items[k]) for k in ITEMS if k != 'checks_pass' and items[k] is not None}
    return dict(out, checks_pass=bool(qualified))


def reading(it):
    out = []
    out.append(f"A: {', '.join(u for u, k in (('NG-5', 'A1'), ('NG-7', 'A2'), ('NG-4', 'A3')) if it[k])} supplies levels; not proof of discrete types"
               if any(it[k] for k in ('A1', 'A2', 'A3')) else 'A: NG-4, NG-5 and NG-7 supply no levels')
    if not (it['A1'] or it['A2']):
        out.append('A: the test embryos contain no measurable resolved levels, so they cannot show formation of resolved identities')
    if it['B1_robust'] and it['B5']:
        out.append('B1+B5: both markers rise in more cells than shared brightness explains; rising coexpression is then a better explanation')
    elif it['B1_nominal'] and not it['B1_robust']:
        out.append('B1: floor- or factor-dependent; no reading (co-rise not established)')
    else:
        out.append('B1/B5: co-rise not established')
    for k, s in (('B2', 'GATA6 loss'), ('B3', 'NANOG loss')):
        out.append(f'{k}: {s} exceeds the circuit' if it[f'{k}_robust'] else f'{k}: floor- or factor-dependent; no reading' if it[f'{k}_nominal'] else f'{k}: no detectable excess')
    if not it['B2_robust'] and not it['B3_robust'] and not it['B2_nominal'] and not it['B3_nominal']:
        out.append('B2+B3: no detectable loss within 16 h; not evidence against later loss')
    out.append('B4: GATA6 appears where the circuit does not raise it' if it['B4_robust'] else 'B4: floor- or factor-dependent; no reading' if it['B4_nominal'] else 'B4: no detectable excess')
    out.append('C1: not available' if it['C1'] is None else 'C1: those founders are not coexpressing at entry; formation from coexpression is not observable there'
               if it['C1'] else 'C1: at least half enter coexpressing in some passing embryo')
    return out


def brier(prob, outcome):
    if set(prob) != set(outcome):
        raise SystemExit('forecast entries differ from the scored outcomes')
    return sum((prob[k]-float(outcome[k]))**2 for k in outcome)/len(outcome)


def main(out, protocol='docs/own_level_formation_check_protocol.json', forecasts=None):
    res = json.loads((Path(out)/'result.json').read_text())
    p = forecasts or json.loads(Path(protocol).read_text())['forecast_probabilities']
    if set(p) != set(ITEMS):
        raise SystemExit('forecast entries differ from the scorer')
    print('qualified', res['qualified'], 'failed checks', [k for k, v in res['checks'].items() if not v])
    for u, v in res['part_a'].items():
        print(u, 'passes', v['passes'], 'cells', v['n'], {s: {k: f.get(k) for k in ('n_nanog_side', 'n_gata_side', 'ratio', 'gap', 'passes')} for s, f in v['floors'].items()})
    print('NG-4 EPI-1 on NANOG side', res['ng4_epi1_on_nanog_side'])
    for g, v in res['grid'].items():
        print(g, {k: round(x, 3) for k, x in v['mean'].items()}, 'lines', {k: round(x, 3) for k, x in v['lines'].items()}, v['items'],
              {u: round(e['eligible'], 1) for u, e in v['embryos'].items()})
    print('B5', {u: (round(v['icm']['corise'], 3), round(v['other']['corise'], 3), v['holds']) for u, v in res['b5'].items()}, 'C weights', res['c_weights'])
    for key in ('synthetic', 'limit_gaps', 'reported'):
        print(key, json.dumps(res[key]))
    o = outcomes(res['items'], res['qualified']); q = {k: p[k] for k in o}
    for k in o:
        print(f'{k:12s} p {q[k]:.2f} outcome {int(o[k])} sq {(q[k]-o[k])**2:.4f}')
    print('Brier', round(brier(q, o), 3), 'over', len(o))
    print('reading' if res['qualified'] else 'UNQUALIFIED: the reading below does not count', reading(res['items']))


if __name__ == '__main__':
    main(*sys.argv[1:])
