"""Score commitment-speed-v1 from result.json. Written 24 Nov 2026, before registration and before any registered-seed trajectory existed."""
import json
import sys
from pathlib import Path

ITEMS = tuple(f'S{i}' for i in range(1, 11))+('checks_pass',)


def reading(it):
    out = []
    if it['S2'] and it['S4']:
        out.append('S2+S4: a kinetic change reaches the 24 h window and keeps both lineages'+('; S1 also holds (8 h window)' if it['S1'] else ''))
    elif it['S2']:
        out.append('S2 without S4: fast commitment, but both lineages are not kept')
    else:
        out.append('S2 fails: the committed-cell time exceeds the 24 h window (S1 '+('holds' if it['S1'] else 'fails')+')')
    out.append('S6: the two-lineage result is mainly a readout of pre-set gain; commitment timing is addressed but symmetry breaking is not' if it['S6'] else 'S6 fails: fate does not track gain at the registered level')
    out.append('S5: noise suffices without pre-set gain' if it['S5'] else 'S5 fails: noise alone does not give both lineages')
    if it['S6'] and it['S5']:
        out.append('S5 and S6 both hold: gain is sufficient under spread and noise is sufficient without it; neither is shown to be the mechanism')
    if not it['S9']:
        out.append('S9 fails: the switch must persist')
    if not it['S10']:
        out.append('S10 fails: the control commits, so timing differences are not due to the switch alone')
    out.append('S3 '+('holds' if it['S3'] else 'fails')+', S7 '+('holds' if it['S7'] else 'fails')+', S8 '+('holds' if it['S8'] else 'fails'))
    return out


def brier(prob, outcome):
    if set(prob) != set(ITEMS) or set(outcome) != set(ITEMS):
        raise SystemExit('forecast entries differ from the scorer')
    return sum((prob[k]-float(outcome[k]))**2 for k in ITEMS)/len(ITEMS)


def main(out, protocol='docs/commitment_speed_protocol.json', forecasts=None):
    res = json.loads((Path(out)/'result.json').read_text())
    p = forecasts or json.loads(Path(protocol).read_text())['forecast_probabilities']
    print('qualified', res['qualified'], 'failed gates', [k for k, v in res['gates'].items() if not v], 'failures', res['failures'])
    print('gate values', json.dumps(res.get('gate_values')))
    if 'items' not in res:
        raise SystemExit('no items: the run did not complete')
    for k, v in res['all_batches'].items():
        print(k, {q: (round(x, 3) if isinstance(x, float) else x) for q, x in v.items()})
    print('item values', json.dumps(res['item_values'])); print('coarse verdicts', res['items_coarse'], 'same fate with and without noise', res['same_fate_with_and_without_noise'])
    o = dict({k: bool(v) for k, v in res['items'].items()}, checks_pass=bool(res['qualified']))
    for k in ITEMS:
        print(f'{k:12s} p {p[k]:.2f} outcome {int(o[k])} sq {(p[k]-o[k])**2:.4f}')
    print('Brier', round(brier(p, o), 3))
    print('reading' if res['qualified'] else 'UNQUALIFIED: the reading below does not count', reading(o))


if __name__ == '__main__':
    main(*sys.argv[1:])
