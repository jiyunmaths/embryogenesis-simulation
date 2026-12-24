"""Score noise-gain-map-v1 from result.json. Written 24 Nov 2026, before registration and before any registered-seed trajectory existed."""
import json
import sys
from pathlib import Path

ITEMS = tuple(f'I{i}' for i in range(1, 11))+('checks_pass',)
HIGH, LOW = .65, .35


def point(S):
    return 'undefined' if S is None else 'gain decides which cells' if S >= HIGH else 'chance decides which cells' if S <= LOW else 'mixed'


def reading(it, batches):
    out = [f'{k}: S {v["S"] if v["S"] is None else round(v["S"], 3)} -> {point(v["S"])}' for k, v in batches.items() if not k.endswith('CV0.00')]
    if it['I6'] and it['I7']:
        out.append('I6+I7: noise breaks the symmetry without any pre-set difference across the tested noise range, in these two kinetics')
    if it['I8'] and (it['I6'] or it['I7']):
        out.append('I8 with I6 or I7: in the weak-noise limit the switch, not noise alone, breaks the symmetry')
    out.append('I5: CV x sqrt(Omega) is the one number to measure' if it['I5'] else 'I5 fails: gain spread and noise strength must be measured separately')
    out.append('I9: the shared pool holds the count' if it['I9'] else 'I9 fails: the count is not held steady at that point in every kinetics')
    if it['I1'] and it['I2']:
        out.append('I1+I2: kinetics-dependent; no single reading of the circuit')
    return out


def brier(prob, outcome):
    if set(prob) != set(ITEMS) or set(outcome) != set(ITEMS):
        raise SystemExit('forecast entries differ from the scorer')
    return sum((prob[k]-float(outcome[k]))**2 for k in ITEMS)/len(ITEMS)


def main(out, protocol='docs/noise_gain_map_protocol.json', forecasts=None):
    res = json.loads((Path(out)/'result.json').read_text())
    p = forecasts or json.loads(Path(protocol).read_text())['forecast_probabilities']
    print('qualified', res['qualified'], 'failed gates', [k for k, v in res['gates'].items() if not v], 'failures', res['failures'])
    print('gate values', json.dumps(res.get('gate_values')))
    if 'items' not in res:
        raise SystemExit('no items: the run did not complete')
    for k, v in res['all_batches'].items():
        print(k, {q: (round(x, 3) if isinstance(x, float) else x) for q, x in v.items()})
    print('kinetics passing the collapse', res['collapse_kinetics']); print('coarse verdicts', res['items_coarse'])
    o = dict({k: bool(v) for k, v in res['items'].items()}, checks_pass=bool(res['qualified']))
    for k in ITEMS:
        print(f'{k:12s} p {p[k]:.2f} outcome {int(o[k])} sq {(p[k]-o[k])**2:.4f}')
    print('Brier', round(brier(p, o), 3))
    print('reading' if res['qualified'] else 'UNQUALIFIED: the reading below does not count', *reading(o, res['all_batches']), sep='\n  ')


if __name__ == '__main__':
    main(*sys.argv[1:])
