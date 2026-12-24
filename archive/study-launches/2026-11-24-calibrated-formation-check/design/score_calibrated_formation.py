"""Score calibrated-formation-check-v1 from result.json. Written 24 Nov, before registration and before any founder position existed."""
import json
import sys
from pathlib import Path

ITEMS = ('F1_nominal', 'F1_robust', 'F2_nominal', 'F2_robust', 'F3_nominal', 'F3_robust', 'F4_nominal', 'F4_robust', 'F5_nominal', 'checks_pass')


def reading(it):
    out = []
    out.append('F1: not at the circuit\'s coexpressing level (linear map)' if it['F1_robust'] else
               'F1: depends on reporter gain; no conclusion' if it['F1_nominal'] else 'F1: entry level compatible with the circuit under this map')
    if it['F2_robust'] and it['F3_robust']:
        out.append('F2+F3: cells move farther toward resolved identity than the circuit at this clock')
    elif it['F2_nominal'] != it['F2_robust'] or it['F3_nominal'] != it['F3_robust']:
        out.append('F2/F3: calibration-dependent; no reading')
    elif it['F2_robust']:
        out.append('F2 only: cells move without a detectable excess of resolved positions')
    elif not it['F3_robust']:
        out.append('F2 and F3 fail: no detectable difference; not evidence of agreement (power is modest)')
    else:
        out.append('F3 only: no reading was registered for this combination')
    out.append('F4: GATA6-side exits exceed the circuit' if it['F4_robust'] else
               'F4: calibration-dependent; no reading' if it['F4_nominal'] else 'F4: no detectable excess')
    return out


def brier(prob, outcome):
    if set(prob) != set(ITEMS):
        raise SystemExit('forecast entries differ from the scorer')
    return sum((prob[k]-float(outcome[k]))**2 for k in ITEMS)/len(ITEMS)


def main(out, protocol='docs/calibrated_formation_check_protocol.json'):
    res = json.loads((Path(out)/'result.json').read_text()); proto = json.loads(Path(protocol).read_text())
    print('qualified', res['qualified'], 'failed checks', [k for k, v in res['checks'].items() if not v])
    for g, v in res['grid'].items():
        print(g, {k: round(v['mean'][k], 3) for k in ('sum0', 'move', 'exit', 'exitN', 'exitG', 'unresolved') if v['mean'][k] is not None},
              'limits', {k: round(x, 3) for k, x in res['limits'][g].items()}, v['items'], 'exits available', v['exits_available'])
    for u, v in res['reported']['embryos'].items():
        print(u, {k: round(x, 3) for k, x in v.items() if isinstance(x, float)}, 'two-channel', v['two_channel'])
    for key in ('all_usable_nuclei', 'self_anchored_movies', 'circuit', 'circuit_self_anchored'):
        print(key, json.dumps(res['reported'][key]))
    outcome = dict(res['items'], checks_pass=res['qualified'])
    for k in ITEMS:
        p = proto['forecast_probabilities'][k]; print(f'{k:14s} p {p:.2f} outcome {int(outcome[k])} sq {(p-float(outcome[k]))**2:.4f}')
    print('Brier', round(brier(proto['forecast_probabilities'], outcome), 3))
    print('reading' if res['qualified'] else 'UNQUALIFIED: the reading below does not count', reading(res['items']))


if __name__ == '__main__':
    main(*sys.argv[1:])
