"""Score noisy-pulse-v1 from result.json. Written 25 Nov 2026, before registration and before any trajectory on seed 20261212 existed."""
import json
import sys
from pathlib import Path

NINE = tuple(f'K{i}' for i in range(1, 10))
ITEMS = NINE+('checks',)


def brier(prob, outcome):
    if set(prob) != set(ITEMS) or set(outcome) != set(ITEMS):
        raise SystemExit('forecast entries differ from the scorer')
    return sum((prob[k]-float(outcome[k]))**2 for k in ITEMS)/len(ITEMS)


def reading(it):
    """The fixed readings that the item outcomes select."""
    out = []
    if it['K1'] and it['K2']:
        out.append('K1+K2: the tissue returns to the start and formation repeats; "all double-positive" describes noise-free cells, not a lost ability to form groups')
    elif it['K1']:
        out.append('K1 without K2: both groups re-form, but not at the rate of a fresh tissue; no further claim')
    else:
        out.append("K1 fails: Codex's reading stands with noise at this strength, whatever its cause")
    out.append('K3: the original labels are lost after the tissue-wide high pulse' if it['K3'] else 'K3 fails: some origin memory after the high pulse')
    if it['K4']:
        out.append('K4: the low-pulse return is origin memory that survives noise at Omega 100')
    elif it['K5']:
        out.append('K4 fails, K5 holds: low-pulse memory survives only weak noise')
    else:
        out.append('K4 and K5 fail: the noise-free 142 of 142 is not evidence of memory in a noisy tissue')
    out.append('K6: unpulsed groups last under this noise' if it['K6'] else 'K6 fails: unpulsed groups do not last under this noise for 663 h; K7 is relative to the sham only')
    out.append('K7: a flipped cell is as stable as a native one' if it['K7'] else 'K7 fails: no claim beyond the observed fraction')
    out.append('K8: exposure of the whole tissue, not of the cell, decides the outcome' if it['K8'] else 'K8 fails: no claim beyond the observed fraction')
    out.append('K9: the weak-noise limit is approached at Omega 400' if it['K9'] else 'K9 fails: the weak-noise limit is not approached at Omega 400')
    return out


def main(out, protocol='docs/noisy_pulse_protocol.json', forecasts=None):
    res = json.loads((Path(out)/'result.json').read_text())
    p = forecasts or json.loads(Path(protocol).read_text())['forecast_probabilities']
    print('qualified', res['qualified'], 'failed gates', [k for k, v in res['gates'].items() if not v])
    print('failures', res['failures'])
    print('gate values', json.dumps(res.get('gate_values')))
    if 'items' not in res:
        raise SystemExit('no items: the run did not complete')
    print('values', json.dumps({k: round(v, 3) for k, v in res['values'].items()}))
    print('coarse verdicts', res['items_coarse'])
    for k, v in res['reported'].items():
        print('  ', k, json.dumps(v))
    o = dict({k: bool(res['items'][k]) for k in NINE}, checks=bool(res['qualified']))
    for k in ITEMS:
        print(f'{k:6s} p {p[k]:.2f} outcome {int(o[k])} sq {(p[k]-o[k])**2:.4f}')
    print('Brier', round(brier(p, o), 3), '(K3 is nearly predetermined by the saved states)')
    if not res['qualified']:
        print('UNQUALIFIED: outcomes are reported and do not count')
        return
    print('reading', *reading({k: bool(res['items'][k]) for k in NINE}), sep='\n  ')


if __name__ == '__main__':
    main(*sys.argv[1:])
