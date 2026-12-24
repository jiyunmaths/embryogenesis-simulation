"""Score noise-gain-settled-v1 from result.json. Written 25 Nov 2026, before registration and before any trajectory on seed 20261210 existed."""
import importlib.util
import json
import sys
from pathlib import Path

_p = Path(__file__).resolve().parents[2]/'2026-11-24-noise-gain-map/design/score_noise_gain.py'
_s = importlib.util.spec_from_file_location('score_ng_v1', _p); V1S = importlib.util.module_from_spec(_s); _s.loader.exec_module(V1S)
TEN = tuple(f'I{i}' for i in range(1, 11))
ITEMS = TEN+('A_checks', 'B_checks')
V1_RESULT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/noise-gain-map-v1/result.json')


def brier(prob, outcome):
    if set(prob) != set(ITEMS) or set(outcome) != set(ITEMS):
        raise SystemExit('forecast entries differ from the scorer')
    return sum((prob[k]-float(outcome[k]))**2 for k in ITEMS)/len(ITEMS)


def status(a, b):
    """Fixed reading of an item across the two parts (both qualified)."""
    return 'replicated' if bool(a) == bool(b) else 'not resolved by six gain vectors'


def compare(res, v1):
    """Verdict lines: which parts count, A against v1's t = 300 outcomes, A against B. Nothing beyond the qualified parts is said."""
    A, B = res['parts']['A'], res['parts']['B']; out = []
    if A['qualified']:
        out.append('Part A qualified: v1 outcomes count as qualified by requalification, not blind, read at t = 600')
        d = [k for k in TEN if bool(A['items'][k]) != bool(v1[k])]; out.append('A differs from v1 at t = 300 in: '+(', '.join(d) if d else 'none'))
    else:
        out.append('Part A UNQUALIFIED: v1 stays unqualified')
    out.append('Part B qualified: its ten items count' if B['qualified'] else 'Part B UNQUALIFIED: its items do not count')
    if A['qualified'] and B['qualified']:
        out += [f'{k}: A {int(bool(A["items"][k]))} B {int(bool(B["items"][k]))} {status(A["items"][k], B["items"][k])}' for k in TEN]
    elif A['qualified'] or B['qualified']:
        out.append('Only one part qualified: nothing is said about replication')
    else:
        out.append('Neither part qualified: nothing counts; no second extension of the tail')
    return out


def main(out, protocol='docs/noise_gain_settled_protocol.json', forecasts=None, v1_result=V1_RESULT):
    res = json.loads((Path(out)/'result.json').read_text())
    p = forecasts or json.loads(Path(protocol).read_text())['forecast_probabilities']
    v1 = json.loads(Path(v1_result).read_text())['items']
    for q in 'AB':
        r = res['parts'][q]; print('Part', q, 'qualified', r['qualified'], 'failed gates', [k for k, v in r['gates'].items() if not v]); print('  gate values', json.dumps(r.get('gate_values')))
    print('failures', res['failures'])
    if 'items' not in res['parts']['B']:
        print(*compare(res, v1), sep='\n')
        raise SystemExit('no Part B items: it did not complete')
    B = res['parts']['B']
    for q in 'AB':
        if 'items' in res['parts'][q]:
            r = res['parts'][q]; print('Part', q, 'kinetics passing the collapse', r['collapse_kinetics'], 'coarse verdicts', r['items_coarse'])
            for k, v in r['all_batches'].items(): print('  ', k, {x: (round(y, 3) if isinstance(y, float) else y) for x, y in v.items()}, 'late', r['late'][k])
    if 'pooled' in res:
        print('pooled 12 vectors, reported only')
        for k, v in res['pooled'].items(): print('  ', k, {x: None if y is None else round(y, 3) for x, y in v.items()})
    o = dict({k: bool(B['items'][k]) for k in TEN}, A_checks=bool(res['parts']['A']['qualified']), B_checks=bool(B['qualified']))
    for k in ITEMS:
        print(f'{k:9s} p {p[k]:.2f} outcome {int(o[k])} sq {(p[k]-o[k])**2:.4f}')
    print('Brier', round(brier(p, o), 3), '(a low value is not a success: several items were nearly predetermined by v1)')
    print(*compare(res, v1), sep='\n')
    for q in 'AB':
        if res['parts'][q]['qualified']:
            print(f'reading, Part {q}', *V1S.reading(dict({k: bool(res['parts'][q]['items'][k]) for k in TEN}), res['parts'][q]['all_batches']), sep='\n  ')


if __name__ == '__main__':
    main(*sys.argv[1:])
