"""Score overlap-timescale-check-v1 from result.json. Written 23 Nov at registration, before the run."""
import json
import sys
from pathlib import Path

import numpy as np

out = Path(sys.argv[1])
proto = json.loads(Path('docs/overlap_timescale_check_protocol.json').read_text())
res = json.loads((out/'result.json').read_text())
A, B = res['part_A'], res['part_B']
print('qualified', res['qualified']); print('checks', json.dumps(res['checks']))
print('cuts', A['cuts'], 'map', json.dumps(A['map']), 'data classes', A['data_class_counts'], 'pools', json.dumps(A['pool_sizes']))
print('author-label statistics (not scored)', json.dumps(A['author_label_statistics']))
for k, v in A['data_intervals'].items():
    print('data', k, {q: (None if v[q] is None else round(v[q], 3)) for q in ('point', 'lo', 'hi', 'unavailable')}, 'loo', v['loo'])
for k, v in A['models'].items():
    print(k, 'attains', v['attains'], 'second seed', v.get('attains_second_seed'), 'matching pairs', len(v['matching_pairs']),
          'attaining', v['attaining_pairs'][:6], 'unavailable', round(v['unavailable_fraction'], 3))
    for q in ('s_N', 's_G', 'sd_dp_N', 'sd_dp_G'):
        x = [m[q] for m in v['matching_statistics']]
        if x:
            print(f'   {q} over matching pairs: {min(x):.3f} to {max(x):.3f}')
a1, a2 = res['items']['A1_M0_attains'], res['items']['A2_M1_attains']
print('Part A reading:', {(True, False): 'M0 only', (True, True): 'both', (False, True): 'M1 only', (False, False): 'neither'}[(a1, a2)])
for k, v in B['arms'].items():
    print(k, json.dumps(v))
print('eigenvalues A=0', json.dumps(B['eigenvalues_A0']))
outcomes = dict(**res['items'], checks_pass=res['qualified'])
brier = []
for k, p in proto['forecast_probabilities'].items():
    o = float(outcomes[k]); brier.append((p-o)**2)
    print(f'{k:30s} p {p:.2f} outcome {int(o)} sq {(p-o)**2:.4f}')
print('Brier', round(float(np.mean(brier)), 3))
