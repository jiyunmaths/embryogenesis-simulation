"""Score high-both-requalify-v1 from result.json and the registered forecasts.
Written 22 Nov at registration, before the run."""
import json
import sys
from pathlib import Path

import numpy as np

out = Path(sys.argv[1])
proto = json.loads(Path('docs/high_both_requalify_protocol.json').read_text())
res = json.loads((out/'result.json').read_text())
fc = proto['forecast_probabilities']
print('qualified', res['qualified'], 'failures', len(res['failures']))
print('gates', json.dumps(res['gates']))
print('gate values', json.dumps({k: v for k, v in res['gate_values'].items() if k != 'start'}))
rep = res['replication']
print('replication', json.dumps({k: (v if not isinstance(v, (list, dict)) else len(v)) for k, v in rep.items()}))
print('R1 items equal', res['R1_items_equal_v1'], 'Part S equal', res['R1_part_S_equal_v1'])
print('R2', json.dumps(res['R2']))
print('references', json.dumps(json.loads((out/'references.json').read_text())))

pops = [p for p in res['part_S']['populations'] if 'latent' in p]
s1 = all(p['latent']['N_high_over_C'] >= 0.99 and p['latent']['G_high_over_C'] >= 0.99 for p in pops)
outcomes = dict(gates_pass=res['qualified'], replication=res['gates']['replication'],
                R1_v1_reproduced=res['R1_items_equal_v1'] and res['R1_part_S_equal_v1'],
                R2_bdf_tolerance_error=res['R2']['holds'], S1_latent_separation=s1)
names = dict(H1_HB_robust='H1_HB_robust', H2_ordering='H2_ordering_in_HB_phase', H3_coexistence='H3_coexistence_wide_release',
             H3b_modest_async='H3b_coexistence_modest_async', H4_both_lineages='H4_both_lineages_form',
             H5_compensation='H5_compensation_async', H6_compensation_wide='H6_compensation_wide')
for k, name in names.items():
    f, c = res['items']['level0'][k], res['items']['level1'][k]
    outcomes[name] = f['holds']
    print(k, json.dumps(f), '| coarse agrees' if f['holds'] == c['holds'] else '| LEVEL-DEPENDENT')
brier = []
for k, p in fc.items():
    o = float(outcomes[k]); brier.append((p-o)**2)
    print(f'{k:32s} p {p:.2f} outcome {int(o)} sq {(p-o)**2:.4f}')
print('Brier', round(float(np.mean(brier)), 3))
