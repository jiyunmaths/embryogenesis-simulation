"""Score high-both-progenitor-v1 from result.json and the registered forecasts.
Written 22 Nov before the pilot, smoke or run; item names updated for the wide arm before registration. Fine level (level0) is primary;
an item whose coarse decision differs is reported as level-dependent."""
import json
import sys
from pathlib import Path

import numpy as np

out = Path(sys.argv[1])
proto = json.loads(Path('docs/high_both_progenitor_protocol.json').read_text())
res = json.loads((out/'result.json').read_text())
fc = proto['forecast_probabilities']
print('qualified', res['qualified'], 'failures', len(res['failures']))
print('gates', json.dumps(res['gates']))
print('gate values', json.dumps({k: v for k, v in res['gate_values'].items() if k != 'start'}))

# S1 from Part S
pops = [p for p in res['part_S']['populations'] if 'latent' in p]
s1 = all(p['latent']['N_high_over_C'] >= 0.99 and p['latent']['G_high_over_C'] >= 0.99 for p in pops)
lat = np.array([[p['latent'][k] for k in ('N_high_over_C', 'G_high_over_C', 'C_over_low_N', 'C_over_low_G')] for p in pops])
print(f'S1 populations {len(pops)}; latent AUC min', lat.min(0).round(4).tolist(), 'holds', s1)
for key in pops[0]['noisy_mean_auc']:
    v = np.array([p['noisy_mean_auc'][key] for p in pops])
    print(f'  noisy {key}: median AUC N>C {np.median(v[:, 0]):.3f} G>C {np.median(v[:, 1]):.3f} '
          f'C>lowN {np.median(v[:, 2]):.3f} C>lowG {np.median(v[:, 3]):.3f}')

outcomes = {'S1_latent_separation': s1}
names = dict(H1_HB_robust='H1_HB_robust', H2_ordering='H2_ordering_in_HB_phase', H3_coexistence='H3_coexistence_wide_release',
             H3b_modest_async='H3b_coexistence_modest_async', H4_both_lineages='H4_both_lineages_form',
             H5_compensation='H5_compensation_async', H6_compensation_wide='H6_compensation_wide')
for k, name in names.items():
    f, c = res['items']['level0'][k], res['items']['level1'][k]
    outcomes[name] = f['holds']
    print(k, json.dumps(f), '| coarse agrees' if f['holds'] == c['holds'] else '| LEVEL-DEPENDENT')
outcomes['gates_pass'] = res['qualified']
print('descriptive HB levels (sync, A=0.6):', json.dumps(res['items']['level0']['HB_phase_levels_sync_A06']))
print('descriptive HB with committed:', json.dumps(res['items']['level0']['HB_with_committed_any']))
brier = []
for k, p in fc.items():
    o = float(outcomes[k]); brier.append((p-o)**2)
    print(f'{k:36s} p {p:.2f} outcome {int(o)} sq {(p-o)**2:.4f}')
print('Brier', round(float(np.mean(brier)), 3))
