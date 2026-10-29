"""Check endpoint ancestry and reconstruct full frozen response comparisons."""
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.integrate import trapezoid

R = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-delayed-crossed-age-response')
O = Path(__file__).resolve().parent
read = lambda p: json.loads(Path(p).read_text())
p = read(R/'protocol.json')
responses = read(R/'responses.json')
T = np.arange(41)*.15
def check(ok, message):
    if not ok:
        raise ValueError(message)
def rms(w):
    return float(np.sqrt(trapezoid(np.mean(w*w, axis=1), T)/6.))

waits = {j['key']: j for j in p['jobs']}
ancestry = []
all_jobs = list(p['jobs'])
for seed in p['histories']:
    challenges = read(R/f'h{seed}-challenges.json')['jobs']
    all_jobs.extend(challenges)
    for j in challenges:
        w = waits[j['wait_key']]
        check(all(j[k] == w[k] for k in ['seed','state','environment_age','state_age','level','dt','cell','cell_id']), 'Clock/recipient ancestry')
        if j['stage'] == 'delayed':
            check(Path(j['source']) == R/w['key']/'final.npz', 'Own waiting endpoint')
            check(j['origin'] == w['environment_age']+24., 'Delayed challenge time')
        else:
            check(j['source'] == w['immediate_template']['source'], 'Native immediate source')
            check(j['origin'] == w['environment_age'], 'Immediate challenge time')
        ancestry.append(j['key'])

targets = {}
for j in all_jobs:
    if j['source'] not in targets:
        with np.load(j['source']) as z:
            targets[j['source']] = z['target'].copy()
    for name in ['restart-e9.npz' if j['stage'] == 'wait' else 'restart-e3.npz', 'final.npz']:
        with np.load(R/j['key']/name) as z:
            np.testing.assert_array_equal(z['target'], targets[j['source']])

waves = {}
for c in p['frozen_contexts']:
    seed, cell = c['history'], c['cell']
    q = read(R/f'h{seed}-dose.json')['dose']
    v = c['volumes'][cell]
    with np.load(R/f'h{seed}-frozen-reference'/(c['key']+'.npz')) as z:
        for stage in ['immediate', 'delayed']:
            for sign, label in [(-1,'minus'), (1,'plus')]:
                for method in ['dop','radau']:
                    wave = (z[f'{stage}_{label}_{method}'][:,:,cell]-z[f'{stage}_control_{method}'][:,:,cell])*v/q
                    waves[seed,stage,c['environment_age'],c['state_age'],c['state'],sign,method] = wave
frozen = []
for rec in responses:
    seed, stage, env, age, sign = (rec[k] for k in ['history','stage','environment_age','state_age','sign'])
    effect = {m: waves[seed,stage,env,age,'high',sign,m]-waves[seed,stage,env,age,'low',sign,m] for m in ['dop','radau']}
    threshold = max(.01, 5*rms(effect['dop']-effect['radau']))
    recorded = rec['full_frozen_reference']
    for m in effect:
        check(abs(rms(effect[m])-recorded['distances'][m]) < 1e-14, 'Frozen distance')
        check((rms(effect[m]) > threshold) == recorded['resolved'], 'Frozen classification')
    check(abs(threshold-recorded['threshold']) < 1e-14, 'Frozen threshold')
    frozen.append(dict(history=seed, **recorded))

geometry = []
for j in p['jobs']:
    if j['level'] != 'refined':
        continue
    start = read(Path(j['prefix_folder'])/'history.json')[0]
    end = read(R/j['key']/'history.json')[-1]
    v0, v1 = [np.array(x['volumes']) for x in [start,end]]
    d0, d1 = [np.array(x['delta']) for x in [start,end]]
    k0, k1 = [-v[:,None]*d for v,d in [(v0,d0),(v1,d1)]]
    # Sum off-diagonal conductances once per edge.
    g0, g1 = [-np.triu(k,1).sum() for k in [k0,k1]]
    geometry.append(dict(history=j['seed'],environment_age=j['environment_age'],state_age=j['state_age'],state=j['state'],
        relative_delta_change=float(np.linalg.norm(d1-d0)/np.linalg.norm(d0)),
        total_conductance_fractional_change=float(g1/g0-1),
        max_relative_volume_change=float(np.max(np.abs(v1/v0-1))),
        max_polarity_change=float(np.max(np.abs(np.array(end['polarity'])-start['polarity'])))))

output = dict(passed=True,challenge_ancestries=len(ancestry),unchanged_target_paths=len(all_jobs),full_frozen_comparisons=len(frozen),
              frozen_comparisons=frozen,descriptive_geometry_changes=geometry,
              source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              scope='Checks the clock-specific wait ancestry and full frozen comparisons independently; descriptive geometry changes are not new registered outcomes.')
(O/'supplement.json').write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')
print('SUPPLEMENT PASS',len(ancestry),len(frozen))
for env in [18,78]:
    g=[x for x in geometry if x['environment_age']==env]
    print('environment',env, {k:(min(x[k] for x in g),max(x[k] for x in g)) for k in ['relative_delta_change','total_conductance_fractional_change','max_relative_volume_change']})
