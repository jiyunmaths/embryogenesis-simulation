"""Read-only scientific data snapshot for the study presentation."""
import hashlib
import json
from pathlib import Path
import numpy as np

BASE = Path('/home/sji/Documents/Programming/Python/embryogenesis-simulation')
OUT = BASE / 'output/presentations/2026-10-06/.build'
manifest = {}

def read(path):
    path = Path(path)
    raw = path.read_bytes()
    manifest[str(path.relative_to(BASE))] = hashlib.sha256(raw).hexdigest()
    return json.loads(raw)

def trajectory(root, key, protocol):
    location = root / key
    if key in protocol.get('reused', {}):
        parent = protocol['reused'][key]
        location = Path(parent['root']) / parent['job']['key']
    raw = (location / 'history.json').read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    result = read(location / 'result.json')
    assert digest == result['history_sha256'], (key, 'history checksum')
    manifest[str((location / 'history.json').relative_to(BASE))] = digest
    records = json.loads(raw)
    assert abs(records[-1]['elapsed'] - 240) < 1e-7
    assert result['quality_pass']
    contrast = np.array([np.std(np.log(r['chemistry'][0])) for r in records])
    reported = np.array([r['log_activator_sd'] for r in records])
    assert np.max(np.abs(contrast-reported)) < 1e-12
    late = contrast[np.array([r['elapsed'] for r in records]) >= 216-1e-8]
    spectrum = []
    for r in records:
        v = np.array(r['volumes'])
        delta = np.array(r['delta'])
        symmetric = -(np.sqrt(v)[:, None] * delta / np.sqrt(v)[None, :])
        assert np.max(np.abs(symmetric-symmetric.T)) < 1e-9
        lam = np.linalg.eigvalsh(symmetric)
        lam[np.abs(lam) < 1e-9] = 0
        assert np.max(np.abs(lam-r['laplacian_lambdas'])) < 1e-8
        spectrum.append(lam)
    # Every 3 model units, retaining exact source observations.
    sampled = records[::20]
    assert sampled[-1]['elapsed'] == 240
    return {
        'path':str(location.relative_to(BASE)), 'sha256':digest,
        'result':result, 'time':[r['elapsed'] for r in sampled],
        'sd':[r['log_activator_sd'] for r in sampled],
        'growth':[r['uniform_growth_max'] for r in sampled],
        'lambda_max':[r['laplacian_lambdas'][-1] for r in sampled],
        'final_sd':float(contrast[-1]), 'late_min':float(min(late)),
        'formed':bool(np.all(late > .1)),
        'retained':bool(np.all(contrast > .1)),
        'endpoint_lambda':records[-1]['laplacian_lambdas'],
    }

controls = BASE / 'outputs/polarity-conductance-controls'
cp = read(controls/'protocol.json')
assert read(controls/'summary.json')['passed']
control_data = {}
for history in [7,8,9]:
    for chi in ['0','0.35']:
        for arm in ['baseline','fixed-conductances']:
            key = f'seed-{history}_fine_chi-{chi}_{arm}'
            control_data[f'{history}:{chi}:{arm}'] = trajectory(controls,key,cp)

maintenance = BASE/'outputs/phase-carry-maintenance'
mp = read(maintenance/'protocol.json')
maintenance_data = {}
full_pairs = []
endpoints = {}
for history, chi in [(7,'0'),(7,'0.35'),(9,'0'),(9,'0.35'),(8,'0')]:
    for level in ['coarse','fine']:
        key = f'seed-{history}_{level}_chi-{chi}_pattern'
        data = trajectory(maintenance,key,mp)
        assert data['retained'] and data['formed']
        endpoint = read(maintenance/key/'endpoint/assay/result.json')
        assert endpoint['numerical_pass'] and endpoint['all_trials_settled']
        assert endpoint['local_bistability_supported']
        endpoints[key] = endpoint
        if level == 'fine': maintenance_data[f'{history}:{chi}'] = data
    pair = read(maintenance/'pairs'/f'seed-{history}_chi-{chi}_pattern'/'full-refinement.json')
    assert pair['passed'] and pair['whole_window_retained'] == [True,True]
    full_pairs.append(pair)

data = {
    'snapshot':'2026-10-05 21:33 EDT (2026-10-06 01:33 UTC)',
    'snapshot_scope':'10 completed maintenance paths; history 8, chi=0.35 pending at this snapshot',
    'histories':[7,8,9], 'units':'dimensionless model time',
    'controls':control_data, 'maintenance':maintenance_data,
    'maintenance_pairs':full_pairs, 'maintenance_endpoints':endpoints,
    'maintenance_max_chemical_error':max(x['errors']['chemical_log_max'] for x in full_pairs),
    'manifest':manifest,
}
(OUT/'data.json').write_text(json.dumps(data,indent=2))
print(json.dumps({'control_paths':len(control_data),'maintenance_paths':10,
 'full_pairs_passed':len(full_pairs),'max_chemical_error':data['maintenance_max_chemical_error'],
 'source_files_hashed':len(manifest),'snapshot':data['snapshot']}))
