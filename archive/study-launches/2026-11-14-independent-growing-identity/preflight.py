"""Qualify the exact replication input and the unchanged six scientific tests."""
import json
import os
import subprocess
import sys
import time
from common import ARCHIVE, REPO, ROOT, V1_ROOT, PROTOCOL, SEED_FIELDS, read, sha, load_v1, allowed_protocol_changes, registration_paths, require_reference_extension


def main():
    started = time.perf_counter(); base = load_v1('preflight.py')
    cfg = read(REPO/PROTOCOL); parent = read(V1_ROOT/'registration.json'); paths = registration_paths(cfg)
    require_reference_extension(parent, cfg)
    reference = cfg['references']['growing_challenge']
    if reference['root'] != str(V1_ROOT) or 'manifest.json' not in reference['hashes']:
        raise ValueError('The exact finalized first-cohort parent is required')
    for name, pin in reference['hashes'].items():
        if sha(V1_ROOT/name) != pin: raise ValueError('Changed first-cohort reference pin: '+name)
    manifest = read(V1_ROOT/'manifest.json')['files']; pin = manifest['registration.json']
    pin = pin['sha256'] if isinstance(pin, dict) else pin
    if sha(V1_ROOT/'registration.json') != pin: raise ValueError('Archived first-cohort registration changed')
    differences = allowed_protocol_changes(parent, cfg)
    if not differences['allowed']: raise ValueError('Unregistered replication changes: '+str(differences['forbidden']))
    if cfg['version'] != ROOT.name or cfg['cohort']['kind'] != 'independent' or cfg['cohort']['new_independent_preparations'] != 24:
        raise ValueError('Exactly the independent 24-preparation cohort is required')
    previous = {b[k] for b in parent['batches'] for k in SEED_FIELDS}
    current = [b[k] for b in cfg['batches'] for k in SEED_FIELDS]
    if len(current) != 16 or len(set(current)) != 16 or previous.intersection(current):
        raise ValueError('All sixteen independent stream seeds must be new and distinct')
    receipt = read(REPO/paths['precheck'])
    if not receipt['passed'] or receipt['new_integrations'] or receipt['new_root_searches']:
        raise ValueError('A passing exact new source-only precheck is required')
    if receipt['protocol_sha256'] != sha(REPO/paths['protocol']): raise ValueError('Precheck binds another protocol')
    names = base.source_names(**paths); expected = set(names)-{paths['precheck']}
    if set(receipt['scientific_source_hashes']) != expected: raise ValueError('Precheck omits actual independent sources')
    for name, pin in receipt['scientific_source_hashes'].items():
        if sha(REPO/name) != pin: raise ValueError('Stale source-only receipt: '+name)
    if receipt['reference_pins'] != {k:v['hashes'] for k,v in cfg['references'].items()}:
        raise ValueError('Precheck reference pins differ from the new registration')
    if not all(c['passed'] and c['value'] <= c['limit'] for c in receipt['checks']):
        raise ValueError('Source-only precheck has failed or untruthful gates')
    before = {name:sha(REPO/name) for name in names}
    env = dict(os.environ, PYTHONPATH=str(REPO), OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1',
               MPLCONFIGDIR='/tmp/independent-growing-identity-mpl')
    result = subprocess.run([sys.executable,'-m','pytest','-q',*base.TESTS], cwd=REPO, env=env, text=True, capture_output=True)
    (ARCHIVE/'tests.log').write_text(result.stdout+result.stderr)
    if result.returncode: raise RuntimeError('Preflight tests failed; see tests.log')
    if before != {name:sha(REPO/name) for name in base.source_names(**paths)}:
        raise ValueError('Scientific files changed during tests')
    base.write(ARCHIVE/'preflight.json', dict(passed=True, sources=before, scientific_file_count=len(before),
        tests=base.TESTS, test_output=result.stdout, precheck_sha256=sha(REPO/paths['precheck']),
        precheck_checks=len(receipt['checks']), parent_inventories=receipt['parent_inventories'],
        prior_frozen_source_counts=receipt['prior_frozen_source_counts'], allowed_differences_only=True,
        protocol_differences=differences, parent_registration_sha256=sha(V1_ROOT/'registration.json'),
        parent_manifest_sha256=sha(V1_ROOT/'manifest.json'),
        elapsed_seconds=time.perf_counter()-started, new_scientific_integrations=0,
        scope='Same six manufactured test suites; only the preregistered independent streams and provenance differ. No scientific cohort integration.'))
    print(json.dumps(dict(passed=True, scientific_files=len(before), test_output=result.stdout)))


if __name__ == '__main__': main()
