"""Qualify manufactured tests and freeze sources before new continuations."""
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time


REPO = Path(__file__).resolve().parents[3]
ARCHIVE = Path(__file__).resolve().parent
TESTS = ['tests/test_endogenous_identity.py', 'tests/test_endogenous_identity_readouts.py',
         'tests/test_endogenous_identity_audit.py', 'tests/test_endogenous_identity_runner.py']


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(8*1024*1024), b''): h.update(block)
    return h.hexdigest()


def main():
    sys.path.insert(0, str(REPO))
    from benchmarks.stage_response.endogenous_identity import source_names, verify_source
    cfg = json.loads((REPO/'docs/endogenous_identity_protocol.json').read_text())
    parent = Path(cfg['source']['root'])
    old = json.loads((parent/'sources.json').read_text())
    if any(sha(REPO/name) != pin for name, pin in old.items()):
        raise ValueError('A previously frozen scientific source changed')
    precheck = json.loads((REPO/'docs/endogenous_identity_precheck.json').read_text())
    if not precheck['passed'] or precheck['new_trajectory_integrations'] or precheck['new_root_searches']:
        raise ValueError('Source-only precheck must qualify first')
    if precheck['protocol_sha256'] != sha(REPO/'docs/endogenous_identity_protocol.json'):
        raise ValueError('Protocol changed after source-only precheck')
    if precheck['generator_sha256'] != sha(REPO/'benchmarks/stage_response/endogenous_identity_precheck.py'):
        raise ValueError('Precheck generator changed after source-only precheck')
    names = source_names(cfg)
    before = {name: sha(REPO/name) for name in names}
    started = time.perf_counter()
    proc = subprocess.run([sys.executable, '-m', 'pytest', '-q', *TESTS], cwd=REPO,
                          capture_output=True, text=True, env=dict(os.environ))
    (ARCHIVE/'tests.log').write_text(proc.stdout+proc.stderr)
    after = {name: sha(REPO/name) for name in names}
    if before != after or any(sha(REPO/name) != pin for name, pin in old.items()):
        raise ValueError('Scientific sources changed during preflight')
    count = verify_source(cfg)
    report = dict(passed=proc.returncode == 0, utc=datetime.now(timezone.utc).isoformat(),
        elapsed_seconds=time.perf_counter()-started, sources=after, scientific_file_count=len(after),
        tests=TESTS, test_output=proc.stdout+proc.stderr, parent_manifest_files=count,
        source_only_precheck_checks=len(precheck['checks']),
        precheck_sha256=sha(REPO/'docs/endogenous_identity_precheck.json'),
        prior_frozen_source_files_unchanged=len(old), new_scientific_integrations=0,
        scope='Only manufactured preflight fixtures integrated. No source continuation, new root '
              'search or scientific outcome was used to change the fixed protocol or criteria.')
    with (ARCHIVE/'preflight.json').open('x') as stream:
        stream.write(json.dumps(report, indent=2)+'\n')
    print(json.dumps({key: report[key] for key in ['passed', 'elapsed_seconds', 'scientific_file_count',
        'source_only_precheck_checks', 'parent_manifest_files']}))
    raise SystemExit(0 if report['passed'] else 1)


if __name__ == '__main__': main()
