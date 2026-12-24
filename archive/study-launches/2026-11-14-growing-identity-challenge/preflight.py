"""Require a current source-only receipt and all targeted pre-production tests."""
import json
import os
from pathlib import Path
import subprocess
import sys
import time

REPO=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(REPO))
from benchmarks.stage_response.growing_identity_challenge import sha,source_names,write

ARCHIVE=Path(__file__).resolve().parent
TESTS=['tests/test_growing_identity_prefix.py','tests/test_growing_identity_challenge.py','tests/test_growing_identity_challenge_runner.py','tests/test_growing_identity_challenge_audit.py','tests/test_growing_identity_challenge_integration.py','tests/test_growing_identity_challenge_workflow.py']


def main():
    started=time.perf_counter()
    path=REPO/'docs/growing_identity_challenge_precheck.json'
    receipt=json.loads(path.read_text())
    if not receipt['passed'] or receipt['new_integrations'] or receipt['new_root_searches']:
        raise ValueError('A source-only passing receipt is required')
    for name,pin in receipt['scientific_source_hashes'].items():
        if sha(REPO/name)!=pin:raise ValueError('Stale source-only receipt: '+name)
    before={name:sha(REPO/name) for name in source_names()}
    env=dict(os.environ,PYTHONPATH=str(REPO),OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',MPLCONFIGDIR='/tmp/growing-identity-challenge-mpl')
    result=subprocess.run([sys.executable,'-m','pytest','-q',*TESTS],cwd=REPO,env=env,
                          text=True,capture_output=True)
    (ARCHIVE/'tests.log').write_text(result.stdout+result.stderr)
    if result.returncode:raise RuntimeError('Preflight tests failed; see tests.log')
    if before!={name:sha(REPO/name) for name in source_names()}:raise ValueError('Scientific files changed during tests')
    out=dict(passed=True,sources=before,scientific_file_count=len(before),tests=TESTS,
        test_output=result.stdout,precheck_sha256=sha(path),precheck_checks=len(receipt['checks']),
        parent_inventories=receipt['parent_inventories'],prior_frozen_source_counts=receipt['prior_frozen_source_counts'],
        elapsed_seconds=time.perf_counter()-started,new_scientific_integrations=0,
        scope='Manufactured fixtures only. No new cohort formation or donor/receiver continuation before freezing.')
    write(ARCHIVE/'preflight.json',out)
    print(json.dumps(dict(passed=True,scientific_files=len(before),test_output=result.stdout)))


if __name__=='__main__':main()
