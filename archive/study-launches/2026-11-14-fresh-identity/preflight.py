"""Freeze a tested, source-only registration before any new cohort outcomes."""
from datetime import datetime,timezone
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

REPO=Path(__file__).resolve().parents[3]
ARCHIVE=Path(__file__).resolve().parent
sys.path.insert(0,str(REPO))

from benchmarks.stage_response.fresh_identity import source_names


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()


def main():
    started=time.perf_counter();cfg=json.loads((REPO/'docs/fresh_identity_protocol.json').read_text())
    receipt=json.loads((REPO/'docs/fresh_identity_precheck.json').read_text())
    assert receipt['passed'] and receipt['new_trajectory_integrations']==0
    assert receipt['protocol_sha256']==sha(REPO/'docs/fresh_identity_protocol.json')
    assert receipt['generator_sha256']==sha(REPO/'benchmarks/stage_response/fresh_identity_precheck.py')
    names=source_names(cfg);pins={name:sha(REPO/name) for name in names}
    tests=['tests/test_fresh_identity_formation.py','tests/test_identity_common_garden.py',
        'tests/test_fresh_identity_readouts.py','tests/test_fresh_identity_audit.py','tests/test_fresh_identity_runner.py']
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONPATH=str(REPO))
    outcome=subprocess.run([sys.executable,'-m','pytest','-q',*tests],cwd=REPO,env=env,capture_output=True,text=True)
    (ARCHIVE/'preflight.log').write_text(outcome.stdout+outcome.stderr)
    assert outcome.returncode==0,outcome.stdout+outcome.stderr
    assert all(sha(REPO/name)==value for name,value in pins.items()),'Science files changed during preflight'
    previous=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/division-memory-v1')
    oldpins=json.loads((previous/'sources.json').read_text())
    assert all(sha(REPO/name)==value for name,value in oldpins.items()),'Prior frozen study source changed'
    output=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fresh-identity-v1')
    assert not output.exists(),'Fresh production output must not already exist'
    report=dict(passed=True,utc=datetime.now(timezone.utc).isoformat(),elapsed_seconds=time.perf_counter()-started,
        sources=pins,scientific_file_count=len(pins),tests=tests,test_output=outcome.stdout.strip(),
        source_only_precheck_checks=len(receipt['checks']),precheck_sha256=sha(REPO/'docs/fresh_identity_precheck.json'),
        prior_frozen_source_files_unchanged=len(oldpins),new_scientific_integrations=0,
        scope='Only manufactured preflight fixtures ran. No fresh scientific cohort, root search or lineage outcome was used to set registration, seeds, inputs, criteria or stopping.')
    (ARCHIVE/'preflight.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps({k:report[k] for k in ['passed','elapsed_seconds','scientific_file_count','source_only_precheck_checks','prior_frozen_source_files_unchanged']}))
    print(outcome.stdout.strip())


if __name__=='__main__':main()
