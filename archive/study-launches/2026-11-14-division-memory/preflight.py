"""Freeze the finite division/recovery comparison before source trajectories."""
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import subprocess
import sys

from benchmarks.stage_response.division_memory import source_names

REPO = Path(__file__).resolve().parents[3]
ARCHIVE = Path(__file__).resolve().parent


def sha(path):
    digest=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(8*1024*1024),b''):
            digest.update(block)
    return digest.hexdigest()


def main():
    cfg=json.loads((REPO/'docs/division_memory_protocol.json').read_text())
    receipt=json.loads((REPO/'docs/division_memory_precheck.json').read_text())
    assert receipt['passed']
    assert all(sha(REPO/name)==pin for name,pin in receipt['input_hashes'].items())
    inventories={}
    for key in ['source','memory_reference']:
        spec=cfg[key];root=Path(spec['root'])
        assert all(sha(root/name)==pin for name,pin in spec['hashes'].items())
        inventory=json.loads((root/'manifest.json').read_text())['files']
        assert all(sha(root/name)==pin for name,pin in inventory.items())
        inventories[key]=dict(files=len(inventory),manifest_sha256=sha(root/'manifest.json'))
    names=source_names(cfg)
    assert len(names)==len(set(names))
    frozen={name:sha(REPO/name) for name in names}
    command=[sys.executable,'-m','pytest','-q','tests/test_division_memory.py',
             'tests/test_division_memory_audit.py','tests/test_source_snapshot.py']
    tested=subprocess.run(command,cwd=REPO,capture_output=True,text=True)
    with (ARCHIVE/'preflight.log').open('x') as stream:
        stream.write(tested.stdout+tested.stderr)
    assert tested.returncode==0,tested.stdout+tested.stderr
    assert all(sha(REPO/name)==pin for name,pin in frozen.items())
    report=dict(passed=True,utc=datetime.now(timezone.utc).isoformat(),tests=command,
        returncode=tested.returncode,test_summary=tested.stdout.strip().splitlines()[-1],
        frozen_sources=frozen,parent_inventories=inventories,source_precheck=receipt,
        script_sha256=sha(__file__),new_source_integrations=0,
        scope='Source-only algebra and manufactured qualification before the bounded 768-case matrix; no preferred-outcome tuning.')
    with (ARCHIVE/'preflight.json').open('x') as stream:
        stream.write(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(passed=True,tests=report['test_summary'],frozen_files=len(frozen),parents=inventories)))


if __name__=='__main__':
    main()
