"""Freeze one bounded transfer assay after source and manufactured checks."""
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import subprocess
import sys

from benchmarks.stage_response.intrinsic_memory import source_names

REPO = Path(__file__).resolve().parents[3]
ARCHIVE = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    cfg = json.loads((REPO/'docs/intrinsic_memory_protocol.json').read_text())
    receipt = json.loads((REPO/'docs/intrinsic_memory_precheck.json').read_text())
    assert receipt['passed']
    assert all(sha(REPO/name) == pin for name, pin in receipt['input_hashes'].items())
    original = Path(cfg['source']['root'])
    assert all(sha(original/name) == pin for name, pin in cfg['source']['hashes'].items())
    inventory = json.loads((original/'manifest.json').read_text())['files']
    assert all(sha(original/name) == pin for name, pin in inventory.items())
    names = source_names(cfg)
    assert len(names) == len(set(names))
    frozen = {name: sha(REPO/name) for name in names}
    command = [sys.executable, '-m', 'pytest', '-q', 'tests/test_intrinsic_memory.py',
               'tests/test_intrinsic_memory_audit.py', 'tests/test_source_snapshot.py']
    tested = subprocess.run(command, cwd=REPO, capture_output=True, text=True)
    with (ARCHIVE/'preflight.log').open('x') as stream:
        stream.write(tested.stdout + tested.stderr)
    assert tested.returncode == 0, tested.stdout + tested.stderr
    assert all(sha(REPO/name) == pin for name, pin in frozen.items())
    report = dict(passed=True, utc=datetime.now(timezone.utc).isoformat(), tests=command,
                  returncode=tested.returncode, test_summary=tested.stdout.strip().splitlines()[-1],
                  frozen_sources=frozen, source_manifest_sha256=sha(original/'manifest.json'),
                  source_manifest_files_verified=len(inventory), source_precheck=receipt,
                  script_sha256=sha(__file__),
                  scope='Source-only algebra and manufactured tests before new transfer outcomes. No kinetic fitting or success-selected sources.')
    with (ARCHIVE/'preflight.json').open('x') as stream:
        stream.write(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(json.dumps(dict(passed=True, tests=report['test_summary'], frozen_files=len(frozen), source_files_verified=len(inventory))))


if __name__ == '__main__':
    main()
