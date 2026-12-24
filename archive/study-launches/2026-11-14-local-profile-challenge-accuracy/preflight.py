"""Freeze one post-failure whole-matrix numerical confirmation."""
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import subprocess
import sys

from benchmarks.stage_response.local_profile_challenge_accuracy import source_names, validate_accuracy

REPO = Path(__file__).resolve().parents[3]
ARCHIVE = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    cfg = json.loads((REPO/'docs/local_profile_challenge_accuracy_protocol.json').read_text())
    original = Path(cfg['accuracy_original']['root'])
    assert all(sha(original/name) == pin for name, pin in cfg['accuracy_original']['hashes'].items())
    inventory = json.loads((original/'manifest.json').read_text())['files']
    assert all(sha(original/name) == pin for name, pin in inventory.items())
    validate_accuracy(cfg, json.loads((original/'registration.json').read_text()),
                      json.loads((original/'result.json').read_text()))
    original_pins = json.loads((original/'sources.json').read_text())
    assert all(sha(REPO/name) == pin for name, pin in original_pins.items())
    names = source_names(cfg)
    assert len(names) == len(set(names))
    frozen = {name: sha(REPO/name) for name in names}
    command = [sys.executable, '-m', 'pytest', '-q',
               'tests/test_local_profile_challenge_accuracy.py',
               'tests/test_local_profile_challenge_accuracy_audit.py',
               'tests/test_local_profile_challenge.py',
               'tests/test_local_profile_challenge_audit.py']
    tested = subprocess.run(command, cwd=REPO, capture_output=True, text=True)
    with (ARCHIVE/'preflight.log').open('x') as stream:
        stream.write(tested.stdout + tested.stderr)
    assert tested.returncode == 0, tested.stdout + tested.stderr
    assert all(sha(REPO/name) == pin for name, pin in frozen.items())
    report = dict(passed=True, utc=datetime.now(timezone.utc).isoformat(), tests=command,
                  returncode=tested.returncode, test_summary=tested.stdout.strip().splitlines()[-1],
                  frozen_sources=frozen, original_manifest_sha256=sha(original/'manifest.json'),
                  original_manifest_files_verified=len(inventory), original_failure_preserved=True,
                  script_sha256=sha(__file__),
                  scope='Post-failure numerical accuracy confirmation. Physical matrix and all acceptance limits unchanged; no new confirmation outcomes inspected.')
    with (ARCHIVE/'preflight.json').open('x') as stream:
        stream.write(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(json.dumps(dict(passed=True, tests=report['test_summary'], frozen_files=len(frozen), original_files_verified=len(inventory))))


if __name__ == '__main__':
    main()
