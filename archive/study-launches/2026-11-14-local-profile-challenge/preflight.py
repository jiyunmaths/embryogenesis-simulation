"""Freeze the finite localized challenge after manufactured preflight tests."""
import ast
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import subprocess
import sys

REPO = Path(__file__).resolve().parents[3]
ARCHIVE = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    runner = REPO/'benchmarks/stage_response/local_profile_challenge.py'
    tree = ast.parse(runner.read_text())
    names = next(ast.literal_eval(node.value) for node in ast.walk(tree)
                 if isinstance(node, ast.Assign) and any(
                     isinstance(target, ast.Name) and target.id == 'names'
                     for target in node.targets))
    frozen = {name: sha(REPO/name) for name in names}
    receipt = json.loads((REPO/'docs/local_profile_challenge_preflight.json').read_text())
    assert receipt['passed']
    assert all(sha(REPO/name) == pin for name, pin in receipt['input_hashes'].items())
    command = [sys.executable, '-m', 'pytest', '-q',
               'tests/test_local_profile_challenge.py',
               'tests/test_local_profile_challenge_audit.py',
               'tests/test_growing_local_transport.py', 'tests/test_source_snapshot.py']
    tested = subprocess.run(command, cwd=REPO, capture_output=True, text=True)
    with (ARCHIVE/'preflight.log').open('x') as stream:
        stream.write(tested.stdout + tested.stderr)
    assert tested.returncode == 0, tested.stdout + tested.stderr
    assert all(sha(REPO/name) == pin for name, pin in frozen.items())
    report = dict(passed=True, utc=datetime.now(timezone.utc).isoformat(),
                  tests=command, returncode=tested.returncode,
                  test_summary=tested.stdout.strip().splitlines()[-1],
                  frozen_sources=frozen, source_preflight=receipt,
                  script_sha256=sha(__file__),
                  scope='Manufactured tests and qualified-source preparation only; no new challenge outcomes inspected.')
    with (ARCHIVE/'preflight.json').open('x') as stream:
        stream.write(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(json.dumps(dict(passed=True, tests=report['test_summary'], frozen_files=len(frozen))))


if __name__ == '__main__':
    main()
