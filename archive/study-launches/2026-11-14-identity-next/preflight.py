"""Freeze exact source-only checks before any new identity outcomes."""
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
sys.path.insert(0, str(REPO))


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def main():
    from benchmarks.stage_response import identity_next as runner
    started = time.perf_counter(); cfg = read(REPO/runner.PROTOCOL)
    target = REPO/runner.PRECHECK
    if target.exists():
        raise ValueError('Source-only receipt already exists; preserve it rather than silently replacing it')
    runner.validate(cfg); runner.assert_parent(cfg, full_inventory=True)
    integrity = read(ARCHIVE/'parent_integrity.json')
    kernel = read(ARCHIVE/'kernel_review.json')
    external = read(ARCHIVE/'external_gates.json')
    if not integrity.get('passed') or not kernel.get('approved', kernel.get('passed', False)):
        raise ValueError('Independent parent and kernel approvals are required')
    # Histories are allowed only as source-only forecasts before this battery.
    if not (REPO/'docs/identity_next_forecast_precheck.json').is_file():
        raise ValueError('Pre-outcome signal-range forecast is missing')
    tests = ['tests/test_identity_next.py', 'tests/test_identity_next_readouts.py',
             'tests/test_identity_next_runner.py', 'tests/test_identity_next_audit.py']
    names = runner.source_names(include_receipt=False, cfg=cfg)
    original = {name: sha(REPO/name) for name in names}
    env = dict(os.environ)
    for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMBA_NUM_THREADS'):
        env[name] = '1'
    command = [sys.executable, '-m', 'pytest', '-q', *tests]
    check = subprocess.run(command, cwd=REPO, env=env, text=True,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    (ARCHIVE/'tests.log').write_text(check.stdout)
    if check.returncode:
        raise ValueError('Manufactured source tests failed; see tests.log')
    if original != {name: sha(REPO/name) for name in names}:
        raise ValueError('Source changed during preflight')
    zero = {context: [0]*24 for context in cfg['contexts']}
    tasks = runner.tasks(cfg, zero)
    counts = {panel: sum(row['panel'] == panel for row in tasks)
              for panel in ('replay', 'inheritance', 'reverse')}
    receipt = dict(version='identity-next-source-precheck-v1', passed=True,
        utc=datetime.now(timezone.utc).isoformat(),
        protocol_sha256=sha(REPO/runner.PROTOCOL), scientific_source_hashes=original,
        tests_command=command, tests_output=check.stdout, tests_sha256=sha(ARCHIVE/'tests.log'),
        parent_integrity_sha256=sha(ARCHIVE/'parent_integrity.json'),
        independent_kernel_review_sha256=sha(ARCHIVE/'kernel_review.json'),
        external_gates_sha256=sha(ARCHIVE/'external_gates.json'),
        forecast_sha256=sha(REPO/'docs/identity_next_forecast_precheck.json'),
        planned_paths=len(tasks), panel_paths=counts, receiver_segments=2496,
        scientific_source_file_count=len(original), elapsed_seconds=time.perf_counter()-started,
        new_scientific_paths=0, new_root_searches=0,
        scope='Manufactured fixtures and held-source checks only; no new scientific outcomes.')
    with target.open('x') as stream:
        json.dump(receipt, stream, indent=2, allow_nan=False); stream.write('\n')
    print(json.dumps({key: receipt[key] for key in ('passed', 'planned_paths', 'panel_paths',
          'scientific_source_file_count', 'elapsed_seconds')}))


if __name__ == '__main__':
    main()
