"""Repeat the independent reader and challenge one report count in isolation."""
from pathlib import Path
import argparse
import hashlib
import json
import tempfile
import time

from benchmarks.stage_response.division_mechanism_audit import audit


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def verify(root):
    root = Path(root).resolve()
    started = time.perf_counter()
    before = {str(p.relative_to(root)): sha(p) for p in root.rglob('*') if p.is_file()}
    saved = json.loads((root/'independent_audit.json').read_text())
    repeated = audit(root)
    comparable = lambda result: {k: v for k, v in result.items() if k != 'elapsed_seconds'}
    same = comparable(saved) == comparable(repeated)
    with tempfile.TemporaryDirectory(prefix='division-mechanism-false-count-') as directory:
        temporary = Path(directory)
        for path in root.iterdir():
            if path.name != 'result.json':
                (temporary/path.name).symlink_to(path, target_is_directory=path.is_dir())
        false_result = json.loads((root/'result.json').read_text())
        index = next(i for i, row in enumerate(false_result['rows']) if row['arm'] == 'geo_fixed')
        false_result['rows'][index]['steps'][0]['retained_count'] += 1
        (temporary/'result.json').write_text(json.dumps(false_result))
        rejected = audit(temporary)
        failures = [check for check in rejected['checks'] if not check['passed']]
        specific = any(check['name'] == f'reported/rows/{index}/steps/0/retained_count'
                       for check in failures)
    unchanged = all((root/p).is_file() and sha(root/p) == pin for p, pin in before.items())
    preflight = json.loads((root/'preflight.json').read_text())
    frozen = preflight['frozen_sources'] == json.loads((root/'sources.json').read_text())
    return dict(passed=bool(saved['qualified'] and repeated['qualified'] and same
                           and not rejected['qualified'] and specific and unchanged and frozen),
                repeated_checks_identical=same, repeat_qualified=repeated['qualified'],
                false_count_rejected=not rejected['qualified'], specific_false_count_detected=specific,
                false_count_failures=failures, original_artifacts_unchanged=unchanged,
                preflight_and_production_sources_identical=frozen,
                verified_artifacts=before, result_sha256=sha(root/'result.json'),
                independent_audit_sha256=sha(root/'independent_audit.json'),
                verifier_sha256=sha(__file__), elapsed_seconds=time.perf_counter()-started,
                new_integrations=0,
                scope='Read-only original outputs; only one temporary reported count is changed. No new conditions, trajectories or acceptance limits.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root')
    args = parser.parse_args()
    outcome = verify(args.root)
    with (Path(args.root)/'verification.json').open('x') as stream:
        stream.write(json.dumps(outcome, indent=2)+'\n')
    print(json.dumps({k: v for k, v in outcome.items() if k != 'verified_artifacts'}))
    raise SystemExit(0 if outcome['passed'] else 1)
