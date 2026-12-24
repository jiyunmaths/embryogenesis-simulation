"""Repeat the independent reader and reject a false robust recovery count."""
import argparse
import hashlib
import json
from pathlib import Path
import tempfile
import time

from benchmarks.stage_response.local_profile_challenge_accuracy_audit import audit


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def verify(root):
    root = Path(root).resolve()
    started = time.perf_counter()
    before = {str(p.relative_to(root)): sha(p) for p in root.rglob('*') if p.is_file()}
    saved = json.loads((root/'independent_audit.json').read_text())
    repeated = audit(root)
    comparable = lambda value: {k: v for k, v in value.items() if k != 'elapsed_seconds'}
    identical = comparable(saved) == comparable(repeated)
    with tempfile.TemporaryDirectory(prefix='local-profile-false-count-') as directory:
        temporary = Path(directory)
        for path in root.iterdir():
            if path.name != 'result.json':
                (temporary/path.name).symlink_to(path, target_is_directory=path.is_dir())
        changed = json.loads((root/'result.json').read_text())
        changed['robust_rows'][0]['recovered_both_count'] += 1
        (temporary/'result.json').write_text(json.dumps(changed))
        rejected = audit(temporary)
        failures = [check for check in rejected['checks'] if not check['passed']]
        specific = any(check['name'] == 'reported/robust_rows/0/recovered_both_count'
                       for check in failures)
    unchanged = all(sha(root/name) == pin for name, pin in before.items())
    frozen = (json.loads((root/'preflight.json').read_text())['frozen_sources']
              == json.loads((root/'sources.json').read_text()))
    passed = (saved['passed'] and repeated['passed'] and identical
              and not rejected['passed'] and specific and unchanged and frozen)
    return dict(passed=bool(passed), repeated_checks_identical=identical,
                repeat_qualified=repeated['qualified'], false_count_rejected=not rejected['passed'],
                specific_false_count_detected=specific, false_count_failures=failures,
                original_artifacts_unchanged=unchanged,
                preflight_and_production_sources_identical=frozen, verified_artifacts=before,
                result_sha256=sha(root/'result.json'), independent_audit_sha256=sha(root/'independent_audit.json'),
                verifier_sha256=sha(__file__), elapsed_seconds=time.perf_counter()-started,
                new_integrations=0,
                scope='Only a temporary reported count changes; original saved paths, report and acceptance limits are read-only.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root')
    args = parser.parse_args()
    result = verify(args.root)
    with (Path(args.root)/'verification.json').open('x') as stream:
        stream.write(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(json.dumps({k: v for k, v in result.items() if k != 'verified_artifacts'}))
    raise SystemExit(0 if result['passed'] else 1)
