"""Read-only repeat and deliberately false reported-count test; no integration."""
from pathlib import Path
import argparse
import hashlib
import json
import tempfile
import time

from benchmarks.stage_response.growing_profile_formation_audit import audit


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def verify(root):
    root = Path(root).resolve()
    started = time.perf_counter()
    before = {str(p.relative_to(root)): sha(p) for p in root.rglob('*') if p.is_file()}
    saved = json.loads((root / 'independent_audit.json').read_text())
    repeat = audit(root)
    # Audit runtime is descriptive; every reconstructed check must agree.
    same = {k: v for k, v in saved.items() if k != 'elapsed_seconds'} == {
        k: v for k, v in repeat.items() if k != 'elapsed_seconds'}
    with tempfile.TemporaryDirectory(prefix='growing-profile-false-count-') as directory:
        temporary = Path(directory)
        for path in root.iterdir():
            if path.name != 'result.json':
                (temporary / path.name).symlink_to(path, target_is_directory=path.is_dir())
        false_result = json.loads((root / 'result.json').read_text())
        false_result['rows'][1]['steps'][0]['retained_count'] += 1
        (temporary / 'result.json').write_text(json.dumps(false_result))
        rejected = audit(temporary)
        failures = [c for c in rejected['checks'] if not c['passed']]
        detected = any(c['name'] == 'reported/row/divided/0/retained_count' for c in failures)
    unchanged = all((root / p).is_file() and sha(root / p) == pin for p, pin in before.items())
    return dict(passed=bool(saved['qualified'] and repeat['qualified'] and same and
                            not rejected['qualified'] and detected and unchanged),
                repeat_qualified=repeat['qualified'], repeated_checks_identical=same,
                false_count_rejected=not rejected['qualified'], specific_false_count_detected=detected,
                false_count_failures=failures, original_artifacts_unchanged=unchanged,
                verified_artifacts=before, result_sha256=sha(root / 'result.json'),
                independent_audit_sha256=sha(root / 'independent_audit.json'),
                verifier_sha256=sha(__file__), elapsed_seconds=time.perf_counter()-started,
                new_integrations=0,
                scope='Read-only original artifacts; only a temporary result copy is corrupted.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root')
    args = parser.parse_args()
    result = verify(args.root)
    (Path(args.root) / 'verification.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({k: v for k, v in result.items() if k != 'verified_artifacts'}))
    raise SystemExit(0 if result['passed'] else 1)
