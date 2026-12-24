"""Read-only independent audit repetition and temporary false-count challenge."""
from pathlib import Path
import argparse
import hashlib
import json
import tempfile
import time

from benchmarks.stage_response.growing_local_formation_audit import audit


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def verify(root):
    root = Path(root).resolve()
    started = time.perf_counter()
    before = {str(p.relative_to(root)): sha(p) for p in root.rglob('*') if p.is_file()}
    saved = json.loads((root/'independent_audit.json').read_text())
    repeated = audit(root)
    same = {k: v for k, v in saved.items() if k != 'elapsed_seconds'} == {
        k: v for k, v in repeated.items() if k != 'elapsed_seconds'}
    with tempfile.TemporaryDirectory(prefix='growing-local-false-count-') as directory:
        temporary = Path(directory)
        for path in root.iterdir():
            if path.name != 'result.json':
                (temporary/path.name).symlink_to(path, target_is_directory=path.is_dir())
        false_result = json.loads((root/'result.json').read_text())
        assert false_result['rows'][3]['context'] == 'local'
        assert false_result['rows'][3]['arm'] == 'divided'
        false_result['rows'][3]['steps'][0]['retained_count'] += 1
        (temporary/'result.json').write_text(json.dumps(false_result))
        rejected = audit(temporary)
        failures = [c for c in rejected['checks'] if not c['passed']]
        specific = any(c['name'] == 'reported/rows/3/steps/0/retained_count' for c in failures)
    unchanged = all((root/p).is_file() and sha(root/p) == pin for p, pin in before.items())
    freeze = json.loads((root/'preflight.json').read_text())
    sources = json.loads((root/'sources.json').read_text())
    frozen = freeze['frozen_sources'] == sources
    return dict(passed=bool(saved['qualified'] and repeated['qualified'] and same and
                           not rejected['qualified'] and specific and unchanged and frozen),
                repeat_qualified=repeated['qualified'], repeated_checks_identical=same,
                false_count_rejected=not rejected['qualified'], specific_false_count_detected=specific,
                false_count_failures=failures, original_artifacts_unchanged=unchanged,
                preflight_and_production_sources_identical=frozen,
                verified_artifacts=before, result_sha256=sha(root/'result.json'),
                independent_audit_sha256=sha(root/'independent_audit.json'),
                verifier_sha256=sha(__file__), elapsed_seconds=time.perf_counter()-started,
                new_integrations=0,
                scope='Read-only original outputs. Only a temporary reported count is changed; no new trajectory or gate changes.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root')
    args = parser.parse_args()
    outcome = verify(args.root)
    (Path(args.root)/'verification.json').write_text(json.dumps(outcome, indent=2)+'\n')
    print(json.dumps({k: v for k, v in outcome.items() if k != 'verified_artifacts'}))
    raise SystemExit(0 if outcome['passed'] else 1)
