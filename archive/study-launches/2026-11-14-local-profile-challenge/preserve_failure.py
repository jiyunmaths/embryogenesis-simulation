"""Close the original numerical failure without promoting its scientific counts."""
import hashlib
import json
from pathlib import Path
import shutil

ARCHIVE = Path(__file__).resolve().parent
ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/local-profile-challenge-v1')


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    result = json.loads((ROOT/'result.json').read_text())
    audit = json.loads((ROOT/'independent_audit.json').read_text())
    verification = json.loads((ROOT/'verification.json').read_text())
    assert result['complete'] and not result['numerical_pass'] and audit['passed'] and not audit['qualified']
    assert verification['passed'] and not verification['repeat_qualified']
    assert all(sha(ROOT/name) == pin for name, pin in verification['verified_artifacts'].items())
    for name in ['audit.log', 'verification.log', 'preserve_failure.py']:
        assert not (ROOT/name).exists()
        shutil.copy2(ARCHIVE/name, ROOT/name)
    diagnosis = Path('/tmp/local_profile_challenge_solver_localization.json')
    assert diagnosis.is_file()
    shutil.copy2(diagnosis, ROOT/'solver_localization.json')
    report = dict(complete=True, numerically_qualified=False, cases=480, segments=960,
                  failed=[check for check in result['numerical_checks'] if not check['passed']],
                  independent_reconstruction_passed=audit['passed'],
                  independent_checks=len(audit['checks']), numerical_checks=len(audit['numerical_checks']),
                  read_only_repeat_and_false_count_challenge_passed=verification['passed'],
                  scope='Original result is preserved as a numerical failure, not silently replaced or promoted. A separately registered whole-battery accuracy confirmation may use identical physical conditions and stricter tolerances; it does not retroactively pass this run.',
                  warnings='Three SciPy BDF internal invalid-subtract warnings remain in run.log. All saved accepted/sample states are finite. An uninitialized internal work-array subtraction is a plausible implementation explanation, not a demonstrated case-linked diagnosis.')
    with (ROOT/'failure_assessment.json').open('x') as stream:
        stream.write(json.dumps(report, indent=2)+'\n')
    files = {str(p.relative_to(ROOT)): sha(p) for p in sorted(ROOT.rglob('*')) if p.is_file() and p.name != 'manifest.json'}
    with (ROOT/'manifest.json').open('x') as stream:
        stream.write(json.dumps(dict(version='local-profile-challenge-initial-failure-archive-v1', files=files,
                                     scope='Immutable original failed study; all files except this manifest.'), indent=2)+'\n')
    assert all(sha(ROOT/name) == pin for name, pin in files.items())
    for name in ['failure_assessment.json', 'solver_localization.json', 'manifest.json']:
        shutil.copy2(ROOT/name, ARCHIVE/name)
    print(json.dumps(dict(preserved_failure=True, files=len(files), manifest_sha256=sha(ROOT/'manifest.json'))))


if __name__ == '__main__':
    main()
