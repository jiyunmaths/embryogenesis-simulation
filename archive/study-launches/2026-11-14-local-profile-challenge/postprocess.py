"""Qualify and describe the completed fixed matrix; never run another case."""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

REPO = Path(__file__).resolve().parents[3]
ARCHIVE = Path(__file__).resolve().parent
ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/local-profile-challenge-v1')


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run(command, log, allow_failure=False):
    with (ARCHIVE/log).open('x') as stream:
        completed = subprocess.run(command, cwd=REPO, stdout=stream, stderr=subprocess.STDOUT)
    if not allow_failure:
        completed.check_returncode()
    return completed.returncode


def main():
    result = json.loads((ROOT/'result.json').read_text())
    assert result['complete']
    assert len(result['cases']) == 480 and result['solver_segments'] == 960
    preflight = json.loads((ARCHIVE/'preflight.json').read_text())
    assert preflight['frozen_sources'] == json.loads((ROOT/'sources.json').read_text())
    assert all(sha(REPO/name) == pin for name, pin in preflight['frozen_sources'].items())
    for name in ['preflight.json', 'preflight.log', 'preflight.py', 'launch.sh', 'run.log', 'verify.py', 'describe.py', 'postprocess.py']:
        assert not (ROOT/name).exists()
        shutil.copy2(ARCHIVE/name, ROOT/name)
    shutil.copy2(REPO/'docs/local_profile_challenge_preflight.json', ROOT/'source_preflight.json')
    run([sys.executable, '-m', 'benchmarks.stage_response.local_profile_challenge_audit', str(ROOT)], 'audit.log', allow_failure=True)
    audit = json.loads((ROOT/'independent_audit.json').read_text())
    assert audit['passed']
    progress = dict(phase='numerically_qualified' if audit['qualified'] else 'numerical_failure', complete=True, trajectories=480, segments=960,
                    numerical_pass=result['numerical_pass'], independent_qualified=audit['qualified'], report_and_archive_pending=True,
                    elapsed_integration_and_summary_seconds=result['elapsed_seconds'])
    (ROOT/'progress.json').write_text(json.dumps(progress, indent=2)+'\n')
    run([sys.executable, str(ARCHIVE/'verify.py'), str(ROOT)], 'verification.log')
    for name in ['launch.json', 'independent_audit.json', 'verification.json']:
        shutil.copy2(ROOT/name, ARCHIVE/name)
    if not audit['qualified']:
        print(json.dumps(dict(qualified=False, preserved_numerical_failure=True,
                              failed=[c for c in audit['numerical_checks'] if not c['passed']])))
        return
    run([sys.executable, str(ARCHIVE/'describe.py')], 'description.log')
    run([sys.executable, '-m', 'benchmarks.stage_response.local_profile_challenge_plot', '--root', str(ROOT)], 'plot.log')
    shutil.copy2(ARCHIVE/'assessment_metrics.json', ROOT/'assessment_metrics.json')
    print(json.dumps(dict(qualified=True, cases=480, numerical_checks=len(result['numerical_checks']),
                          independent_checks=len(audit['checks']),
                          result_sha256=sha(ROOT/'result.json'), independent_audit_sha256=sha(ROOT/'independent_audit.json'))))


if __name__ == '__main__':
    main()
