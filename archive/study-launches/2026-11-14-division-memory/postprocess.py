"""Audit the complete registered matrix before interpreting or plotting it."""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

REPO = Path(__file__).resolve().parents[3]
ARCHIVE = Path(__file__).resolve().parent
ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/division-memory-v1')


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
    assert result['complete'] and len(result['cases']) == 768
    assert result['solver_segments'] == 3072
    preflight = json.loads((ARCHIVE/'preflight.json').read_text())
    assert preflight['frozen_sources'] == json.loads((ROOT/'sources.json').read_text())
    assert all(sha(REPO/name) == pin for name, pin in preflight['frozen_sources'].items())
    for name in ['preflight.json', 'preflight.log', 'preflight.py', 'launch.sh', 'run.log',
                 'verify.py', 'describe.py', 'postprocess.py']:
        assert not (ROOT/name).exists()
        shutil.copy2(ARCHIVE/name, ROOT/name)
    run([sys.executable, '-m', 'benchmarks.stage_response.division_memory_audit', str(ROOT)], 'audit.log', allow_failure=True)
    audit = json.loads((ROOT/'independent_audit.json').read_text())
    assert audit['passed'], [v for v in audit['checks'] if not v['passed']]
    progress = dict(phase='numerically_qualified' if audit['qualified'] else 'numerical_failure',
                    complete=True, trajectories=768, segments=3072,
                    numerical_pass=result['numerical_pass'], independent_qualified=audit['qualified'],
                    elapsed_integration_and_summary_seconds=result['elapsed_seconds'])
    (ROOT/'progress.json').write_text(json.dumps(progress, indent=2)+'\n')
    for name in ['launch.json', 'independent_audit.json']:
        shutil.copy2(ROOT/name, ARCHIVE/name)
    if not audit['qualified']:
        print(json.dumps(dict(qualified=False, preserved_numerical_failure=True,
                              failed=[c for c in audit['numerical_checks'] if not c['passed']])))
        return
    run([sys.executable, str(ARCHIVE/'verify.py'), str(ROOT)], 'verification.log')
    shutil.copy2(ROOT/'verification.json', ARCHIVE/'verification.json')
    run([sys.executable, str(ARCHIVE/'describe.py')], 'description.log')
    run([sys.executable, '-m', 'benchmarks.stage_response.division_memory_plot', str(ROOT)], 'plot.log')
    shutil.copy2(ARCHIVE/'assessment_metrics.json', ROOT/'assessment_metrics.json')
    notes = json.loads((ROOT/'figure_notes.json').read_text())
    (REPO/'docs/images').mkdir(exist_ok=True)
    for figure in notes['figures']:
        for extension in ['png', 'svg']:
            shutil.copy2(ROOT/(figure+'.'+extension), REPO/'docs/images'/(figure+'.'+extension))
    print(json.dumps(dict(qualified=True, cases=768,
                          numerical_checks=len(result['numerical_checks']),
                          independent_checks=len(audit['checks']),
                          result_sha256=sha(ROOT/'result.json'),
                          independent_audit_sha256=sha(ROOT/'independent_audit.json'))))


if __name__ == '__main__':
    main()
