"""Run the prepared solve-free reviews after the registered panel finishes."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

import psutil

HERE = Path(__file__).resolve().parent
ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-four-cell-unseen-v1')


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def write(path, value):
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False)+'\n')
    temporary.replace(path)


def main():
    registration = json.loads((HERE/'review_registration.json').read_text())
    for name, expected in registration['source_hashes'].items():
        if sha(HERE/name) != expected:
            raise ValueError('Prepared review source changed: '+name)
    analysis = ROOT/'analysis'
    analysis.mkdir(exist_ok=True)
    status = analysis/'automatic_review.json'
    started = time.time()
    deadline = started + 4*3600
    write(status, dict(phase='waiting_for_producer', started_unix=started,
        source_hashes=registration['source_hashes'], new_dynamics=0, no_automatic_retries=True))
    while not ((ROOT/'result.json').is_file() and (ROOT/'receipt.json').is_file()):
        if time.time() > deadline:
            raise TimeoutError('Four-hour review wait elapsed')
        active = False
        for p in psutil.process_iter(['cmdline']):
            try:
                args = p.info['cmdline'] or []
                if '-m' in args and 'benchmarks.free_four_cell_unseen' in args and str(ROOT) in args:
                    active = True
                    break
            except (psutil.NoSuchProcess, psutil.AccessDenied):
                pass
        if not active:
            write(status, dict(phase='producer_incomplete', passed=False,
                message='Producer exited without both result and receipt; preserve partial data.', new_dynamics=0))
            return 1
        time.sleep(30)
    environment = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
                       MKL_NUM_THREADS='1', NUMBA_NUM_THREADS='1')
    checks = [
        ('independent_assessment.py', 'independent_assessment.json', '--report'),
        ('surface_diagnostic.py', 'surface_diagnostic.json', '--output'),
    ]
    outcomes = {}
    for script, output, flag in checks:
        for name, expected in registration['source_hashes'].items():
            if sha(HERE/name) != expected:
                raise ValueError('Prepared review source changed: '+name)
        write(status, dict(phase='running_'+script.removesuffix('.py'), completed=outcomes,
            new_dynamics=0, no_automatic_retries=True))
        with (analysis/(script+'.log')).open('x') as log:
            proc = subprocess.run([sys.executable, str(HERE/script), '--root', str(ROOT), flag, str(analysis/output)],
                stdout=log, stderr=subprocess.STDOUT, env=environment, timeout=max(1, deadline-time.time()), check=False)
        report_path = analysis/output
        outcomes[script] = dict(exit_code=proc.returncode, report_exists=report_path.is_file(),
                                report_sha256=sha(report_path) if report_path.is_file() else None)
    assessment_path = analysis/'independent_assessment.json'
    assessment = json.loads(assessment_path.read_text()) if assessment_path.exists() else {}
    write(status, dict(phase='complete', review_integrity_pass=bool(assessment.get('integrity_pass') and
        all(x['exit_code']==0 for x in outcomes.values())),
        registered_qualification=assessment.get('reconstructed_qualified'),
        supplemental_surface_is_separate=True, outcomes=outcomes, elapsed_seconds=time.time()-started,
        source_hashes=registration['source_hashes'], new_dynamics=0, no_automatic_retries=True))
    return 0 if assessment.get('integrity_pass') and all(x['exit_code']==0 for x in outcomes.values()) else 1


if __name__ == '__main__':
    try:
        raise SystemExit(main())
    except Exception as error:
        p = ROOT/'analysis'/'automatic_review_failure.json'
        if p.parent.exists():
            write(p, dict(phase='review_error', passed=False, error=repr(error), new_dynamics=0))
        raise
