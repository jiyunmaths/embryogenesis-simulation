"""Restart only the two interrupted Radau solves under the fixed protocol."""
from concurrent.futures import ProcessPoolExecutor, as_completed
import fcntl
import importlib.util
from itertools import combinations
from multiprocessing import get_context
import os
from pathlib import Path
import subprocess
import sys
import time
import traceback

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('fixed_confirmation_run', HERE / 'run.py')
C = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = C
spec.loader.exec_module(C)
R = C.R


def task(job):
    return C.solve(job)


def run():
    root = C.DEST
    with (root / 'coordinator.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        p = R.read(root / 'protocol.json')
        launch = R.read(C.REPO / 'docs/fresh_regulatory_reference_confirmation_launch.json')
        assert R.sha(root / 'protocol.json') == launch['protocol_sha256']
        assert p['jobs'] == C.planned_jobs()
        R.verify(p)
        for key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
            assert os.environ.get(key) == '1', key
        interrupted = root / 'interrupted-before-resume-2026-10-30'
        assert not interrupted.exists(), 'Resume already attempted; preserve its artifacts'
        for name in ('assessment.json', 'review.json', 'resume.json'):
            assert not (root / name).exists(), name
        assert not (HERE / 'resume-review.log').exists()
        completed, pending, preserved = [], [], {}
        for job in p['jobs']:
            folder = root / job['key']
            file = folder / 'result.json'
            if file.exists():
                result = R.read(file)
                assert result['job'] == job and result['complete'] and result['passed']
                for name, digest in result['files'].items():
                    assert R.sha(folder / name) == digest
                completed.append(result)
                preserved.update({str(f): R.sha(f) for f in folder.iterdir() if f.is_file()})
            else:
                assert (folder / 'progress.json').exists()
                assert not (folder / 'failure.json').exists()
                pending.append(job)
        assert len(completed) == len(pending) == 2
        assert all(x['job']['method'] == 'BDF' for x in completed)
        assert all(x['method'] == 'Radau' for x in pending)
        print('Verified protocol, 192 pinned files, and two completed BDF cases; restarting only Radau.', flush=True)
        interrupted.mkdir()
        (interrupted / 'status.json').write_bytes((root / 'status.json').read_bytes())
        for job in pending:
            (root / job['key']).rename(interrupted / job['key'])
        sources = (Path(__file__), HERE / 'run.py', HERE / 'review.py',
                   C.REPO / 'docs/fresh_regulatory_reference_confirmation_resume.md')
        manifest = dict(created_utc=R.now(), pid=os.getpid(),
            protocol_sha256=R.sha(root / 'protocol.json'),
            completed_reused=[x['job']['key'] for x in completed],
            restarted=[x['key'] for x in pending], workers=2,
            preserved_sha256=preserved,
            source_sha256={str(f): R.sha(f) for f in sources},
            interrupted_sha256={str(f): R.sha(f) for f in interrupted.rglob('*') if f.is_file()},
            interruption_cause='Unknown; coordinator and workers absent without recorded exception',
            scope='Unchanged protocol and equations; missing solves restart from original initial state; no GPU or new science job')
        R.write(root / 'resume.json', manifest)
        begin = time.monotonic()
        failures = []
        R.write(root / 'status.json', dict(state='resumed_running', completed=2, total=4,
                                          active_workers=2, updated_utc=R.now()))
        try:
            with ProcessPoolExecutor(2, mp_context=get_context('spawn')) as pool:
                futures = {pool.submit(task, job): job for job in pending}
                for future in as_completed(futures):
                    try:
                        row = future.result()
                        completed.append(row)
                        print(row['job']['key'], row['passed'], row['errors'], row['seconds'], flush=True)
                    except Exception:
                        failures.append(dict(job=futures[future], error=traceback.format_exc()))
                    R.write(root / 'status.json', dict(state='resumed_running', completed=len(completed),
                        total=4, failures=failures, seconds=time.monotonic()-begin, updated_utc=R.now()))
            if failures:
                raise RuntimeError(str(failures))
            rows = p['reused'] + [dict(folder=str(root / x['job']['key']), result=x) for x in completed]
            comparisons = []
            R.write(root / 'status.json', dict(state='comparing_native_arrays', completed=4, total=4, updated_utc=R.now()))
            for a, b in combinations(rows, 2):
                error = R.compare(Path(a['folder']) / 'native.npz', Path(b['folder']) / 'native.npz')
                comparisons.append(dict(first=a['result']['job']['key'], second=b['result']['job']['key'],
                    passed=error['max_log'] < p['limits']['solver_log'], **error))
            assert len(comparisons) == 28
            outcome = dict(complete=True, passed=all(x['passed'] for x in completed+comparisons),
                records=rows, comparisons=comparisons, reused_fine_comparisons=p['accepted_fine_comparisons'],
                protocol_sha256=R.sha(root / 'protocol.json'), completed_utc=R.now(), separate_saved_data_review_required=True)
            R.write(root / 'assessment.json', outcome)
            R.verify(p)
            assert R.sha(root / 'protocol.json') == manifest['protocol_sha256']
            for mapping in ('preserved_sha256', 'source_sha256', 'interrupted_sha256'):
                for file, digest in manifest[mapping].items():
                    assert R.sha(file) == digest, file
            R.write(root / 'status.json', dict(state='saved_data_review', completed=4, total=4, updated_utc=R.now()))
            with (HERE / 'resume-review.log').open('xb') as log:
                audit = subprocess.run([sys.executable, str(HERE / 'review.py')], cwd=C.REPO,
                                       stdout=log, stderr=subprocess.STDOUT)
            if audit.returncode:
                raise RuntimeError('Independent saved-data audit failed; see resume-review.log')
            report = R.read(HERE / 'review.json')
            R.write(root / 'review.json', report)
            R.write(root / 'status.json', dict(
                state='complete_reviewed' if report['reference_confirmation_passed'] else 'failed_reviewed',
                passed=report['reference_confirmation_passed'], review_integrity_passed=report['review_integrity_passed'],
                completed=4, total=4, resume_seconds=time.monotonic()-begin,
                review_sha256=R.sha(root / 'review.json'), updated_utc=R.now()))
            print('Confirmation reviewed:', report['reference_confirmation_passed'],
                  'resume seconds', time.monotonic()-begin, flush=True)
        except Exception:
            error = traceback.format_exc()
            R.write(root / 'resume-failure.json', dict(error=error, updated_utc=R.now()))
            R.write(root / 'status.json', dict(state='resume_failed', passed=False,
                error=error, completed=len(completed), total=4, updated_utc=R.now()))
            raise


if __name__ == '__main__':
    run()
