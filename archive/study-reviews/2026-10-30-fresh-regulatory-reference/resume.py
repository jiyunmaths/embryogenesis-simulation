"""Resume only unfinished cases, retaining interrupted artifacts and fixed protocol."""
from concurrent.futures import ProcessPoolExecutor,as_completed
import fcntl
import importlib.util
from multiprocessing import get_context
import os
from pathlib import Path
import subprocess
import sys
import time
import traceback

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('fixed_fresh_reference_run',HERE/'run.py')
R=importlib.util.module_from_spec(spec);sys.modules[spec.name]=R;spec.loader.exec_module(R)


def task(job):
    return R.solve(job)


def run():
    root=R.DEST
    with (root/'coordinator.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        p=R.read(root/'protocol.json');R.verify(p)
        for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
            assert os.environ.get(key)=='1',key
        interrupted=root/'interrupted-before-resume-2026-10-30'
        if interrupted.exists():raise FileExistsError('This resume attempt was already started')
        completed=[];pending=[];preserved={}
        for job in p['jobs']:
            folder=root/job['key'];file=folder/'result.json'
            if file.exists():
                result=R.read(file);assert result['job']==job and result['complete']
                for name,digest in result['files'].items():assert R.sha(folder/name)==digest
                completed.append(result)
                preserved[str(file)]=R.sha(file)
                preserved.update({str(folder/name):digest for name,digest in result['files'].items()})
            else:pending.append(job)
        assert len(completed)==12 and len(pending)==4
        assert all(j['clock']=='refined' and j['tolerance']=='stricter' for j in pending)
        interrupted.mkdir();(interrupted/'status.json').write_bytes((root/'status.json').read_bytes())
        for job in pending:
            folder=root/job['key']
            if folder.exists():folder.rename(interrupted/job['key'])
        manifest=dict(created_utc=R.now(),pid=os.getpid(),protocol_sha256=R.sha(root/'protocol.json'),
            completed_reused=[x['job']['key'] for x in completed],restarted=[x['key'] for x in pending],
            preserved_sha256=preserved,source_sha256={str(f):R.sha(f) for f in (Path(__file__),HERE/'run.py',HERE/'review.py')},
            interruption_cause='Unknown; prior coordinator and workers absent, no completion or error record',
            scope='Same equations, inputs, solver settings and gates; unfinished integrations restart from the original initial state; no GPU work')
        R.write(root/'resume.json',manifest);begin=time.monotonic();failures=[]
        R.write(root/'status.json',dict(state='resumed_running',completed=len(completed),total=16,updated_utc=R.now()))
        try:
            with ProcessPoolExecutor(4,mp_context=get_context('spawn')) as pool:
                futures={pool.submit(task,j):j for j in pending}
                for future in as_completed(futures):
                    try:
                        result=future.result();completed.append(result)
                        print(result['job']['key'],result['passed'],result['seconds'],flush=True)
                    except Exception:failures.append(dict(job=futures[future],error=traceback.format_exc()))
                    R.write(root/'status.json',dict(state='resumed_running',completed=len(completed),total=16,
                        failures=failures,seconds=time.monotonic()-begin,updated_utc=R.now()))
            if failures:raise RuntimeError(str(failures))
            R.write(root/'status.json',dict(state='comparing_native_arrays',completed=16,updated_utc=R.now()))
            result=R.assess(p,completed);R.verify(p)
            for file,expected in preserved.items():assert R.sha(file)==expected
            for file,expected in manifest['source_sha256'].items():assert R.sha(file)==expected
            R.write(root/'status.json',dict(state='complete_pending_review' if result['passed'] else 'failed_pending_review',
                passed=result['passed'],completed=16,resume_seconds=time.monotonic()-begin,updated_utc=R.now()))
            with (HERE/'review.log').open('xb') as log:
                audit=subprocess.run([sys.executable,str(HERE/'review.py')],cwd=R.REPO,stdout=log,stderr=subprocess.STDOUT)
            if audit.returncode:raise RuntimeError('Saved-data review failed; see review.log')
            review=R.read(HERE/'review.json');R.write(root/'review.json',review)
            R.write(root/'status.json',dict(state='complete_reviewed' if review['reference_recovery_passed'] else 'failed_reviewed',
                passed=review['reference_recovery_passed'],review_integrity_passed=review['review_integrity_passed'],
                completed=16,resume_seconds=time.monotonic()-begin,review_sha256=R.sha(root/'review.json'),updated_utc=R.now()))
            print('Completed saved-data review; recovery passed:',review['reference_recovery_passed'],flush=True)
        except Exception:
            R.write(root/'resume-failure.json',dict(error=traceback.format_exc(),updated_utc=R.now()))
            R.write(root/'status.json',dict(state='resume_failed',passed=False,error=traceback.format_exc(),updated_utc=R.now()))
            raise


if __name__=='__main__':run()
