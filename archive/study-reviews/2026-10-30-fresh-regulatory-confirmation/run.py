"""Four additional CPU references; reuse the unchanged independent worker."""
import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from contextlib import contextmanager
import fcntl
import importlib.util
from itertools import combinations,product
import os
from multiprocessing import get_context
from pathlib import Path
import subprocess
import sys
import time
import traceback

REPO=Path(__file__).resolve().parents[3]
HERE=Path(__file__).resolve().parent
PREVIOUS=REPO/'archive/study-reviews/2026-10-30-fresh-regulatory-reference'
spec=importlib.util.spec_from_file_location('confirmation_worker_source',PREVIOUS/'run.py')
R=importlib.util.module_from_spec(spec);sys.modules[spec.name]=R;spec.loader.exec_module(R)
PRIOR=R.DEST
DEST=PRIOR.with_name('fresh-regulatory-reference-confirmation')


@contextmanager
def output_directory(root):
    original=R.DEST
    if Path(root).resolve() in (PRIOR.resolve(),R.SOURCE.resolve()):
        raise ValueError('Never write a confirmation into a historical study')
    R.DEST=Path(root)
    try:yield
    finally:R.DEST=original


def solve(job):
    with output_directory(DEST):
        return R.solve(job)


def planned_jobs():
    return [dict(key=f'refined_{method}_confirmation_{cap}',source='h1201_control_refined',clock='refined',
        method=method,tolerance='confirmation',rtol=1e-13,atol=1e-15,cap=cap,max_step=step)
        for method,(cap,step) in product(('Radau','BDF'),(('original_step',.01875),('quarter_step',.0046875)))]


def prepare():
    if DEST.exists():raise FileExistsError('Never overwrite a study: '+str(DEST))
    old=R.read(PRIOR/'protocol.json');audit=R.read(PRIOR/'review.json');assessment=R.read(PRIOR/'assessment.json')
    assert not audit['reference_recovery_passed'] and audit['review_integrity_passed']
    assert R.read(PRIOR/'status.json')['state']=='failed_reviewed'
    pins=dict(audit['pinned_sha256']);R.verify(dict(pinned_sha256=pins))
    reused=[]
    for row in assessment['results']:
        j=row['job']
        if j['clock']=='refined' and j['tolerance']=='stricter':
            reused.append(dict(folder=str(PRIOR/j['key']),result=row))
    assert len(reused)==4
    fine=[x for x in assessment['comparisons'] if x['clock']=='fine']
    assert len(fine)==28 and all(x['passed'] for x in fine)
    extras=[PRIOR/'protocol.json',PRIOR/'review.json',PRIOR/'status.json',PRIOR/'assessment.json',
        R.SOURCE/'pairs/control.json',PREVIOUS/'run.py',PREVIOUS/'review.py',Path(__file__),HERE/'review.py',
        REPO/'docs/fresh_regulatory_reference_confirmation.md',REPO/'docs/fresh_regulatory_reference_recovery_assessment.md',
        REPO/'docs/fresh_regulatory_reference_recovery_assessment.json',REPO/'tests/test_fresh_regulatory_confirmation.py',HERE/'tests.log']
    pins.update({str(f):R.sha(f) for f in extras})
    p=dict(created_utc=R.now(),source=str(R.SOURCE),root=str(DEST),previous=str(PRIOR),jobs=planned_jobs(),
        chemistry=old['chemistry'],limits=old['limits'],workers=4,reused=reused,
        accepted_fine_comparisons=fine,prior_review_sha256=R.sha(PRIOR/'review.json'),pinned_sha256=pins,
        scope='Four new references on the saved refined geometry; both original failed studies retained',
        gpu_required=False,independent_histories=[1201],branch='control',
        environment=dict(python=sys.version,numpy=R.np.__version__,scipy=R.scipy.__version__,executable=sys.executable))
    R.verify(p);DEST.mkdir();(DEST/'sources').mkdir()
    for f in (Path(__file__),HERE/'review.py',REPO/'docs/fresh_regulatory_reference_confirmation.md',REPO/'tests/test_fresh_regulatory_confirmation.py',HERE/'tests.log'):
        (DEST/'sources'/f.name).write_bytes(f.read_bytes())
    R.write(DEST/'protocol.json',p);R.write(DEST/'status.json',dict(state='prepared',protocol_sha256=R.sha(DEST/'protocol.json'),updated_utc=R.now()))
    print(dict(new_jobs=4,reused_refined=len(reused),reused_fine_pairs=len(fine),pins=len(pins),root=str(DEST)),flush=True)


def run():
    with (DEST/'coordinator.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        p=R.read(DEST/'protocol.json');s=R.read(DEST/'status.json')
        assert s['state']=='prepared' and s['protocol_sha256']==R.sha(DEST/'protocol.json')
        for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):assert os.environ.get(name)=='1'
        R.verify(p);begin=time.monotonic();results=[];failures=[]
        try:
            R.write(DEST/'status.json',dict(state='running',completed=0,total=4,updated_utc=R.now()))
            with ProcessPoolExecutor(4,mp_context=get_context('spawn')) as pool:
                futures={pool.submit(solve,j):j for j in p['jobs']}
                for future in as_completed(futures):
                    try:
                        row=future.result();results.append(row)
                        print(row['job']['key'],row['passed'],row['errors'],row['seconds'],flush=True)
                    except Exception:failures.append(dict(job=futures[future],error=traceback.format_exc()))
                    R.write(DEST/'status.json',dict(state='running',completed=len(results),total=4,failures=failures,seconds=time.monotonic()-begin,updated_utc=R.now()))
            if failures:raise RuntimeError(str(failures))
            rows=p['reused']+[dict(folder=str(DEST/x['job']['key']),result=x) for x in results]
            comparisons=[]
            R.write(DEST/'status.json',dict(state='comparing_native_arrays',completed=4,total=4,updated_utc=R.now()))
            for a,b in combinations(rows,2):
                err=R.compare(Path(a['folder'])/'native.npz',Path(b['folder'])/'native.npz')
                comparisons.append(dict(first=a['result']['job']['key'],second=b['result']['job']['key'],
                    passed=err['max_log']<p['limits']['solver_log'],**err))
            outcome=dict(complete=True,passed=all(x['passed'] for x in results+comparisons),records=rows,
                comparisons=comparisons,reused_fine_comparisons=p['accepted_fine_comparisons'],
                protocol_sha256=R.sha(DEST/'protocol.json'),completed_utc=R.now(),separate_saved_data_review_required=True)
            R.write(DEST/'assessment.json',outcome);R.verify(p)
            R.write(DEST/'status.json',dict(state='saved_data_review',completed=4,total=4,updated_utc=R.now()))
            with (HERE/'review.log').open('xb') as log:
                review=subprocess.run([sys.executable,str(HERE/'review.py')],cwd=REPO,stdout=log,stderr=subprocess.STDOUT)
            if review.returncode:raise RuntimeError('Saved-data review failed; see review.log')
            report=R.read(HERE/'review.json');R.write(DEST/'review.json',report)
            R.write(DEST/'status.json',dict(state='complete_reviewed' if report['reference_confirmation_passed'] else 'failed_reviewed',
                passed=report['reference_confirmation_passed'],completed=4,total=4,seconds=time.monotonic()-begin,
                review_sha256=R.sha(DEST/'review.json'),updated_utc=R.now()))
            print('Confirmation reviewed:',report['reference_confirmation_passed'],'seconds',time.monotonic()-begin,flush=True)
        except Exception:
            R.write(DEST/'status.json',dict(state='failed',passed=False,error=traceback.format_exc(),seconds=time.monotonic()-begin,updated_utc=R.now()))
            raise


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=('prepare','run'));args=parser.parse_args()
    prepare() if args.action=='prepare' else run()
