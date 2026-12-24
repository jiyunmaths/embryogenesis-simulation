"""Recover exactly six OOM-interrupted cases; preserve the scientific protocol."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import fcntl
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
import traceback

from worker import HERE, OLD, REPO, R, T

ROOT = T.ROOT
RECOVERY = ROOT/'memory-recovery-20261030'
EXPECTED = {'fine_tiny_Radau_reference','fine_tiny_BDF_reference',
            'refined_tiny_Radau_reference','refined_tiny_Radau_tighter',
            'refined_tiny_BDF_reference','refined_tiny_BDF_tighter'}


def inventory(p, root):
    """Reject changed/failed completed results and select only the known gaps."""
    completed=[];missing=[];pins={}
    for job in p['jobs']:
        folder=root/job['key']
        if (folder/'result.json').exists():
            result=R.read(folder/'result.json')
            assert result['complete'] and result['passed'] and result['job']==job
            for name,digest in result['files'].items():assert R.sha(folder/name)==digest
            completed.append(dict(job=job,folder=str(folder),reused=False))
            pins.update({str(f):R.sha(f) for f in folder.iterdir() if f.is_file()})
        else:
            missing.append(job)
    assert len(completed)==4 and {j['key'] for j in missing}==EXPECTED
    return completed,missing,pins


def prepare():
    with (ROOT/'coordinator.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        assert not RECOVERY.exists(),'Never overwrite a recovery'
        p=R.read(ROOT/'protocol.json');R.verify(p)
        v=R.read(HERE/'validation.json');assert v['passed']
        assert v['original_protocol_sha256']==R.sha(ROOT/'protocol.json')
        for f,digest in v['source_hashes'].items():assert R.sha(f)==digest,f
        for case in v['cases']:
            assert case['passed'] and case['all_native_arrays_bitwise_equal']
            for group in ('original_hashes','output_hashes'):
                for f,digest in case[group].items():assert R.sha(f)==digest,f
        completed,missing,pins=inventory(p,ROOT)
        extras=[HERE/name for name in ('run.py','worker.py','review.py','validate.py','validation.json','tests.log','launch.py',
                                      'memory_probe.py','memory-probe.json','interrupted-validation-memory.json',
                                      'streaming-before-diagonal-fix.py')]
        extras += [REPO/'embryo/reference_streaming.py',REPO/'tests/test_reference_streaming.py',
                   REPO/'tests/test_tiny_input_recovery.py',REPO/'docs/fresh_regulatory_tiny_input_recovery.md',
                   ROOT/'protocol.json',OLD/'interim-review.json',OLD/'oom-evidence.json']
        pins.update({str(f):R.sha(f) for f in extras})
        assert not (ROOT/'collected.json').exists() and not (ROOT/'review.json').exists()
        RECOVERY.mkdir();(RECOVERY/'interrupted-before-recovery').mkdir();(RECOVERY/'logs').mkdir()
        for name in ('status.json','launch.json'):
            shutil.copy2(ROOT/name,RECOVERY/('original-'+name))
            pins[str(RECOVERY/('original-'+name))]=R.sha(RECOVERY/('original-'+name))
        archived=[]
        for job in missing:
            folder=ROOT/job['key']
            if folder.exists():
                before={f.name:R.sha(f) for f in folder.iterdir() if f.is_file()}
                destination=RECOVERY/'interrupted-before-recovery'/job['key']
                folder.rename(destination)
                for name,digest in before.items():
                    assert R.sha(destination/name)==digest
                    pins[str(destination/name)]=digest
                archived.append(str(destination))
        protocol=dict(created_utc=R.now(),root=str(ROOT),recovery=str(RECOVERY),workers=2,
            scientific_protocol_sha256=R.sha(ROOT/'protocol.json'),jobs=missing,preserved=completed,
            archived_partials=archived,pinned_sha256=pins,source_protocol_pins=len(p['pinned_sha256']),
            numerical_or_scientific_settings_changed=False,fresh_process_per_case=True,
            source_design_retained=True,memory_limit_gib=24,per_process_virtual_limit_gib=12,
            validation_sha256=R.sha(HERE/'validation.json'),independent_histories=[1201],
            original_failed_attempt_retained=True,queued_original_audit=True,queued_next_science=False)
        R.verify(protocol);R.write(RECOVERY/'protocol.json',protocol)
        (RECOVERY/'sources').mkdir()
        for f in extras:
            shutil.copy2(f,RECOVERY/'sources'/f.name)
        R.write(ROOT/'status.json',dict(state='prepared_recovery',completed=4,total=10,
            recovery_completed=0,recovery_total=6,recovery_protocol_sha256=R.sha(RECOVERY/'protocol.json'),
            updated_utc=R.now()))
        print(dict(prepared=True,preserved=4,missing=6,archived_partials=len(archived)),flush=True)


def run_job(job):
    with (RECOVERY/'logs'/(job['key']+'.log')).open('xb') as log:
        subprocess.run([sys.executable,'-u',str(HERE/'worker.py'),str(ROOT),job['key']],
                       cwd=REPO,stdout=log,stderr=subprocess.STDOUT,check=True)
    result=R.read(ROOT/job['key']/'result.json')
    assert result['complete'] and result['job']==job
    for name,digest in result['files'].items():assert R.sha(ROOT/job['key']/name)==digest
    return result


def run():
    with (ROOT/'coordinator.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        p=R.read(ROOT/'protocol.json');rp=R.read(RECOVERY/'protocol.json')
        s=R.read(ROOT/'status.json');assert s['state']=='prepared_recovery'
        assert s['recovery_protocol_sha256']==R.sha(RECOVERY/'protocol.json')
        for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
            assert os.environ.get(key)=='1'
        R.verify(p);R.verify(rp)
        completed=[];failures=[];begin=time.monotonic()
        def status(state,**extra):
            R.write(ROOT/'status.json',dict(state=state,completed=4+len(completed),total=10,
                recovery_completed=len(completed),recovery_total=6,workers=2,
                failures=failures,seconds=time.monotonic()-begin,updated_utc=R.now(),
                recovery_protocol_sha256=R.sha(RECOVERY/'protocol.json'),**extra))
        status('running_recovery')
        try:
            jobs=sorted(rp['jobs'],key=lambda j:(j['rtol'],j['method']!='Radau',j['clock']))
            # Threads only supervise processes: each numerical case gets a fresh
            # interpreter, bounded address space, and one BLAS thread.
            with ThreadPoolExecutor(max_workers=2) as pool:
                futures={pool.submit(run_job,job):job for job in jobs}
                for future in as_completed(futures):
                    try:
                        result=future.result();completed.append(result)
                        print(dict(key=result['job']['key'],passed=result['passed'],seconds=result['seconds']),flush=True)
                    except Exception:
                        failures.append(dict(job=futures[future],error=traceback.format_exc()))
                    status('running_recovery')
            if failures:raise RuntimeError('Worker failure; see recovery logs')
            R.verify(p);R.verify(rp)
            records=p['reused']+rp['preserved']+[
                dict(job=r['job'],folder=str(ROOT/r['job']['key']),reused=False) for r in completed]
            R.write(ROOT/'collected.json',dict(records=records,protocol_sha256=R.sha(ROOT/'protocol.json')))
            status('saved_data_review')
            with (HERE/'review.log').open('xb') as log:
                subprocess.run([sys.executable,str(HERE/'review.py')],cwd=REPO,
                               stdout=log,stderr=subprocess.STDOUT,check=True)
            report=R.read(ROOT/'review.json');recovery_review=R.read(RECOVERY/'review.json')
            assert recovery_review['passed']
            status('complete_reviewed' if report['numerical_passed'] else 'failed_reviewed',
                passed=report['numerical_passed'],review_integrity_passed=report['review_integrity_passed'],
                review_sha256=R.sha(ROOT/'review.json'),recovery_review_sha256=R.sha(RECOVERY/'review.json'))
            print(dict(reviewed=True,numerical_passed=report['numerical_passed'],seconds=time.monotonic()-begin),flush=True)
        except Exception:
            status('failed_recovery',error=traceback.format_exc())
            raise


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=('prepare','run'))
    args=parser.parse_args();prepare() if args.action=='prepare' else run()
