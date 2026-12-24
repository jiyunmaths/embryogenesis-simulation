"""Recover the initial JSON-bool export failure, without reintegrating fields.

Original histories, field archives, empty temporary reports, failed coordinator
status and source pins are preserved. Worker metrics are rebuilt from saved
observations; the original full saved-field audit then runs without new gates.
"""
import argparse
import fcntl
import importlib.util
import json
from pathlib import Path
import time
import numpy as np

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('surface_contact_pinned_workflow',HERE/'run.py')
w=importlib.util.module_from_spec(spec); spec.loader.exec_module(w)


def native(value):
    if isinstance(value,np.generic): return native(value.item())
    if isinstance(value,np.ndarray): return native(value.tolist())
    if isinstance(value,dict): return {k:native(v) for k,v in value.items()}
    if isinstance(value,(list,tuple)): return [native(v) for v in value]
    return value


def save(path,value):
    with Path(path).open('x') as stream:
        stream.write(json.dumps(native(value),indent=2,allow_nan=False)+'\n')


def recover(root):
    root=Path(root); started=time.monotonic()
    with (root/'coordinator.lock').open('r') as lock:
        fcntl.flock(lock,fcntl.LOCK_SH|fcntl.LOCK_NB)
        p=w.read(root/'protocol.json'); w.verify(p)
        original_status=w.read(root/'status.json')
        failure=w.read(root/'failure.json')
        if original_status['state']!='failed' or 'TypeError: Object of type bool' not in failure['traceback']:
            raise ValueError('Only the completed bool-export failure is recoverable here')
        if not w.read(root/'planar.json')['passed']: raise ValueError('Planar gate failed')
        tests=w.read(HERE/'recovery-tests.json')
        if not tests['passed']: raise ValueError('Recovery tests must pass')
        for name,digest in tests['source_sha256'].items():
            if w.sha(name)!=digest: raise ValueError('Recovery source changed after tests')
        destination=root/'report-recovery'
        if destination.exists(): raise FileExistsError('Recovery already exists')
        cases={}; original_artifacts={}
        for name in ('protocol.json','status.json','failure.json','planar.json','coordinator.log'):
            original_artifacts[str(root/name)]=w.sha(root/name)
        for job in p['jobs']:
            out=root/'cases'/job['key']; history=w.read(out/'history.json')
            progress=w.read(out/'progress.json'); temporary=out/'result.json.tmp'
            if (out/'result.json').exists() or not temporary.exists() or temporary.stat().st_size!=0:
                raise ValueError('Unexpected worker export state')
            if progress['time']!=p['config']['end']:
                raise ValueError('An integration is unfinished')
            for name in ('history.json','late_fields.npz','progress.json','result.json.tmp'):
                original_artifacts[str(out/name)]=w.sha(out/name)
            gates=w.path_checks(history,p['config']['limits'])
            cases[str(out/'result.json')]=native(dict(key=job['key'],complete=True,
                numerical_passed=all(gates.values()),checks=gates,
                physical=w.physical(history,p['config']),job=job,
                integration_observed_seconds=progress['seconds'],
                artifacts={name:w.sha(out/name) for name in ('history.json','late_fields.npz')},
                source='Reconstructed report; original bool serialization failed'))
        original_read=w.read
        def redirect(path):
            return cases[str(path)] if str(path) in cases else original_read(path)
        w.read=redirect
        try:
            review=w.assess(root)
        finally:
            w.read=original_read
        # Check no original file changed while the audit ran.
        for name,digest in original_artifacts.items():
            if w.sha(name)!=digest: raise ValueError('Original output changed during recovery')
        w.verify(p)
        provenance=dict(schema='surface-contact-json-recovery-v1',updated_utc=w.now(),
            simulations_rerun=False,thresholds_changed=False,
            original_artifacts_sha256=original_artifacts,
            source_sha256=tests['source_sha256'],tests_sha256=w.sha(HERE/'recovery-tests.json'),
            seconds=time.monotonic()-started)
        destination.mkdir()
        for job in p['jobs']:
            save(destination/(job['key']+'.json'),cases[str(root/'cases'/job['key']/'result.json')])
        save(destination/'review.json',review)
        save(destination/'provenance.json',provenance)
        (destination/'original-status.json').write_bytes((root/'status.json').read_bytes())
        (destination/'original-failure.json').write_bytes((root/'failure.json').read_bytes())
        # The failed originals remain available; status names the recovered audit.
        w.write(root/'status.json',dict(state='complete',completed=[j['key'] for j in p['jobs']],total=24,
            numerical_passed=review['numerical_passed'],physical=review['physical'],
            review='report-recovery/review.json',original_export_failed=True,
            original_status='report-recovery/original-status.json',updated_utc=w.now()))
        return native(dict(numerical_passed=review['numerical_passed'],physical=review['physical'],
            reviewed_paths=len(review['paths']),seconds=time.monotonic()-started))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=Path(w.read(w.CONFIG)['root']))
    args=parser.parse_args()
    print(json.dumps(recover(args.root),indent=2))
