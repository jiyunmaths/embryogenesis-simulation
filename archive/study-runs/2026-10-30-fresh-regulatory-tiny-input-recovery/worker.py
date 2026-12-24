"""Execution-only adapter around the pinned tiny-input scientific worker."""
import argparse
import importlib.util
from pathlib import Path
import resource
import sys
import time

REPO = Path(__file__).resolve().parents[3]
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(REPO))
from embryo.reference_streaming import reference_adapter

OLD = HERE.with_name('2026-10-30-fresh-regulatory-tiny-input')
spec = importlib.util.spec_from_file_location('pinned_tiny_input',OLD/'run.py')
T = importlib.util.module_from_spec(spec)
spec.loader.exec_module(T)
R,np = T.R,T.np


def solve(job,destination):
    T.ROOT = Path(destination)
    history = R.read(R.SOURCE/job['source']/'history.json')
    initial_ligand = float(np.array(history[0]['paths']['2']['amounts'])[0,2].sum())
    reports = []
    begin = time.monotonic()
    def progress(epoch,t,audit):
        R.write(T.ROOT/job['key']/'stream-progress.json',dict(
            epoch=epoch+1,epochs=32,time=t,seconds=time.monotonic()-begin,
            peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            updated_utc=R.now(),**audit))
    original = R.integrate
    R.integrate = reference_adapter(R,initial_ligand,reports,progress)
    try:
        result = T.solve(job)
    finally:
        R.integrate = original
    assert len(reports)==32
    folder = T.ROOT/job['key']
    audit = dict(epochs=reports,internal_states_checked=sum(x['internal_states_checked'] for x in reports),
        max_internal_budget=max(x['max_budget'] for x in reports),
        minimum_internal_amount=min(x['minimum_amount'] for x in reports),
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        seconds=time.monotonic()-begin,completed_utc=R.now(),
        sources={str(f):R.sha(f) for f in (Path(__file__),REPO/'embryo/reference_streaming.py',OLD/'run.py')})
    assert audit['max_internal_budget'] <= result['errors']['budget']+1e-18
    R.write(folder/'stream-audit.json',audit)
    result['files']['stream-audit.json'] = R.sha(folder/'stream-audit.json')
    result['execution_adapter'] = dict(memory_bounded=True,internal_audit='stream-audit.json',
                                     adapter_sha256=R.sha(__file__))
    R.write(folder/'result.json',result)
    print(dict(key=job['key'],passed=result['passed'],seconds=result['seconds'],
               peak_rss_kib=audit['peak_rss_kib'],internal_states=audit['internal_states_checked']),flush=True)
    return result


if __name__ == '__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('root',type=Path)
    parser.add_argument('key')
    args=parser.parse_args()
    # Per-process fail-safe as well as the launch service's aggregate RAM limit.
    # There is no equation/precision fallback when a memory limit is reached.
    resource.setrlimit(resource.RLIMIT_AS,(12*1024**3,12*1024**3))
    job=next(j for j in T.design() if j['key']==args.key)
    solve(job,args.root)
