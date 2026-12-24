"""Memory-bounded independent chemical references on each new live geometry."""
import resource
import time
from run import R, ROOT, HERE, REPO
from embryo.reference_streaming import reference_adapter


def solve(branch, key):
    resource.setrlimit(resource.RLIMIT_AS, (12*1024**3, 12*1024**3))
    root = ROOT/branch; p = R.read(root/'references/protocol.json')
    job = next(j for j in p['jobs'] if j['key'] == key)
    history = R.read(root/job['source']/'history.json')
    ligand = float(R.np.array(history[0]['paths']['2']['amounts'])[0, 2].sum())
    reports = []; begin = time.monotonic()
    folder = root/'references'/key
    def progress(epoch, t, audit):
        R.write(folder/'stream-progress.json', dict(epoch=epoch+1, epochs=32, time=t,
            seconds=time.monotonic()-begin, updated_utc=R.now(), **audit))
    original = R.SOURCE, R.DEST, R.integrate
    R.SOURCE, R.DEST = root, root/'references'
    R.integrate = reference_adapter(R, ligand, reports, progress)
    try:
        result = R.solve(job)
    finally:
        R.SOURCE, R.DEST, R.integrate = original
    assert len(reports) == 32
    audit = dict(epochs=reports, internal_states_checked=sum(x['internal_states_checked'] for x in reports),
        max_internal_budget=max(x['max_budget'] for x in reports),
        minimum_internal_amount=min(x['minimum_amount'] for x in reports),
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        sources={str(f): R.sha(f) for f in (HERE/'worker.py', REPO/'embryo/reference_streaming.py')})
    assert audit['max_internal_budget'] <= result['errors']['budget']+1e-18
    R.write(folder/'stream-audit.json', audit)
    result['files']['stream-audit.json'] = R.sha(folder/'stream-audit.json')
    R.write(folder/'result.json', result)
    if not result['passed']: raise FloatingPointError('Independent amount reference failed: '+key)
    print(dict(reference=key, seconds=result['seconds'], passed=True), flush=True)
    return result
