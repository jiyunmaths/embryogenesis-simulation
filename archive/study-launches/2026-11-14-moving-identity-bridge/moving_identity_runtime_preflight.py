"""Runtime-only spawned initializer proof; no scientific integration."""
from concurrent.futures import ProcessPoolExecutor
import hashlib,json,os,resource,sys,time
from multiprocessing import get_context
from pathlib import Path
sys.path.insert(0,'/home/sji/Documents/Programming/Python/embryogenesis-simulation')
import numpy as np
from benchmarks.stage_response.moving_identity_bridge import worker_init
BARRIER=None

def initialize(runtime,barrier):
    global BARRIER
    worker_init(runtime)
    BARRIER=barrier

def probe(i):
    import threadpoolctl
    BARRIER.wait(timeout=60)
    assert np.linalg.solve(np.eye(2),np.ones(2)).sum()==2
    return dict(index=i,pid=os.getpid(),version=threadpoolctl.__version__,module=threadpoolctl.__file__,
                limits=resource.getrlimit(resource.RLIMIT_AS),pools=threadpoolctl.threadpool_info(),
                peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024)

if __name__=='__main__':
    start=time.perf_counter();cfg=json.loads(Path('docs/moving_identity_bridge_protocol.json').read_text())
    ctx=get_context('spawn');barrier=ctx.Barrier(8)
    with ProcessPoolExecutor(max_workers=8,mp_context=ctx,initializer=initialize,initargs=(cfg['runtime_dependency'],barrier)) as pool:
        rows=list(pool.map(probe,range(8)))
    checks=dict(unique_workers=len({r['pid'] for r in rows})==8,
        all_blas_single_thread=all(all(p['num_threads']==1 for p in r['pools']) for r in rows),
        eight_gib_address_cap=all(r['limits'][0]==8*1024**3 for r in rows),
        pinned_module=all(Path(r['module']).resolve()==(Path(cfg['runtime_dependency']['directory'])/'threadpoolctl.py').resolve() for r in rows),
        pinned_version=all(r['version']=='3.6.0' for r in rows))
    result=dict(passed=all(checks.values()),checks=checks,rows=rows,seconds=time.perf_counter()-start,
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),scientific_integrations=0)
    Path('/tmp/moving_identity_runtime_preflight.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(dict(passed=result['passed'],checks=checks,seconds=result['seconds'],workers=len(rows))))
    if not result['passed']:raise SystemExit(1)
