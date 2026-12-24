"""Probe the real spawned worker initializer after a dependency-only failure."""
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
import hashlib
import json
from multiprocessing import get_context
from pathlib import Path
import resource
import sys

REPO = Path(__file__).resolve().parents[3]
ARCHIVE = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO))


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def worker_probe():
    import numpy as np
    import threadpoolctl
    from scipy.linalg import solve
    answer = solve(np.eye(3), np.ones(3))
    info = threadpoolctl.threadpool_info()
    cap, _ = resource.getrlimit(resource.RLIMIT_AS)
    return dict(answer=answer.tolist(), address_space_cap=cap,
        libraries=info, all_library_threads_one=all(row['num_threads'] == 1 for row in info),
        threadpoolctl_version=threadpoolctl.__version__, dependency_path=threadpoolctl.__file__,
        dependency_sha256=sha(threadpoolctl.__file__))


def main():
    from benchmarks.stage_response import identity_next as runner
    receipt = json.loads((REPO/runner.PRECHECK).read_text())
    for name, pin in receipt['scientific_source_hashes'].items():
        if sha(REPO/name) != pin:
            raise ValueError('Scientific source changed after qualification: '+name)
    failed = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/identity-next-v1')
    if list((failed/'cases').glob('*.npz')) or list((failed/'case_receipts').glob('*.json')):
        raise ValueError('The dependency-only failed launch unexpectedly produced a scientific path')
    with ProcessPoolExecutor(max_workers=1, mp_context=get_context('spawn'),
            initializer=runner.worker_init, initargs=(8,)) as pool:
        result = pool.submit(worker_probe).result()
    if (result['address_space_cap'] != 8*1024**3 or not result['all_library_threads_one']
            or result['answer'] != [1., 1., 1.] or result['threadpoolctl_version'] != '3.6.0'):
        raise ValueError('Real spawned worker resource/dependency probe failed')
    result.update(passed=True, utc=datetime.now(timezone.utc).isoformat(),
        source_precheck_sha256=sha(REPO/runner.PRECHECK), scientific_source_unchanged=True,
        failed_launch_root=str(failed), failed_launch_result_sha256=sha(failed/'result.json'),
        failed_launch_failure_sha256=sha(failed/'failure.json'), scientific_paths_in_failed_launch=0,
        runtime_only_change='threadpoolctl==3.6.0 installed into /tmp/embryogenesis-identity-next-runtime; supplied via PYTHONPATH. Scientific code/configuration unchanged.',
        new_scientific_integrations=0)
    with (ARCHIVE/'runtime_preflight.json').open('x') as stream:
        json.dump(result, stream, indent=2, allow_nan=False); stream.write('\n')
    print(json.dumps(result))


if __name__ == '__main__':
    main()
