"""Run focused CPU/GPU checks before pinning and launching new science."""
import os
import subprocess
import sys
from run import R, HERE, REPO

files = [REPO/'tests/test_fresh_regulatory_mechanics_restart.py',
         REPO/'tests/test_reference_streaming.py', REPO/'tests/test_fresh_regulatory.py']
command = [sys.executable, '-m', 'pytest', '-q', str(files[0]), str(files[1]), str(files[2]),
           '-k', 'not clock_matching_and_native_reference_workflow']
env = dict(os.environ, EMBRYO_CUDA_TESTS='1', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
result = subprocess.run(command, cwd=REPO, env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
(HERE/'tests.log').write_text(result.stdout)
sources = list(HERE.glob('*.py')) + files + [REPO/'embryo/reference_streaming.py',
    REPO/'embryo/fresh_regulatory_gpu.py', REPO/'embryo/fresh_regulatory_pilot.py',
    REPO/'docs/fresh_regulatory_mechanics_controls.md', REPO/'docs/fresh_regulatory_mechanics_controls_restart.md']
R.write(HERE/'preflight.json', dict(passed=result.returncode == 0, checked_utc=R.now(),
    command=command, gpu_uuid=env.get('CUDA_VISIBLE_DEVICES'),
    excluded_test='Old dense reference worker intentionally excluded; streaming reference tests replace it.',
    source_hashes={str(f): R.sha(f) for f in sources}, output_sha256=R.sha(HERE/'tests.log')))
print(result.stdout, flush=True)
raise SystemExit(result.returncode)
