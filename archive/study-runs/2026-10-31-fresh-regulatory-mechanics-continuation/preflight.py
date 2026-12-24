"""Test the output recovery and replay the accepted material audit exactly."""
import os
import subprocess
import sys
from run import R, HERE, REPO, MATERIAL
from review import review


def main():
    files = [REPO/'tests/test_fresh_regulatory_mechanics_continuation.py',
             REPO/'tests/test_reference_streaming.py']
    command = [sys.executable, '-m', 'pytest', '-q', *map(str, files)]
    env = dict(os.environ, EMBRYO_CUDA_TESTS='1', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
    result = subprocess.run(command, cwd=REPO, env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    (HERE/'tests.log').write_text(result.stdout); print(result.stdout, flush=True)
    if result.returncode: raise SystemExit(result.returncode)
    actual = review('material', validation=True)
    expected = R.read(MATERIAL/'review.json')
    actual.pop('reviewed_utc'); expected.pop('reviewed_utc')
    assert actual == expected, 'Output recovery changed the accepted scientific audit'
    sources = list(HERE.glob('*.py')) + files + [
        REPO/'docs/fresh_regulatory_mechanics_continuation.md',
        REPO/'embryo/reference_streaming.py', REPO/'embryo/fresh_regulatory_gpu.py',
        REPO/'embryo/fresh_regulatory_pilot.py']
    R.write(HERE/'preflight.json', dict(passed=True, full_material_review_equal=True,
        ignored_review_fields=['reviewed_utc'], checked_utc=R.now(), command=command,
        gpu_uuid=os.environ.get('CUDA_VISIBLE_DEVICES'),
        source_hashes={str(f): R.sha(f) for f in sources}, tests_sha256=R.sha(HERE/'tests.log'),
        validation_review_sha256=R.sha(HERE/'validation/review.json'),
        accepted_review_sha256=R.sha(MATERIAL/'review.json')))
    print('All audit fields exactly reproduced except the report timestamp.', flush=True)


if __name__ == '__main__': main()
