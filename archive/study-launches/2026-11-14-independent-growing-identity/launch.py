"""Launch the fixed independent cohort only after its exact passing preflight."""
import json
import os
import resource
import subprocess
import sys
from common import ARCHIVE, REPO, ROOT, V1_ROOT, PROTOCOL, read, sha, load_v1, registration_paths


def main():
    load_v1('launch.py')  # Require exact manifested first-cohort launch machinery.
    cfg = read(REPO/PROTOCOL); paths = registration_paths(cfg); preflight = read(ARCHIVE/'preflight.json')
    if not preflight['passed'] or preflight.get('allowed_differences_only') is not True:
        raise ValueError('Passing exact independent-cohort preflight required')
    if preflight['parent_registration_sha256'] != sha(V1_ROOT/'registration.json'):
        raise ValueError('Replication reference changed after preflight')
    if preflight['parent_manifest_sha256'] != sha(V1_ROOT/'manifest.json'):
        raise ValueError('Replication parent manifest changed after preflight')
    if preflight['precheck_sha256'] != sha(REPO/paths['precheck']): raise ValueError('Precheck changed after preflight')
    for name, pin in preflight['sources'].items():
        if sha(REPO/name) != pin: raise ValueError('Scientific source changed after preflight: '+name)
    if ROOT.exists(): raise FileExistsError(ROOT)
    env = dict(os.environ, PYTHONPATH=str(REPO), OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
    resource.setrlimit(resource.RLIMIT_AS, (8*1024**3, 8*1024**3))
    with (ARCHIVE/'run.log').open('x') as log:
        result = subprocess.run([sys.executable,'-m','benchmarks.stage_response.growing_identity_challenge',
            '--protocol',str(REPO/paths['protocol']),'--output',str(ROOT)], cwd=REPO, env=env, stdout=log, stderr=subprocess.STDOUT)
    print(json.dumps(dict(returncode=result.returncode, output=str(ROOT))))
    if result.returncode: raise SystemExit(result.returncode)


if __name__ == '__main__': main()
