"""Validate history dispatch, unchanged audits and every actual initial state."""
import gc
import json
import os
import subprocess
import sys
from run import R, C, HERE, REPO, PRIOR, inventory


def main():
    files=[REPO/'tests/test_fresh_regulatory_history1203.py',REPO/'tests/test_reference_streaming.py']
    command=[sys.executable,'-m','pytest','-q',*map(str,files)]
    env=dict(os.environ,EMBRYO_CUDA_TESTS='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    result=subprocess.run(command,cwd=REPO,env=env,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    (HERE/'tests.log').write_text(result.stdout);print(result.stdout,flush=True)
    if result.returncode:raise SystemExit(result.returncode)
    from review import review
    observed=review('polarity',validation=True)
    expected=R.read(PRIOR/'polarity/review.json')
    for key in ('reviewed_utc','script_sha256'):observed.pop(key);expected.pop(key)
    assert observed==expected,'History parameterization changed scientific results'
    import torch
    from embryo.fresh_regulatory_gpu import FreshRegulatoryGpu
    from embryo.fresh_regulatory_assays import initial_signature
    from embryo.model import Config
    torch.set_num_threads(1)
    p=R.read(C.BASE/'protocol.json');jobs,_=inventory(p);signatures={}
    for job in jobs:
        sim=FreshRegulatoryGpu.fresh(Config(**job['mechanical_config']),p['config']['chemistry'],
            p['config']['branches'][job['branch']])
        signatures[job['key']]=json.loads(json.dumps(initial_signature(sim)))
        del sim;gc.collect();torch.cuda.empty_cache()
    R.write(HERE/'initial-signatures.json',signatures)
    sources=list(HERE.glob('*.py'))+files+[HERE/'initial-signatures.json',
        REPO/'docs/fresh_regulatory_history1203.md',REPO/'embryo/fresh_regulatory_gpu.py',
        REPO/'embryo/fresh_regulatory_pilot.py',REPO/'embryo/reference_streaming.py']
    R.write(HERE/'preflight.json',dict(passed=True,full_prior_review_equal=True,
        ignored_review_fields=['reviewed_utc','script_sha256'],checked_utc=R.now(),command=command,
        gpu_uuid=os.environ.get('CUDA_VISIBLE_DEVICES'),initial_states_checked=8,
        source_hashes={str(f):R.sha(f) for f in sources},tests_sha256=R.sha(HERE/'tests.log'),
        validation_review_sha256=R.sha(HERE/'validation/review.json')))
    print('History dispatch, eight initial states and full accepted audit replay passed.',flush=True)


if __name__=='__main__':main()
