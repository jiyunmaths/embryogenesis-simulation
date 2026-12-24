"""The next reserved history, with unchanged live solver and branchwise gates."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from copy import deepcopy
import fcntl
import importlib.util
import json
import os
from pathlib import Path
import sys
import subprocess
import time
import traceback

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))
OLD = HERE.with_name('2026-10-30-fresh-regulatory-mechanics')
spec = importlib.util.spec_from_file_location('qualified_mechanics_runner', OLD/'run.py')
C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)
R = C.R
HISTORY = 1202
PRIOR = C.BASE.with_name('fresh-regulatory-mechanics-continuation')
ROOT = C.BASE.with_name('fresh-regulatory-h1202')
BASE = ROOT/'control'
BRANCHES = ('control', 'material', 'polarity', 'combined')


def initial_state(signature):
    return json.loads(json.dumps(C.initial_state(signature)))


def inventory(original, history=HISTORY):
    if history != HISTORY:
        raise ValueError('This bounded stage authorizes history 1202 only')
    assert len(original['jobs']) == 2
    jobs = []
    for branch in BRANCHES:
        for source in original['jobs']:
            assert source['history'] == 1201 and source['branch'] == 'control'
            job = deepcopy(source)
            job.update(history=history, branch=branch, key=f'h{history}_{branch}_{source["clock"]}')
            job['mechanical_config']['seed'] = history
            jobs.append(job)
    assert len({j['key'] for j in jobs}) == 8
    return jobs, C.reference_jobs(jobs)


def prepare():
    if ROOT.exists(): raise FileExistsError('Preserve existing attempt: '+str(ROOT))
    accepted = R.read(PRIOR/'assessment.json')
    assert accepted['complete'] and accepted['aggregate_accepted']
    assert accepted['independent_histories'] == [1201]
    assert R.read(PRIOR/'status.json')['state'] == 'complete_reviewed'
    assert R.sha(PRIOR/'protocol.json') == accepted['protocol_sha256']
    parent = R.read(PRIOR/'protocol.json'); R.verify(parent)
    pins = dict(parent['pinned_sha256'])
    for item in accepted['branches'].values():
        file = Path(item['file']); assert R.sha(file) == item['sha256']
        audit = R.read(file); assert audit['aggregate_accepted']
        R.verify(audit); pins.update(audit['pinned_sha256'])
        pins[str(file)] = item['sha256']
    preflight = R.read(HERE/'preflight.json')
    assert preflight['passed'] and preflight['full_prior_review_equal']
    R.verify(dict(pinned_sha256=preflight['source_hashes']))
    original = R.read(C.BASE/'protocol.json'); jobs, references = inventory(original)
    config = deepcopy(parent['config'])
    config.update(root=str(ROOT), pilot_history=HISTORY, workers=2)
    extras = [PRIOR/n for n in ('assessment.json', 'status.json', 'protocol.json')]
    extras += list(HERE.glob('*.py')) + [HERE/n for n in
        ('preflight.json', 'tests.log', 'initial-signatures.json', 'validation/review.json', 'validation/clock.json')]
    extras += [REPO/'docs/fresh_regulatory_history1202.md', REPO/'tests/test_fresh_regulatory_history1202.py']
    pins.update(preflight['source_hashes'])
    pins.update({str(f): R.sha(f) for f in extras})
    p = dict(created_utc=R.now(), config=config, jobs=jobs, references=references,
        independent_histories=[HISTORY], baseline=str(BASE), previous_assessment=str(PRIOR/'assessment.json'),
        scope='One reserved fresh history; four branches, two clocks, no inherited geometry',
        fail_closed=True, next_history_queued=False, pinned_sha256=pins,
        model_or_gates_changed=False, environment=dict(python=sys.version,
            numpy=R.np.__version__, scipy=R.scipy.__version__))
    R.verify(p); ROOT.mkdir(); (ROOT/'sources').mkdir()
    for file in list(HERE.glob('*.py'))+[REPO/'docs/fresh_regulatory_history1202.md']:
        (ROOT/'sources'/file.name).write_bytes(file.read_bytes())
    R.write(ROOT/'protocol.json', p)
    for branch in BRANCHES:
        root = ROOT/branch; root.mkdir(); (root/'pairs').mkdir(); (root/'references').mkdir()
        R.write(root/'protocol.json', dict(p, jobs=[j for j in jobs if j['branch'] == branch]))
        R.write(root/'references/protocol.json', dict(chemistry=config['chemistry'], limits=config['limits'],
            jobs=[j for j in references if j['branch'] == branch], parent_protocol_sha256=R.sha(ROOT/'protocol.json')))
    R.write(ROOT/'status.json', dict(state='prepared', completed_paths=0, total_paths=8,
        completed_references=0, total_references=32, reviewed_branches=[],
        protocol_sha256=R.sha(ROOT/'protocol.json'), updated_utc=R.now()))
    print(dict(prepared=str(ROOT), paths=8, references=32, pins=len(pins)), flush=True)


def gpu_worker(branch, key):
    import gc
    import torch
    from embryo.fresh_regulatory_pilot import live
    from embryo.fresh_regulatory_gpu import FreshRegulatoryGpu
    from embryo.fresh_regulatory_assays import initial_signature
    from embryo.model import Config
    torch.set_num_threads(1)
    root = ROOT/branch; p = R.read(root/'protocol.json'); R.verify(p)
    job = next(j for j in p['jobs'] if j['key'] == key)
    assert job['history'] == job['mechanical_config']['seed'] == HISTORY
    assert os.environ['CUDA_VISIBLE_DEVICES'] == p['config']['gpu_uuid']
    expected = R.read(HERE/'initial-signatures.json')[key]
    sim = FreshRegulatoryGpu.fresh(Config(**job['mechanical_config']),
        p['config']['chemistry'], p['config']['branches'][branch])
    assert json.loads(json.dumps(initial_signature(sim))) == expected
    if branch != 'control':
        assert R.read(BASE/'review.json')['aggregate_accepted']
        assert initial_state(expected) == initial_state(
            R.read(BASE/f'h{HISTORY}_control_{job["clock"]}'/'initial-signature.json'))
    del sim; gc.collect(); torch.cuda.empty_cache()
    result = live(root, p, job)
    assert R.read(root/key/'initial-signature.json') == expected
    return result


def run():
    with (ROOT/'coordinator.lock').open('w') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        p = R.read(ROOT/'protocol.json'); before = R.read(ROOT/'status.json')
        assert before['state'] == 'prepared' and before['protocol_sha256'] == R.sha(ROOT/'protocol.json')
        R.verify(p)
        for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
            assert os.environ.get(name) == '1'
        start = time.monotonic(); done = []; references = []; reviewed = []
        def status(state, **extra):
            R.write(ROOT/'status.json', dict(state=state, completed_paths=len(done), total_paths=8,
                completed_references=len(references), total_references=32, reviewed_branches=list(reviewed),
                independent_histories=[HISTORY], seconds=time.monotonic()-start, updated_utc=R.now(), **extra))
        def child(action, branch, key=None):
            command = [sys.executable, '-u', str(HERE/'run.py'), action, '--branch', branch]
            if key is not None: command += ['--key', key]
            env = dict(os.environ)
            if action != 'gpu': env['CUDA_VISIBLE_DEVICES'] = ''
            subprocess.run(command, cwd=REPO, env=env, check=True)
        try:
            for branch in BRANCHES:
                for job in [j for j in p['jobs'] if j['branch'] == branch]:
                    status('gpu_running', branch=branch, job=job['key'],
                        progress_file=str(ROOT/branch/job['key']/'progress.json'))
                    child('gpu', branch, job['key']); done.append(job['key'])
                status('cpu_reference', branch=branch)
                with ThreadPoolExecutor(2) as pool:
                    futures = {pool.submit(child, 'reference', branch, j['key']): j
                               for j in p['references'] if j['branch'] == branch}
                    for future in as_completed(futures):
                        future.result(); references.append(futures[future]['key'])
                        status('cpu_reference', branch=branch)
                status('saved_data_review', branch=branch); child('review', branch)
                if not R.read(ROOT/branch/'review.json')['aggregate_accepted']:
                    raise FloatingPointError('Registered aggregate/reference gate failed: '+branch)
                reviewed.append(branch)
            R.verify(p)
            reports = {b: ROOT/b/'review.json' for b in BRANCHES}
            R.write(ROOT/'assessment.json', dict(complete=True, aggregate_accepted=True,
                independent_histories=[HISTORY], completed_gpu_paths=8, completed_cpu_references=32,
                branches={b: dict(file=str(f), sha256=R.sha(f)) for b, f in reports.items()},
                protocol_sha256=R.sha(ROOT/'protocol.json'), next_history_queued=False, completed_utc=R.now()))
            status('complete_reviewed', passed=True, next_history_queued=False)
        except Exception:
            status('failed', passed=False, error=traceback.format_exc()); raise


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('action', choices=('prepare', 'run', 'gpu', 'reference', 'review'))
    parser.add_argument('--branch', choices=BRANCHES); parser.add_argument('--key')
    args = parser.parse_args()
    if args.action == 'prepare': prepare()
    elif args.action == 'run': run()
    elif args.action == 'gpu': gpu_worker(args.branch, args.key)
    elif args.action == 'reference':
        from worker import solve
        solve(args.branch, args.key)
    else:
        from review import review
        review(args.branch)
