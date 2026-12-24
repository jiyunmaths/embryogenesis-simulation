"""Bounded history-1201 mechanical controls; reuse the qualified live solver."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from copy import deepcopy
import fcntl
import importlib.util
from itertools import combinations
import os
from pathlib import Path
import subprocess
import sys
import time
import traceback

REPO = Path(__file__).resolve().parents[3]
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO))
spec = importlib.util.spec_from_file_location('mechanics_amount_reference',
    REPO/'archive/study-reviews/2026-10-30-fresh-regulatory-reference/run.py')
R = importlib.util.module_from_spec(spec); spec.loader.exec_module(R)
BASE = R.SOURCE
ROOT = BASE.with_name('fresh-regulatory-mechanics-controls')
TINY = BASE.with_name('fresh-regulatory-tiny-input')
BRANCHES = ('material', 'polarity', 'combined')


def initial_state(signature):
    """Only the declared mechanical contrasts may differ at the shared start."""
    result = deepcopy(signature)
    feedback = result['feedback_spec']
    for key in ('cg', 'ca', 'chi'):
        feedback.pop(key)
    return result


def jobs(original):
    planned = []
    for branch in BRANCHES:
        for old in original['jobs']:
            job = deepcopy(old)
            job.update(branch=branch, key=f'h1201_{branch}_{old["clock"]}')
            planned.append(job)
    return planned


def reference_jobs(paths):
    return [dict(key=f'{path["key"]}_{method}_{level}', source=path['key'],
        branch=path['branch'], clock=path['clock'], method=method, level=level,
        rtol=rtol, atol=rtol/100, max_step=.0046875)
        for path in paths for method in ('Radau', 'BDF')
        for level, rtol in (('reference', 1e-12), ('tighter', 1e-13))]


def prepare():
    if ROOT.exists():
        raise FileExistsError('Preserve previous attempts: '+str(ROOT))
    old = R.read(BASE/'protocol.json')
    status = R.read(TINY/'status.json')
    assert status['state'] == 'complete_reviewed'
    accepted = R.read(TINY/'review.json')
    assert status['review_sha256'] == R.sha(TINY/'review.json')
    assert accepted['review_integrity_passed'] and accepted['numerical_passed']
    recovery = R.read(TINY/'memory-recovery-20261030/review.json')
    assert recovery['passed'] and status['recovery_review_sha256'] == R.sha(TINY/'memory-recovery-20261030/review.json')
    pins = dict(old['pinned_sha256'])
    # Consume the independently audited completion, not the original failed
    # pilot's status. Verify every artifact of the accepted sensitivity audit.
    R.verify(accepted)
    pins.update(accepted['pinned_sha256'])
    preflight = R.read(HERE/'preflight.json')
    assert preflight['passed']
    for file, expected in preflight['source_hashes'].items():
        assert R.sha(file) == expected, file
    extra = list(HERE.glob('*.py')) + [HERE/'tests.log', HERE/'preflight.json',
        REPO/'tests/test_fresh_regulatory_mechanics.py',
        REPO/'docs/fresh_regulatory_mechanics_controls.md',
        REPO/'embryo/reference_streaming.py', TINY/'review.json', TINY/'status.json',
        TINY/'protocol.json', BASE/'protocol.json', BASE/'pairs/control.json',
        BASE.with_name('fresh-regulatory-reference-confirmation')/'review.json',
        TINY/'memory-recovery-20261030/review.json']
    for clock in ('fine', 'refined'):
        folder = BASE/f'h1201_control_{clock}'
        record = R.read(folder/'result.json')
        for name, expected in record['files'].items():
            assert R.sha(folder/name) == expected
            pins[str(folder/name)] = expected
        extra.append(folder/'result.json')
    pins.update({str(f): R.sha(f) for f in extra})
    config = deepcopy(old['config']); config['root'] = str(ROOT); config['workers'] = 2
    p = dict(created_utc=R.now(), config=config, jobs=jobs(old),
        references=reference_jobs(jobs(old)), independent_histories=[1201],
        scope='Three matched live mechanical controls in one fresh history; baseline reused',
        baseline=str(BASE), accepted_tiny_input=str(TINY),
        fail_closed=True, next_history_queued=False, pinned_sha256=pins,
        environment=dict(python=sys.version, numpy=R.np.__version__, scipy=R.scipy.__version__))
    R.verify(p)
    ROOT.mkdir(); (ROOT/'sources').mkdir()
    for f in extra:
        if f.parent == HERE or f.suffix == '.md':
            (ROOT/'sources'/f.name).write_bytes(f.read_bytes())
    R.write(ROOT/'protocol.json', p)
    for branch in BRANCHES:
        root = ROOT/branch; root.mkdir(); (root/'pairs').mkdir(); (root/'references').mkdir()
        local = dict(p, jobs=[j for j in p['jobs'] if j['branch'] == branch])
        R.write(root/'protocol.json', local)
        R.write(root/'references/protocol.json', dict(chemistry=config['chemistry'],
            limits=config['limits'], jobs=[j for j in p['references'] if j['branch'] == branch],
            parent_protocol_sha256=R.sha(ROOT/'protocol.json')))
    R.write(ROOT/'status.json', dict(state='prepared', completed_paths=0, total_paths=6,
        completed_references=0, total_references=24, protocol_sha256=R.sha(ROOT/'protocol.json'), updated_utc=R.now()))
    print(dict(root=str(ROOT), paths=6, references=24, pins=len(pins)), flush=True)


def gpu_worker(branch, key):
    import gc
    import torch
    from embryo.fresh_regulatory_pilot import live
    from embryo.fresh_regulatory_gpu import FreshRegulatoryGpu
    from embryo.fresh_regulatory_assays import initial_signature
    from embryo.model import Config
    torch.set_num_threads(1)
    root = ROOT/branch; p = R.read(root/'protocol.json')
    job = next(j for j in p['jobs'] if j['key'] == key)
    assert os.environ['CUDA_VISIBLE_DEVICES'] == p['config']['gpu_uuid']
    R.verify(p)
    # Fail before the trajectory if any unregistered starting state changed.
    sim = FreshRegulatoryGpu.fresh(Config(**job['mechanical_config']),
        p['config']['chemistry'], p['config']['branches'][branch])
    assert initial_state(initial_signature(sim)) == initial_state(
        R.read(BASE/f'h1201_control_{job["clock"]}'/'initial-signature.json'))
    del sim; gc.collect(); torch.cuda.empty_cache()
    result = live(root, p, job)
    assert initial_state(R.read(root/key/'initial-signature.json')) == initial_state(
        R.read(BASE/f'h1201_control_{job["clock"]}'/'initial-signature.json'))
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
            R.write(ROOT/'status.json', dict(state=state, completed_paths=len(done), total_paths=6,
                completed_references=len(references), total_references=24, reviewed_branches=reviewed,
                seconds=time.monotonic()-start, updated_utc=R.now(), **extra))
        def child(action, branch, key=None):
            command = [sys.executable, '-u', str(HERE/'run.py'), action, '--branch', branch]
            if key is not None: command += ['--key', key]
            env = dict(os.environ)
            if action == 'reference': env['CUDA_VISIBLE_DEVICES'] = ''
            subprocess.run(command, cwd=REPO, env=env, check=True)
        try:
            for branch in BRANCHES:
                for job in [j for j in p['jobs'] if j['branch'] == branch]:
                    status('gpu_running', branch=branch, job=job['key'],
                        progress_file=str(ROOT/branch/job['key']/'progress.json'))
                    child('gpu', branch, job['key']); done.append(job['key'])
                status('cpu_reference', branch=branch)
                tasks = [j for j in p['references'] if j['branch'] == branch]
                with ThreadPoolExecutor(2) as pool:
                    futures = {pool.submit(child, 'reference', branch, job['key']): job for job in tasks}
                    for future in as_completed(futures):
                        future.result(); references.append(futures[future]['key'])
                        status('cpu_reference', branch=branch)
                status('saved_data_review', branch=branch)
                child('review', branch); reviewed.append(branch)
                record = R.read(ROOT/branch/'review.json')
                if not record['aggregate_accepted']:
                    raise FloatingPointError('Registered aggregate/reference gate failed in '+branch)
            R.verify(p)
            status('complete_reviewed', passed=True, independent_histories=[1201], next_history_queued=False)
        except Exception:
            status('failed', passed=False, error=traceback.format_exc())
            raise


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
