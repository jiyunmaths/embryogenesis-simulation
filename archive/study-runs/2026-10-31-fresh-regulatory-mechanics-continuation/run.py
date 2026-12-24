"""Resume only the unrun polarity and combined branches of history 1201."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from copy import deepcopy
import fcntl
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import traceback

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
OLD = HERE.with_name('2026-10-30-fresh-regulatory-mechanics')
sys.path.insert(0, str(REPO))
spec = importlib.util.spec_from_file_location('unchanged_mechanics_stage', OLD/'run.py')
C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)
R, BASE = C.R, C.BASE
SOURCE = BASE.with_name('fresh-regulatory-mechanics-controls-restart')
ROOT = BASE.with_name('fresh-regulatory-mechanics-continuation')
MATERIAL = REPO/'archive/study-reviews/2026-10-31-fresh-regulatory-material'
BRANCHES = ('polarity', 'combined')
original_signature = C.initial_state


def initial_state(signature):
    return json.loads(json.dumps(original_signature(signature)))


C.ROOT, C.HERE, C.initial_state = ROOT, HERE, initial_state
gpu_worker = C.gpu_worker


def inventory(parent):
    jobs = [deepcopy(j) for j in parent['jobs'] if j['branch'] in BRANCHES]
    references = [deepcopy(j) for j in parent['references'] if j['branch'] in BRANCHES]
    assert len(jobs) == 4 and len(references) == 16
    assert {(j['branch'], j['clock'], j['history']) for j in jobs} == {
        (branch, clock, 1201) for branch in BRANCHES for clock in ('fine', 'refined')}
    assert len({j['key'] for j in jobs}) == 4 and len({j['key'] for j in references}) == 16
    for job in jobs:
        refs = [r for r in references if r['source'] == job['key']]
        assert len(refs) == 4
        assert {(r['method'], r['rtol'], r['atol'], r['max_step']) for r in refs} == {
            (method, tol, tol/100, .0046875) for method in ('Radau', 'BDF') for tol in (1e-12, 1e-13)}
    return jobs, references


def prepare():
    if ROOT.exists(): raise FileExistsError('Preserve earlier attempts: '+str(ROOT))
    parent = R.read(SOURCE/'protocol.json'); status = R.read(SOURCE/'status.json')
    accepted = R.read(MATERIAL/'review.json'); execution = R.read(MATERIAL/'execution-record.json')
    assert status['state'] == 'failed' and status['completed_paths'] == 2 and status['completed_references'] == 8
    assert accepted['aggregate_accepted'] and execution['aggregate_accepted']
    assert accepted['independent_histories'] == [1201] and accepted['branch'] == 'material'
    assert accepted['protocol_sha256'] == R.sha(SOURCE/'protocol.json')
    assert execution['original_status_preserved']
    for path, expected in execution['original_files_unchanged'].items():
        assert R.sha(path) == expected
    for row in execution['redirected_outputs']:
        assert R.sha(row['review_destination']) == row['sha256']
    preflight = R.read(HERE/'preflight.json')
    assert preflight['passed'] and preflight['full_material_review_equal']
    pins = dict(parent['pinned_sha256']); pins.update(accepted['pinned_sha256'])
    pins.update(preflight['source_hashes'])
    extras = [SOURCE/name for name in ('protocol.json', 'status.json', 'launch.json')]
    extras += [MATERIAL/name for name in ('review.py', 'review.json', 'clock.json', 'execution-record.json')]
    extras += [HERE/name for name in ('preflight.json', 'tests.log', 'validation/review.json',
                                     'validation/clock.json', 'validation/review-execution.json')]
    extras += [REPO/'docs/fresh_regulatory_material_assessment.md']
    pins.update({str(f): R.sha(f) for f in extras})
    jobs, references = inventory(parent)
    for job in jobs:
        assert not (SOURCE/job['branch']/job['key']).exists()
    config = deepcopy(parent['config']); config['root'] = str(ROOT)
    p = dict(created_utc=R.now(), config=config, jobs=jobs, references=references,
        scope='Remaining two mechanical controls in history 1201; accepted material and baseline reused',
        independent_histories=[1201], baseline=str(BASE), parent=str(SOURCE),
        reused_material_review=str(MATERIAL/'review.json'), reused_material_root=str(SOURCE/'material'),
        reused_gpu_paths=2, reused_cpu_references=8, original_total_gpu_paths=6, original_total_cpu_references=24,
        fail_closed=True, next_history_queued=False, pinned_sha256=pins,
        output_only_recovery=True, model_or_gates_changed=False,
        environment=dict(python=sys.version, numpy=R.np.__version__, scipy=R.scipy.__version__))
    R.verify(p); ROOT.mkdir(); (ROOT/'sources').mkdir()
    for file in list(HERE.glob('*.py'))+[REPO/'docs/fresh_regulatory_mechanics_continuation.md']:
        (ROOT/'sources'/file.name).write_bytes(file.read_bytes())
    R.write(ROOT/'protocol.json', p)
    for branch in BRANCHES:
        root = ROOT/branch; root.mkdir(); (root/'pairs').mkdir(); (root/'references').mkdir()
        R.write(root/'protocol.json', dict(p, jobs=[j for j in jobs if j['branch'] == branch]))
        R.write(root/'references/protocol.json', dict(chemistry=config['chemistry'], limits=config['limits'],
            jobs=[j for j in references if j['branch'] == branch], parent_protocol_sha256=R.sha(ROOT/'protocol.json')))
    R.write(ROOT/'status.json', dict(state='prepared', completed_paths=2, total_paths=6,
        completed_references=8, total_references=24, new_completed_paths=0, new_total_paths=4,
        new_completed_references=0, new_total_references=16, reviewed_branches=['material'],
        protocol_sha256=R.sha(ROOT/'protocol.json'), updated_utc=R.now()))
    print(dict(root=str(ROOT), new_paths=4, new_references=16, pins=len(pins)), flush=True)


def run():
    with (ROOT/'coordinator.lock').open('w') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        p = R.read(ROOT/'protocol.json'); before = R.read(ROOT/'status.json')
        assert before['state'] == 'prepared' and before['protocol_sha256'] == R.sha(ROOT/'protocol.json')
        R.verify(p)
        for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
            assert os.environ.get(name) == '1'
        start = time.monotonic(); done = []; references = []; reviewed = ['material']
        def status(state, **extra):
            R.write(ROOT/'status.json', dict(state=state, completed_paths=2+len(done), total_paths=6,
                completed_references=8+len(references), total_references=24,
                new_completed_paths=len(done), new_total_paths=4, new_completed_references=len(references),
                new_total_references=16, reviewed_branches=reviewed, seconds=time.monotonic()-start,
                updated_utc=R.now(), **extra))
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
                record = R.read(ROOT/branch/'review.json')
                if not record['aggregate_accepted']:
                    raise FloatingPointError('Registered aggregate/reference gate failed in '+branch)
                reviewed.append(branch)
            R.verify(p)
            reports = dict(material=Path(p['reused_material_review']),
                           **{branch: ROOT/branch/'review.json' for branch in BRANCHES})
            R.write(ROOT/'assessment.json', dict(complete=True,
                aggregate_accepted=all(R.read(f)['aggregate_accepted'] for f in reports.values()),
                independent_histories=[1201], completed_gpu_paths=6, completed_cpu_references=24,
                reused_gpu_paths=2, reused_cpu_references=8,
                branches={k: dict(file=str(f), sha256=R.sha(f)) for k, f in reports.items()},
                protocol_sha256=R.sha(ROOT/'protocol.json'), next_history_queued=False, completed_utc=R.now()))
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
