"""Execution-only restart: compare live/saved signature keys consistently."""
import argparse
import importlib.util
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
OLD = HERE.with_name('2026-10-30-fresh-regulatory-mechanics')
spec = importlib.util.spec_from_file_location('pinned_mechanics_stage', OLD/'run.py')
C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)
REPO, R, BASE, TINY, BRANCHES = C.REPO, C.R, C.BASE, C.TINY, C.BRANCHES
FAILED = C.ROOT
ROOT = FAILED.with_name('fresh-regulatory-mechanics-controls-restart')
C.ROOT, C.HERE = ROOT, HERE
original_signature, original_prepare = C.initial_state, C.prepare


def initial_state(signature):
    # Match the serialization already used by the original paired-clock check.
    # Array hashes, random states and feedback exclusions remain unchanged.
    return json.loads(json.dumps(original_signature(signature)))


def prepare():
    failed = R.read(FAILED/'status.json')
    assert failed['state'] == 'failed' and failed['completed_paths'] == 0
    assert not list(FAILED.glob('*/*/*.npz'))
    original_prepare()
    p = R.read(ROOT/'protocol.json')
    extra = list(OLD.glob('*.py')) + [FAILED/name for name in ('protocol.json', 'status.json', 'launch.json')]
    extra += [OLD/'run.log', REPO/'docs/fresh_regulatory_mechanics_controls_restart.md']
    p['pinned_sha256'].update({str(f): R.sha(f) for f in extra})
    p['pinned_sha256'].update(R.read(HERE/'preflight.json')['source_hashes'])
    p['execution_recovery'] = dict(failed_attempt=str(FAILED), failed_before_integration=True,
        change='JSON-normalize lineage dictionary keys in live-versus-saved initial signatures only',
        equations_changed=False, gates_changed=False)
    R.verify(p); R.write(ROOT/'protocol.json', p)
    for branch in BRANCHES:
        R.write(ROOT/branch/'protocol.json', dict(p, jobs=[j for j in p['jobs'] if j['branch'] == branch]))
        ref = ROOT/branch/'references/protocol.json'; rp = R.read(ref)
        rp['parent_protocol_sha256'] = R.sha(ROOT/'protocol.json'); R.write(ref, rp)
    s = R.read(ROOT/'status.json'); s['protocol_sha256'] = R.sha(ROOT/'protocol.json')
    R.write(ROOT/'status.json', s)
    print(dict(recovery_root=str(ROOT), pins=len(p['pinned_sha256'])), flush=True)


C.initial_state = initial_state
jobs, reference_jobs, gpu_worker, run = C.jobs, C.reference_jobs, C.gpu_worker, C.run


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
