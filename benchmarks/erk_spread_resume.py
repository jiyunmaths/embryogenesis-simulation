"""Resume `erk-spread-v1` after its workers were killed from outside (18 December 2026, about 16:06).

The registered runner refuses to run a second time, so this separate file runs only the jobs that have no saved
run file. It uses the registered runner's own `task` and the same two workers, then scores with the registered
scorer. Nothing registered is edited.

- Saved runs, including the failed `spread_control-1501`, are left as they are. Their hashes are recorded before
  and checked after.
- The two runs that were in progress when the workers were killed restart from t = 0, because the model has no
  checkpoint. Their last progress files are copied to `interrupted-2026-12-18/` first.
- Pins and reference runs must match the registration, as in the registered `run` command.

Usage: python -m benchmarks.erk_spread_resume check | run [--workers 2]
"""
import argparse, hashlib, json, os, shutil, time
from concurrent.futures import ProcessPoolExecutor, as_completed

from benchmarks import erk_spread as es

RUNS = es.OUT / 'runs'
KEPT = es.OUT / 'interrupted-2026-12-18'
RECORD = es.OUT / 'resume.json'
EXPECTED_MISSING = ['spread_control-1505', 'spread_fgf4_half-1504', 'spread_fgf4_half-1505'] + [
    f'spread_gata6_half-{k}' for k in (1501, 1502, 1503, 1504, 1505)]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def saved():
    return {p.name: digest(p) for p in sorted(RUNS.glob('*.json'))}


def missing():
    return [j for j in es.jobs() if not (RUNS / f'{es.name(j)}.json').exists()]


def preconditions():
    reg = json.loads((es.OUT / 'registration.json').read_text())
    if reg['pins'] != es.pins() or reg['reference_runs'] != es.reference_hashes():
        raise ValueError('pinned files or reference runs changed since registration')
    if not RUNS.exists():
        raise FileNotFoundError('the study was never started; use the registered run command')
    if (es.OUT / 'summary.json').exists():
        raise FileExistsError('the study was already scored')
    todo = missing()
    if sorted(es.name(j) for j in todo) != sorted(EXPECTED_MISSING):
        raise ValueError(f'unexpected set of missing runs: {[es.name(j) for j in todo]}')
    return reg, todo


def cmd_check():
    reg, todo = preconditions()
    print('registered', reg['registered'], '| pins', len(reg['pins']), 'unchanged | reference runs unchanged')
    print('saved runs (kept as they are):', len(saved()))
    print('to run:', [es.name(j) for j in todo])
    print('interrupted progress files:', [p.name for p in RUNS.glob('*.progress') if not (RUNS / (p.stem + '.json')).exists()])


def cmd_run(workers):
    reg, todo = preconditions()
    before = saved()
    KEPT.mkdir(exist_ok=True)
    for p in RUNS.glob('*.progress'):
        if not (RUNS / (p.stem + '.json')).exists():
            shutil.copy2(p, KEPT / p.name)
    RECORD.write_text(json.dumps(dict(
        study=es.STUDY, resumed=time.strftime('%Y-%m-%d %H:%M:%S %Z'), workers=workers,
        reason='registered workers killed from outside at about 16:06 on 18 Dec 2026 (task output "[killed]") when '
               'the Claude Code process that launched them exited; not a model failure',
        jobs=[es.name(j) for j in todo], saved_before=before,
        interrupted={p.name: p.read_text() for p in KEPT.glob('*.progress')}), indent=1))
    os.nice(19)
    with ProcessPoolExecutor(workers) as pool:
        for future in as_completed([pool.submit(es.task, j) for j in todo]):
            print('finished', *future.result(), flush=True)
    after = saved()
    if any(after.get(k) != v for k, v in before.items()):
        raise ValueError('a run saved before the resume changed')
    record = json.loads(RECORD.read_text())
    record.update(finished=time.strftime('%Y-%m-%d %H:%M:%S %Z'), saved_after=after)
    RECORD.write_text(json.dumps(record, indent=1))
    print(json.dumps(es.cmd_score()['outcomes'], indent=1))


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('command', choices=['check', 'run'])
    p.add_argument('--workers', type=int, default=2)
    a = p.parse_args()
    cmd_check() if a.command == 'check' else cmd_run(a.workers)
