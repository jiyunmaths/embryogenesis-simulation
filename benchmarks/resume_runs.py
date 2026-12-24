"""Complete a registered study whose run was stopped from outside (the session ended), without rerunning anything.

A study's own `run` command refuses to start once `runs/` exists.  This script:
- checks the study's pinned files against its registration;
- keeps every saved record untouched, finished or failed, and checks that each one reads as whole JSON;
- runs only the jobs that have no record, with the runner's own `task` function, at low priority;
- scores with the runner's own scorer and prints the outcomes, as `run` does.

Jobs that were in progress when the session ended left no record, so they run from the start with the same inputs.

Usage: python -m benchmarks.resume_runs <study module> [--workers N]
"""
import argparse, importlib, json, os, time
from concurrent.futures import ProcessPoolExecutor, as_completed


def job_name(mod, job):
    """The record name the runner's task writes for this job."""
    if isinstance(job, dict):
        return mod.name(job)
    seed, strength, target, _archive, arm = job
    return mod.key(seed, strength, target['mother'], arm)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('module')
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    mod = importlib.import_module(f'benchmarks.{args.module}')
    if json.loads((mod.OUT / 'registration.json').read_text())['pins'] != mod.pins():
        raise ValueError('pinned files changed since registration')
    runs = mod.OUT / 'runs'
    runs.mkdir(exist_ok=True)
    saved = sorted(runs.glob('*.json'))
    for p in saved:
        json.loads(p.read_text())
    names = {p.stem for p in saved}
    todo = [j for j in mod.jobs() if job_name(mod, j) not in names]
    print(time.strftime('%Y-%m-%d %H:%M:%S %Z'), f'resuming {mod.STUDY}: {len(saved)} saved records kept '
          f'({", ".join(sorted(names))}), {len(todo)} jobs to run', flush=True)
    os.nice(19)
    with ProcessPoolExecutor(args.workers) as pool:
        for future in as_completed([pool.submit(mod.task, j) for j in todo]):
            print('finished', *future.result(), flush=True)
    print(json.dumps(mod.cmd_score()['outcomes'], indent=1))


if __name__ == '__main__':
    main()
