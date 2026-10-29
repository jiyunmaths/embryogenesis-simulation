"""Preserve the stopped attempt and rerun CPU chemistry after interpolation repair.

No GPU replay, model, timestep, horizon or acceptance-limit changes. The original
runner and independent audit remain unmodified. All CPU paths are regenerated in
a new directory so the recovered suite uses one interpolation implementation.
"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
import argparse
import importlib.util
import multiprocessing
import shutil
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone

from embryo.frozen_assays import digest, write

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('dense_recovery_runner', HERE/'replay.py')
runner = importlib.util.module_from_spec(spec)
spec.loader.exec_module(runner)
read = runner.read


def prepare(parent):
    parent = Path(parent)
    previous = parent/'chemistry'
    root = parent/'chemistry-recovery'
    if root.exists():
        raise FileExistsError(root)
    p = read(previous/'protocol.json')
    changed = str(Path('embryo/event_compartment_replay.py').resolve())
    for group in ('source_sha256', 'input_sha256'):
        for file, expected in p[group].items():
            candidate = Path(file)
            if group == 'source_sha256' and file == changed:
                candidate = previous/'source_snapshot'/candidate.relative_to(Path.cwd())
            assert digest(candidate) == expected, candidate
    assert read(previous/'status.json')['state'] == 'stopped'
    assert read(parent/'geometry-summary.json')['passed']
    inventory = {str(f): digest(f) for f in sorted(previous.rglob('*')) if f.is_file()}
    repair = dict(
        reason='Slope-form graph interpolation produced a negative roundoff residual at an exactly zero measured event edge.',
        reproduced=dict(time=2.251874999999984, interval=[2.1009374999999864, 2.251874999999984],
                        edge_values=[0.006647945758532522, 0.0], erroneous_value=-8.673617379884035e-19),
        correction='Convex linear interpolation of nonnegative endpoints; only roundoff-sized time overshoot is snapped to the epoch limit. No conductance clipping.',
        original_root=str(previous), original_protocol_sha256=digest(previous/'protocol.json'),
        original_source_sha256=p['source_sha256'][changed], corrected_source_sha256=digest(changed),
        original_attempt_files=inventory, cpu_policy='Rerun every CPU path; preserve all prior files.',
        unchanged=['GPU geometry', 'model equations', 'initial conditions', 'timestep grid', 'snapshot grid', 'horizon', 'acceptance limits'])
    p['created_utc'] = datetime.now(timezone.utc).isoformat()
    p['config']['root'] = str(root)
    p['source_sha256'][changed] = digest(changed)
    for f in (Path(__file__), Path('tests/test_event_graph_interpolation.py'), Path('docs/extracellular_geometry_recovery.md')):
        p['source_sha256'][str(f.resolve())] = digest(f)
    p['input_sha256'].update(inventory)
    p['input_sha256'][str(HERE/'chemical_replay.log')] = digest(HERE/'chemical_replay.log')
    p['recovery'] = repair
    root.mkdir()
    for file in p['source_sha256']:
        f = Path(file)
        dest = root/'source_snapshot'/f.relative_to(Path.cwd())
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(f, dest)
    write(root/'protocol.json', p)
    write(root/'status.json', dict(state='prepared', jobs=len(p['jobs'])))
    write(HERE/'recovery-provenance.json', repair)
    print('Prepared', len(p['jobs']), 'CPU recovery jobs; original attempt preserved.', flush=True)


def work(args):
    return runner.work(args)


def run(parent):
    root = Path(parent)/'chemistry-recovery'
    p = read(root/'protocol.json')
    runner.verify(p)
    assert read(root/'status.json')['state'] == 'prepared'
    began = time.monotonic()
    results = []
    try:
        with ProcessPoolExecutor(p['config']['workers'], mp_context=multiprocessing.get_context('spawn')) as pool:
            futures = [pool.submit(work, (str(root), j)) for j in p['jobs']]
            for f in as_completed(futures):
                rec = f.result()
                results.append(rec)
                write(root/'status.json', dict(state='running', complete=len(results), total=len(p['jobs']),
                                              last=rec['job']['key'], seconds=time.monotonic()-began))
                print(rec['job']['key'], rec['passed'], rec['refinement'], flush=True)
        checks, diagnostics = runner.comparisons(root, p)
        runner.verify(p)
        summary = dict(results=results, comparisons=checks, diagnostics=diagnostics,
                       passed=all(r['passed'] for r in results+checks), seconds=time.monotonic()-began,
                       protocol_sha256=digest(root/'protocol.json'))
        write(root/'summary.json', summary)
        write(root/'status.json', dict(state='completed_pending_review', passed=summary['passed'], seconds=summary['seconds']))
        print('CPU replay complete; registered gates:', summary['passed'], checks, flush=True)
    except BaseException as error:
        write(root/'status.json', dict(state='stopped', error=repr(error)))
        raise


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('action', choices=['prepare', 'run'])
    parser.add_argument('--root', default=read('docs/extracellular_geometry_refinement_config.json')['root'])
    args = parser.parse_args()
    (prepare if args.action == 'prepare' else run)(args.root)
