"""Fixed first-six preparation comparison of one conservative amount bias."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from multiprocessing import get_context
import os
from pathlib import Path
import platform
import shutil
import sys
import time
import traceback

for _name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMBA_NUM_THREADS'):
    os.environ[_name] = '1'

import numpy as np
from collections import defaultdict

from embryo import identity_partition_robustness as model
from embryo.progenitor_formation import production_bounds
from benchmarks.stage_response import identity_next as utilities
from benchmarks.stage_response.identity_next_readouts import inheritance_observation
from benchmarks.stage_response.source_snapshot import snapshot_sources


REPO = Path(__file__).resolve().parents[2]
PROTOCOL = 'docs/identity_partition_robustness_protocol.json'
METHOD = 'docs/identity_partition_robustness.md'
PRECHECK = 'docs/identity_partition_robustness_precheck.json'
sha, read_array, write = utilities.sha, utilities.load, utilities.write


def read(path):
    import json
    return json.loads(Path(path).read_text())


def source_names(cfg, include_precheck=True):
    names = list(read(Path(cfg['parent']['root'])/'sources.json'))+[
        'embryo/identity_partition_robustness.py',
        'benchmarks/stage_response/identity_partition_robustness.py',
        'benchmarks/stage_response/identity_partition_robustness_audit.py',
        'tests/test_identity_partition_robustness.py',
        'tests/test_identity_partition_robustness_workflow.py',
        PROTOCOL, METHOD, 'docs/identity_partition_robustness_forecast.json']
    return list(dict.fromkeys(names+([PRECHECK] if include_precheck else [])))


def validate(cfg):
    model.validate(cfg)
    if cfg['contexts'] != ['shared', 'local'] or cfg['source_clocks'] != [0, 1] or cfg['preparations'] != list(range(6)) or cfg['origins'] != ['sham', 'pulse']:
        raise ValueError('The fixed first6 reused preparations and matched contexts/origins are required')
    if list(cfg['solvers']) != ['BDF', 'Radau'] or cfg['maximum_case_paths'] != 288 or cfg['maximum_segments'] != 576:
        raise ValueError('Both adaptive solvers and bounded288 paths/576 segments are required')
    if cfg['resources'] != dict(workers=4, threads_per_worker=1, address_space_per_worker_gib=8) or cfg['workers'] != 4:
        raise ValueError('Four single-thread8GiB workers are required')
    if len(cfg['inputs']) != 96 or any(cfg[name] for name in ('new_formation_trajectories', 'new_independent_preparations', 'new_developmental_histories')):
        raise ValueError('Exactly96 immutable source paths and no new histories are required')
    identities = [(row['context'], row['source_clock'], row['pi'], row['origin'], row['solver']) for row in cfg['inputs']]
    expected = [(c, r, p, o, s) for c in cfg['contexts'] for r in cfg['source_clocks'] for p in cfg['preparations'] for o in cfg['origins'] for s in cfg['solvers']]
    if set(identities) != set(expected) or len(set(identities)) != 96:
        raise ValueError('Source coverage must retain every fixed preparation and alternative')


def parent_guard(cfg):
    """Check exact consumed files and pinned inventories without broad rehashing."""
    parent = Path(cfg['parent']['root'])
    for name, pin in cfg['parent']['hashes'].items():
        if sha(parent/name) != pin: raise ValueError('Pinned parent changed: '+name)
    if not all(read(parent/'result.json').get(key) for key in ('complete', 'numerical_pass')):
        raise ValueError('Exact parent must be complete and qualified')
    for name in ('independent_audit.json', 'verification.json', 'documentation_review.json'):
        if read(parent/name).get('passed') is not True: raise ValueError('Parent qualification missing: '+name)
    manifest = read(parent/'manifest.json')['files']
    source_index = {row['file']: row for row in read(parent/'case_index.json')}
    for row in cfg['inputs']:
        original = source_index[row['file']]
        if manifest[row['file']] != row['sha256'] or sha(parent/row['file']) != row['sha256']:
            raise ValueError('Consumed source changed: '+row['file'])
        if original['panel'] != 'inheritance' or original['arm'] != 'native_no_birth':
            raise ValueError('Only original200 no-birth-control checkpoints may be consumed')
        for name in ('context', 'source_clock', 'pi', 'origin', 'solver', 'target_parent'):
            if original[name] != row[name]: raise ValueError('Consumed source identity changed: '+name)
    previous = read(parent/'registration.json')
    for name in ('parameters', 'ligand_parameters', 'common_signal', 'diffusivity', 'division_fractions', 'solvers'):
        if cfg[name] != previous[name]: raise ValueError('Kinetics/transport/numerical solver settings changed: '+name)


def case_key(task):
    return f"partition-{task['context']}-r{task['source_clock']}-p{task['pi']:02d}-{task['origin']}-{task['arm']}-{task['solver']}"


def tasks(cfg):
    rows = [dict(source, arm=arm) for source in cfg['inputs'] for arm in cfg['arms']]
    for row in rows:
        row['source_file'], row['source_sha256'] = row.pop('file'), row.pop('sha256')
        row['key'] = case_key(row)
    if len(rows) != 288 or len({row['key'] for row in rows}) != 288: raise ValueError('Bounded task coverage differs')
    return rows


def extra_checks(cfg, task, data):
    checks = []; limit = cfg['limits']['event_conservation']
    for phase in (0, 1):
        p = f'phase{phase}_'; upper = data[p+'physical_upper']
        for field in ('state', 'internal_state'):
            residual = max(0., float((data[p+field][:, :len(upper)]-upper).max()))
            checks.append(utilities.check_row(task['key']+'/'+p+field+'/declared_invariant_envelope', residual, cfg['limits']['physical_box']))
    before, after = data['boundary1_state_before'], data['boundary1_state_after']
    V, W = data['boundary1_capacities_before'], data['boundary1_capacities_after']; n = len(V)
    if task['arm'] == 'native_no_birth':
        checks.append(utilities.check_row(task['key']+'/event/identity', not np.array_equal(before, after)))
        return checks
    xb = before[:4*n].reshape(n, 4); xa = after[:8*n].reshape(n, 2, 4)
    amounts = (W[:, None]*after[:8*n].reshape(2*n, 4)[:, :3]).reshape(n, 2, 3).sum(1)
    checks.append(utilities.check_row(task['key']+'/event/physical_gene_amounts', abs(amounts-V[:, None]*xb[:, :3]).max(), limit))
    checks.append(utilities.check_row(task['key']+'/event/ERK_fraction', not np.array_equal(xa[:, :, 3], np.repeat(xb[:, 3, None], 2, axis=1))))
    return checks


def worker(cfg, root, task):
    root = Path(root); started = time.perf_counter(); parent = Path(cfg['parent']['root'])
    if sha(parent/task['source_file']) != task['source_sha256']: raise ValueError('Source changed before continuation')
    source = model.source_checkpoint(read_array(parent/task['source_file']))
    values, diagnostics = model.solve_case(cfg, source, task, probe=task['pi'] == 0 and task['source_clock'] == 0)
    checks = utilities.case_checks(cfg, task, values, diagnostics)+extra_checks(cfg, task, values)
    filename = 'cases/'+task['key']+'.npz'
    with (root/filename).open('xb') as stream: np.savez_compressed(stream, **values)
    receipt = dict(task, file=filename, sha256=sha(root/filename), seconds=time.perf_counter()-started,
                   checks=checks, numerical_pass=all(row['passed'] for row in checks), **diagnostics)
    write(root/'case_receipts'/f"{task['key']}.json", receipt)
    return receipt


def summarize(cfg, index, loader):
    keys = ('context', 'source_clock', 'pi', 'origin', 'arm', 'solver')
    lookup = {tuple(row[key] for key in keys): row for row in index}; rows = []
    for task in index:
        base = tuple(task[key] for key in keys[:4])+('native_no_birth', task['solver'])
        row = inheritance_observation(cfg, task, loader(task), loader(lookup[base]))
        row['strict_band_retention'] = row['late']['strict']
        row['regenerated_retention'] = row['late']['retained_regenerated']
        rows.append(row)
    fields = ('prebirth_established', 'strict_band_retention', 'regenerated_retention', 'established_inheritance', 'no_birth_profile_fidelity')
    groups = defaultdict(list); paired = defaultdict(list)
    for row in rows:
        groups[tuple(row[key] for key in ('context', 'source_clock', 'origin', 'arm', 'solver'))].append(row)
        paired[tuple(row[key] for key in ('context', 'pi', 'origin', 'arm'))].append(row)
    grouped = []
    for key, values in sorted(groups.items()):
        row = dict(zip(('context', 'source_clock', 'origin', 'arm', 'solver'), key), preparations=len(values))
        for field in fields:
            row[field+'_count'] = sum(bool(value[field]) for value in values)
            row[field+'_ids'] = [value['pi'] for value in values if value[field]]
        grouped.append(row)
    disagreements = [dict(key=list(key), alternatives=len(values), fields=[field for field in fields if len({str(value[field]) for value in values}) > 1])
        for key, values in paired.items() if len(values) != 4 or any(len({str(value[field]) for value in values}) > 1 for field in fields)]
    return dict(rows=rows, grouped=grouped, selected_outcome_disagreements=disagreements,
        scope='Six reused chemical preparations; selected descendants and continuing native ligand. No new history, calibrated biological division or signal-independent identity.')


def produce(cfg, root):
    validate(cfg); root = Path(root); started = time.perf_counter()
    (root/'cases').mkdir(exist_ok=False); (root/'case_receipts').mkdir(exist_ok=False)
    todo = tasks(cfg); write(root/'tasks.json', todo); receipts = []
    def notify(phase): write(root/'progress.json', dict(phase=phase, completed=len(receipts), total=len(todo), complete=phase == 'producer_complete', seconds=time.perf_counter()-started))
    notify('adaptive_cases')
    pool = ProcessPoolExecutor(max_workers=4, mp_context=get_context('spawn'), initializer=utilities.worker_init, initargs=(8,)); jobs = []
    try:
        jobs = [pool.submit(worker, cfg, str(root), row) for row in todo]
        for future in as_completed(jobs): receipts.append(future.result()); notify('adaptive_cases')
    except Exception:
        utilities.stop_failed_pool(pool, jobs); write(root/'case_index_partial.json', receipts); notify('failed'); raise
    else: pool.shutdown(wait=True)
    receipts.sort(key=lambda row: row['key']); write(root/'case_index.json', receipts)
    lookup = {(row['context'], row['source_clock'], row['pi'], row['origin'], row['arm'], row['solver']): row for row in receipts}
    checks = [check for row in receipts for check in row['checks']]; B = production_bounds(cfg['parameters'])
    for row in receipts:
        if row['solver'] != 'BDF': continue
        alternate = lookup[(row['context'], row['source_clock'], row['pi'], row['origin'], row['arm'], 'Radau')]
        a, b = read_array(root/row['file']), read_array(root/alternate['file'])
        for phase in (0, 1):
            p = f'phase{phase}_'; n = len(a[p+'capacities']); scale = np.r_[np.tile(B, n), np.full(n, cfg['initial_ligand'])]
            checks.append(utilities.check_row(row['key']+'/'+p+'solver_path_original_B', abs((a[p+'state'][:, :5*n]-b[p+'state'][:, :5*n])/scale).max(), cfg['limits']['solver_path']))
        for wi in range(3): checks.append(utilities.check_row(row['key']+f'/w{wi}/solver_window_original_B', abs((a[f'w{wi}_GN']-b[f'w{wi}_GN'])/B[:2]).max(), cfg['limits']['solver_window']))
    report = summarize(cfg, receipts, lambda row: read_array(root/row['file']))
    checks.append(utilities.check_row('selected_outcome_disagreements', len(report['selected_outcome_disagreements']), cfg['limits']['target_decision_disagreements']))
    result = dict(version=cfg['version'], complete=True, numerical_pass=all(row['passed'] for row in checks),
        suffix_cases=len(receipts), segments=576, elapsed_seconds=time.perf_counter()-started,
        new_formation_trajectories=0, new_independent_preparations=0, new_developmental_histories=0, checks=checks, **report)
    write(root/'result.json', result); notify('producer_complete'); return result


def run(protocol, root):
    protocol, root = Path(protocol), Path(root); cfg = read(protocol); validate(cfg); parent_guard(cfg)
    precheck = read(REPO/PRECHECK)
    if not precheck.get('passed') or precheck['protocol_sha256'] != sha(protocol): raise ValueError('Exact source-only passing precheck required')
    for name, pin in precheck['scientific_source_hashes'].items():
        if sha(REPO/name) != pin: raise ValueError('Source changed since precheck: '+name)
    dependency = cfg['runtime_dependency']; module = Path(dependency['path'])/dependency['module']
    if sha(module) != dependency['sha256']: raise ValueError('Pinned qualified runtime dependency changed')
    sys.path.insert(0, dependency['path'])
    root.mkdir(parents=True, exist_ok=False); shutil.copyfile(protocol, root/'registration.json'); shutil.copyfile(REPO/PRECHECK, root/'precheck.json')
    write(root/'sources.json', snapshot_sources([REPO/name for name in source_names(cfg)], REPO, root/'source'))
    write(root/'provenance.json', dict(python=platform.python_version(), numpy=np.__version__, workers=4, threads_per_worker=1, memory_cap_gib=8, runtime_dependency=dependency))
    utilities.assert_frozen(root)
    try: result = produce(cfg, root); utilities.assert_frozen(root); parent_guard(cfg)
    except Exception as error:
        write(root/'failure.json', dict(error=repr(error), traceback=traceback.format_exc())); write(root/'result.json', dict(complete=False, numerical_pass=False, error=repr(error))); raise
    return result


if __name__ == '__main__':
    import json
    parser = argparse.ArgumentParser(description=__doc__); parser.add_argument('--protocol', default=str(REPO/PROTOCOL)); parser.add_argument('--output', required=True)
    args = parser.parse_args(); result = run(args.protocol, args.output)
    print(json.dumps({key: result[key] for key in ('version', 'complete', 'numerical_pass', 'suffix_cases', 'segments', 'elapsed_seconds')}))
