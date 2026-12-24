"""Source-only algebraic forecast, manufactured tests and actual worker check.

No new formation or scientific continuation is integrated. Applying the fixed
event to existing accepted200 states checks algebraic admissibility only; the
registered event itself will occur at225 in a later, separately launched run.
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
import json
import os
from pathlib import Path
import subprocess
import sys
import time

for _name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMBA_NUM_THREADS'):
    os.environ[_name] = '1'

REPO = Path(__file__).resolve().parents[3]
ARCHIVE = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO))


def runtime_probe():
    import resource
    import numpy as np
    from threadpoolctl import threadpool_info, __version__
    libraries = threadpool_info()
    return dict(answer=np.linalg.solve(np.eye(3), np.ones(3)).tolist(),
        address_space_cap=resource.getrlimit(resource.RLIMIT_AS)[0], libraries=libraries,
        all_threads_one=bool(libraries) and all(row['num_threads'] == 1 for row in libraries),
        threadpoolctl_version=__version__)


def forecast(cfg):
    import numpy as np
    from embryo import identity_next as native
    from embryo import growing_identity_challenge as held
    from embryo import identity_partition_robustness as model
    from embryo.progenitor_formation import production_bounds
    from benchmarks.stage_response import identity_partition_robustness as producer
    parent = Path(cfg['parent']['root']); B = production_bounds(cfg['parameters']); rows = []
    maximum = dict(amount_sum_error=0., inherited_budget_error=0., upper_inward_violation=0.,
                   postmap_GNR_over_original_B=0.)
    for entry in cfg['inputs']:
        source = model.source_checkpoint(producer.read_array(parent/entry['file']))
        state, meta = source['state'], source['meta']; n = len(meta['capacities'])
        if n != 64 or not np.all(meta['generation'] == 2):
            raise ValueError('Every source must be an exact accepted64-cell second-generation state')
        altered, children = model.divide_amounts(cfg, state, meta); V = children['capacities']; nn = len(V)
        amount = (V[:, None]*altered[:4*nn].reshape(nn, 4)[:, :3]).reshape(n, 2, 3).sum(1)
        old_amount = meta['capacities'][:, None]*state[:4*n].reshape(n, 4)[:, :3]
        amount_error = float(np.max(np.abs(amount-old_amount)))
        budget = max(float(np.max(np.abs(value))) for value in held.balance_residuals(altered, children))
        eq = native.Equations(cfg, children, entry['context']); upper = held.invariant_bounds(eq, altered)
        at_upper = altered.copy(); at_upper[:5*nn] = upper
        violation = max(0., float(np.max(eq.rhs(200., at_upper)[:5*nn])))
        ratio = float(np.max(altered[:4*nn].reshape(nn, 4)[:, :3]/B[:3]))
        target = np.asarray(meta['challenge_parent_index']) == entry['target_parent']
        if not target.any(): raise ValueError('A declared source lineage is absent')
        row = {key: entry[key] for key in ('context', 'source_clock', 'pi', 'origin', 'solver', 'file', 'sha256')}
        row.update(source_cells=n, selected_descendants=int(target.sum()),
            selected_source_F_min=float(np.min(state[4*n:5*n][target])),
            selected_source_F_max=float(np.max(state[4*n:5*n][target])),
            map_at200_amount_sum_error=amount_error, map_at200_absolute_inherited_budget_error=budget,
            postmap_GNR_over_original_B=ratio, envelope_inward_violation=violation,
            minimum_postmap_physical_state=float(np.min(altered[:5*nn])))
        rows.append(row)
        maximum['amount_sum_error'] = max(maximum['amount_sum_error'], amount_error)
        maximum['inherited_budget_error'] = max(maximum['inherited_budget_error'], budget)
        maximum['upper_inward_violation'] = max(maximum['upper_inward_violation'], violation)
        maximum['postmap_GNR_over_original_B'] = max(maximum['postmap_GNR_over_original_B'], ratio)
    if maximum['amount_sum_error'] > cfg['limits']['event_conservation'] or maximum['upper_inward_violation'] > cfg['limits']['independent_rhs']:
        raise ValueError('Declared algebraic map/envelope is inadmissible before a scientific continuation')
    if any(row['minimum_postmap_physical_state'] < 0 for row in rows):
        raise ValueError('The fixed event cannot require concentration clipping')
    old_forecast = parent/'source/docs/identity_next_forecast_precheck.json'
    return dict(version='identity-partition-robustness-source-forecast-v1', source_only=True,
        protocol_sha256=producer.sha(REPO/producer.PROTOCOL), parent_manifest_sha256=cfg['parent']['hashes']['manifest.json'],
        consumed_paths=96, chemical_preparations=6, new_scientific_paths=0, new_root_searches=0,
        source_time=200., registered_future_event_time=225., rows=rows, maxima=maximum,
        fixed_gene_amount_fractions=[[.35, .55, .45], [.65, .45, .55]],
        concentration_multipliers=[[.35/.45, .55/.45, 1.], [.65/.55, .45/.55, 1.]],
        original_B_error_and_readout_scale=B.tolist(),
        known_fixed_input_folds=producer.read(old_forecast)['folds'], known_fold_record_sha256=producer.sha(old_forecast),
        scope='Existing accepted200 states plus a static algebraic map and upper-face rates only. These are not225 partition outcomes or a certificate for native ligand200-300. No success count, new integration, fitted amplitude or outcome-dependent selection.')


def main():
    from benchmarks.stage_response import identity_partition_robustness as producer
    started = time.perf_counter(); cfg = producer.read(REPO/producer.PROTOCOL)
    producer.validate(cfg); producer.parent_guard(cfg)
    receipt = REPO/producer.PRECHECK
    if receipt.exists(): raise ValueError('Preserve an existing source-only receipt; do not silently refreeze')
    prediction = forecast(cfg); forecast_file = REPO/'docs/identity_partition_robustness_forecast.json'
    if forecast_file.exists():
        if producer.read(forecast_file) != prediction: raise ValueError('A previously prepared source-only forecast changed')
    else: producer.write(forecast_file, prediction)
    names = producer.source_names(cfg, include_precheck=False)
    before = {name: producer.sha(REPO/name) for name in names}
    tests = ['tests/test_identity_partition_robustness.py', 'tests/test_identity_partition_robustness_workflow.py']
    command = [sys.executable, '-m', 'pytest', '-q', *tests]
    check = subprocess.run(command, cwd=REPO, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    (ARCHIVE/'tests.log').write_text(check.stdout)
    if check.returncode: raise ValueError('Manufactured tests failed; see the preserved preflight log')
    dependency = cfg['runtime_dependency']; module = Path(dependency['path'])/dependency['module']
    if producer.sha(module) != dependency['sha256']: raise ValueError('Pinned qualified runtime bytes changed')
    sys.path.insert(0, dependency['path'])
    with ProcessPoolExecutor(max_workers=1, mp_context=get_context('spawn'), initializer=producer.utilities.worker_init, initargs=(8,)) as pool:
        runtime = pool.submit(runtime_probe).result()
    if not runtime['all_threads_one'] or runtime['address_space_cap'] != 8*1024**3 or runtime['threadpoolctl_version'] != dependency['version']:
        raise ValueError('Actual spawned-worker thread/memory/runtime qualification failed')
    if before != {name: producer.sha(REPO/name) for name in names}: raise ValueError('Scientific source changed during precheck')
    producer.parent_guard(cfg)
    result = dict(version='identity-partition-robustness-source-precheck-v1', passed=True,
        protocol_sha256=producer.sha(REPO/producer.PROTOCOL), scientific_source_hashes=before,
        scientific_source_files_before_receipt=len(before), tests_command=command, tests_output=check.stdout,
        tests_sha256=producer.sha(ARCHIVE/'tests.log'), runtime=runtime, dependency=dependency,
        forecast_sha256=producer.sha(forecast_file), source_paths=96, planned_paths=288, planned_segments=576,
        source_input_sha256={row['file']: row['sha256'] for row in cfg['inputs']},
        parent_evidence_pins=cfg['parent']['hashes'], elapsed_seconds=time.perf_counter()-started,
        new_scientific_paths=0, new_root_searches=0)
    with receipt.open('x') as stream: json.dump(result, stream, indent=2, allow_nan=False); stream.write('\n')
    producer.write(ARCHIVE/'preflight.json', result)
    print(json.dumps({key: result[key] for key in ('passed', 'source_paths', 'planned_paths', 'scientific_source_files_before_receipt', 'elapsed_seconds')}))


if __name__ == '__main__': main()
