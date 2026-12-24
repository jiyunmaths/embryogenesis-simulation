"""A fixed replay, post-establishment birth and reciprocal-instruction battery.

Only accepted states from the qualified independent growing cohort are used.
The producer preserves each preparation, source clock and solver as separate
paths; it creates neither a new formation trajectory nor a developmental
history. Scientific outcomes never govern dose, eligibility or stopping.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import lru_cache
import hashlib
import json
from multiprocessing import get_context
import os
from pathlib import Path
import platform
import resource
import shutil
import time
import traceback

import numpy as np

from embryo import growing_identity_challenge as held
from embryo import growing_identity_prefix as prefix
from embryo import identity_next as kernel
from embryo.progenitor_formation import production_bounds
from benchmarks.stage_response.source_snapshot import snapshot_sources


REPO = Path(__file__).resolve().parents[2]
PROTOCOL = 'docs/identity_next_protocol.json'
PRECHECK = 'docs/identity_next_precheck.json'
METHOD = 'docs/identity_next.md'
FIELDS = ('panel', 'context', 'source_clock', 'pi', 'origin', 'arm', 'solver')
_THREAD_LIMIT = None


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8*1024*1024), b''):
            digest.update(block)
    return digest.hexdigest()


def serial(value):
    if isinstance(value, np.ndarray): return value.tolist()
    if isinstance(value, np.generic): return value.item()
    if isinstance(value, dict): return {key: serial(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)): return [serial(item) for item in value]
    return value


def write(path, value):
    path = Path(path); temporary = path.with_suffix(path.suffix+'.tmp')
    temporary.write_text(json.dumps(serial(value), indent=2, allow_nan=False)+'\n')
    temporary.replace(path)


def load(path):
    with np.load(path, allow_pickle=False) as handle:
        return {name: handle[name] for name in handle.files}


def source_names(include_receipt=True, cfg=None, protocol=PROTOCOL, precheck=PRECHECK, method=METHOD):
    cfg = json.loads((REPO/protocol).read_text()) if cfg is None else cfg
    parent = json.loads((Path(cfg['parent']['root'])/'sources.json').read_text())
    names = list(parent)+[
        'embryo/identity_next.py', 'benchmarks/stage_response/identity_next.py',
        'benchmarks/stage_response/identity_next_readouts.py',
        'benchmarks/stage_response/identity_next_audit.py',
        'tests/test_identity_next.py', 'tests/test_identity_next_runner.py',
        'tests/test_identity_next_readouts.py', 'tests/test_identity_next_audit.py',
        protocol, method, 'docs/identity_next_forecast_precheck.json',
        'docs/identity_next_design_review.md', 'docs/identity_next_external_gates.md']
    if include_receipt: names.append(precheck)
    return list(dict.fromkeys(names))


def validate(cfg):
    """Fail closed on the registered finite scope before opening workers."""
    if cfg['contexts'] != ['shared', 'local'] or cfg['source_clocks'] != [0, 1]:
        raise ValueError('Exactly two declared contexts and source clocks required')
    if cfg['preparations'] != list(range(24)) or cfg['inheritance']['preparations'] != list(range(6)):
        raise ValueError('All24 preparations and the fixed first6 inheritance subset required')
    if list(cfg['solvers']) != ['BDF', 'Radau'] or cfg['primary_solver'] not in cfg['solvers']:
        raise ValueError('Both independent registered solvers required')
    if cfg['workers'] != 4 or cfg['resources'] != dict(workers=4, threads_per_worker=1, address_space_per_worker_gib=8):
        raise ValueError('Four single-thread workers with8GiB individual address-space caps required')
    if cfg['division_fractions'] != [.45, .55] or cfg['readout_window'] != 10. or cfg['sample_interval'] != 1.:
        raise ValueError('Fixed concentration-copy births and observation clocks required')
    expected = dict(replay=768, inheritance=288, reverse=384)
    for panel, paths in expected.items():
        if cfg[panel]['paths'] != paths:
            raise ValueError('Declared panel path bound differs: '+panel)
    if cfg['maximum_case_paths'] != sum(expected.values()):
        raise ValueError('Total path bound differs from1440')
    if (cfg['replay']['segments'] != [150., 200.] or cfg['replay']['readout_times'] != [175., 200.]
            or cfg['replay']['receiver_states'] != ['sham', 'pulse'] or cfg['replay']['donor_states'] != ['sham', 'pulse']):
        raise ValueError('Fixed crossed-history clocks and factorial arms required')
    if (cfg['inheritance']['segments'] != [200., 225., 300.]
            or cfg['inheritance']['readout_times'] != [225., 250., 300.]
            or cfg['inheritance']['origins'] != ['sham', 'pulse']
            or cfg['inheritance']['arms'] != ['native_no_birth', 'native_birth', 'replayed_birth']
            or cfg['inheritance']['birth'] != 225.):
        raise ValueError('Fixed later-birth clock and matched controls required')
    if (cfg['reverse']['segments'] != [100., 125., 150., 200.]
            or cfg['reverse']['readout_times'] != [150., 175., 200.]
            or cfg['reverse']['pulse_interval'] != [100., 150.]
            or cfg['reverse']['cue_offset'] != .12 or cfg['reverse']['cue_factor'] != 1.
            or cfg['reverse']['cues'] != ['sham', 'pulse'] or cfg['reverse']['birth'] != 125.):
        raise ValueError('Fixed reciprocal additive cue and earlier two-birth assay required')
    if any(cfg[name] != 0 for name in ('new_formation_trajectories', 'new_independent_preparations', 'new_developmental_histories')):
        raise ValueError('No new formation or independent histories may be added')


def assert_parent(cfg, *, full_inventory=False):
    """Require complete qualified parents and exact pinned immutable artifacts."""
    parent = Path(cfg['parent']['root'])
    for name, pin in cfg['parent']['hashes'].items():
        if sha(parent/name) != pin:
            raise ValueError('Pinned parent changed: '+name)
    result = json.loads((parent/'result.json').read_text())
    if not result.get('complete') or not result.get('numerical_pass'):
        raise ValueError('The exact parent producer must be complete and numerically qualified')
    for name in ('independent_audit.json', 'verification.json', 'documentation_review.json'):
        if not json.loads((parent/name).read_text()).get('passed'):
            raise ValueError('The exact parent independent evidence is incomplete: '+name)
    manifest = json.loads((parent/'manifest.json').read_text())['files']
    if full_inventory:
        for name, pin in manifest.items():
            if sha(parent/name) != pin:
                raise ValueError('Sealed parent inventory changed: '+name)
    sources = json.loads((parent/'sources.json').read_text())
    for name, pin in sources.items():
        if sha(REPO/name) != pin or sha(parent/'source'/name) != pin:
            raise ValueError('Held parent source changed: '+name)
    for field in ('parameters', 'ligand_parameters', 'common_signal', 'diffusivity', 'division_fractions'):
        if cfg[field] != json.loads((parent/'registration.json').read_text())[field]:
            raise ValueError('Parent kinetics/transport must remain fixed: '+field)
    return manifest


def assert_frozen(root):
    root = Path(root)
    for name, pin in json.loads((root/'sources.json').read_text()).items():
        for base in (REPO, root/'source'):
            if sha(base/name) != pin:
                raise ValueError('Frozen source changed: '+str(base/name))
    cfg = json.loads((root/'registration.json').read_text())
    protocol = cfg.get('registration_paths', {}).get('protocol', PROTOCOL)
    if sha(root/'registration.json') != sha(root/'source'/protocol):
        raise ValueError('Registration differs from the frozen actual source')


def key(task):
    return tuple(task[name] for name in FIELDS)


def case_key(task):
    return f"{task['panel']}-{task['context']}-r{task['source_clock']}-p{task['pi']:02d}-{task['origin']}-{task['arm']}-{task['solver']}"


def tasks(cfg, reverse_targets):
    rows = []
    for context in cfg['contexts']:
      for ri in cfg['source_clocks']:
       for pi in cfg['preparations']:
        for solver in cfg['solvers']:
         for receiver in cfg['replay']['receiver_states']:
          for donor in cfg['replay']['donor_states']:
           rows.append(dict(panel='replay', test='replay', context=context, source_clock=ri, pi=pi,
                origin=receiver, arm=donor, receiver_origin=receiver, donor_origin=donor, solver=solver))
         if pi in cfg['inheritance']['preparations']:
          for origin in cfg['inheritance']['origins']:
           for arm in cfg['inheritance']['arms']:
            rows.append(dict(panel='inheritance', test='inheritance', context=context, source_clock=ri, pi=pi,
                             origin=origin, arm=arm, solver=solver))
         for cue in cfg['reverse']['cues']:
          rows.append(dict(panel='reverse', test='reverse', context=context, source_clock=ri, pi=pi,
              origin='none', arm=cue, cue=cue, solver=solver, target_parent=int(reverse_targets[context][pi])))
    for task in rows: task['key'] = case_key(task)
    if len(rows) != cfg['maximum_case_paths'] or len({key(row) for row in rows}) != len(rows):
        raise ValueError('Bounded factorial coverage or unique task identifiers differ')
    for panel in ('replay', 'inheritance', 'reverse'):
        if sum(row['panel'] == panel for row in rows) != cfg[panel]['paths']:
            raise ValueError('Panel factorial coverage differs: '+panel)
    return rows


@lru_cache(maxsize=1)
def _parent_index(parent):
    parent = Path(parent)
    index = json.loads((parent/'case_index.json').read_text())
    out = {}
    manifest = json.loads((parent/'manifest.json').read_text())['files']
    for row in index:
        if row['population'] != 'growing': continue
        k = (row['context'], row['source_clock'], row['pi'], row['cue'], row['solver'])
        if k in out or manifest.get(row['file']) != row['sha256']:
            raise ValueError('Duplicate or unsealed parent case')
        out[k] = row
    return out, manifest


@lru_cache(maxsize=2)
def _cached_case(path, pin):
    if sha(path) != pin: raise ValueError('Immutable parent case changed: '+str(path))
    return load(path)


@lru_cache(maxsize=1)
def _cached_prefix(path, pin):
    if sha(path) != pin: raise ValueError('Immutable parent prefix changed: '+str(path))
    return load(path)


def parent_case(cfg, task, origin):
    parent = Path(cfg['parent']['root']); index, _ = _parent_index(str(parent))
    row = index[(task['context'], task['source_clock'], task['pi'], origin, task['solver'])]
    return _cached_case(str(parent/row['file']), row['sha256']), row


def parent_prefix(cfg, context):
    parent = Path(cfg['parent']['root']); _, manifest = _parent_index(str(parent))
    filename = f'prefix-{context}-growing.npz'
    return _cached_prefix(str(parent/filename), manifest[filename])


def select_reverse_targets(cfg):
    from benchmarks.stage_response.identity_next_readouts import bands
    targets = {}
    for context in cfg['contexts']:
        data = parent_prefix(cfg, context)
        codes = bands(cfg, data['window_GN'])
        # Shape is source-clock, window, condition, preparation, current cell.
        eligible = (codes[:, :, 0] == 0).all(axis=(0, 1))
        if eligible.shape[0] != len(cfg['preparations']):
            raise ValueError('Every original preparation must remain in the reverse assay')
        targets[context] = np.array([int(np.flatnonzero(row)[0]) if row.any() else -1 for row in eligible])
    return targets


def worker_init(gib):
    global _THREAD_LIMIT
    for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMBA_NUM_THREADS'):
        os.environ[name] = '1'
    from threadpoolctl import threadpool_limits
    _THREAD_LIMIT = threadpool_limits(limits=1)
    cap = int(gib*1024**3); _, hard = resource.getrlimit(resource.RLIMIT_AS)
    resource.setrlimit(resource.RLIMIT_AS, (cap if hard == resource.RLIM_INFINITY else min(cap, hard), hard))


def _phase_meta(data, prefix):
    return {name[len(prefix):]: value for name, value in data.items()
            if name.startswith(prefix) and (name[len(prefix):] in held.META_KEYS
                or name[len(prefix):] in ('challenge_parent_index', 'replay_index')
                or kernel._amount_key(name[len(prefix):]))}


def check_row(name, value, limit=0.):
    value = float(value)
    return dict(name=name, value=value, limit=float(limit), passed=bool(np.isfinite(value) and value <= limit))


def case_checks(cfg, task, data, diagnostics):
    """Physical, amount, observation and accepted-state gates for each path."""
    gates = []; label = task['key']; lim = cfg['limits']
    for row in diagnostics['segments']:
        gates.append(check_row(label+f"/phase{row['phase']}/complete", not (row['success'] and row['reached_end'])))
    phases = range(len(diagnostics['segments']))
    for stem in ('', 'd_'):
      for phase in phases:
        p = f'{stem}phase{phase}_'
        if p+'state' not in data: continue
        meta = _phase_meta(data, p); n = len(meta['capacities'])
        for field in ('state', 'internal_state'):
            z = np.asarray(data[p+field]); kernel.validate_checkpoint(z[0], meta)
            gene, ligand = held.balance_residuals(z, meta)
            P, D = z[:, 7*n:10*n].reshape(-1, n, 3), z[:, 10*n:13*n].reshape(-1, n, 3)
            gs = np.maximum.reduce([np.broadcast_to(abs(meta['GNR_origin']), P.shape), abs(P), abs(D), np.full_like(P, 1e-300)])
            FP, FD = z[:, 13*n:14*n], z[:, 14*n:15*n]
            fs = np.maximum.reduce([np.broadcast_to(abs(meta['F_origin']), FP.shape), abs(FP), abs(FD), np.full_like(FP, 1e-300)])
            gates.extend([check_row(f'{label}/{p}{field}/finite', not np.isfinite(z).all()),
                check_row(f'{label}/{p}{field}/gene_budget', abs(gene/gs).max(), lim['relative_gene_budget']),
                check_row(f'{label}/{p}{field}/ligand_budget', abs(ligand/fs).max(), lim['relative_ligand_budget']),
                check_row(f'{label}/{p}{field}/transport_sum', abs(z[:, 15*n:16*n].sum(-1)).max(), lim['transport_sum']),
                check_row(f'{label}/{p}{field}/physical', max(0., -float(z[:, :5*n].min()), float(z[:, :4*n].reshape(-1, n, 4)[:, :, 3].max()-1)), lim['physical_box'])])
        gates.append(check_row(label+'/'+p+'accepted_sample_endpoint', not np.array_equal(data[p+'state'][-1], data[p+'internal_state'][-1])))
    for wi in range(len(data['readout_times'])):
        p = f'w{wi}_'; phase = int(data[p+'phase_index']); pp = f'phase{phase}_'
        z, times = data[pp+'state'], data[pp+'times']; n = len(data[p+'capacities'])
        hi = round((float(data[p+'time'])-times[0])/cfg['sample_interval'])
        lo = hi-round(cfg['readout_window']/cfg['sample_interval'])
        expected = ((z[hi, 5*n:7*n]-z[lo, 5*n:7*n])/cfg['readout_window']).reshape(n, 2)
        gates.append(check_row(label+f'/window{wi}', abs(expected-data[p+'GN']).max(), lim['window_reconstruction']))
    return gates


def case_worker(cfg, root, task):
    root = Path(root); started = time.perf_counter(); panel = task['panel']
    common = dict(context=task['context'], solver=task['solver'],
                  sample_interval=cfg['sample_interval'], readout_window=cfg['readout_window'],
                  probe=(task['source_clock'] == 0 and task['pi'] == 0))
    spec = cfg[panel]; parents = []
    if panel in ('replay', 'inheritance'):
        values, receipt = parent_case(cfg, task, task['origin']); parents.append(receipt)
        source = kernel.checkpoint_from_case(values, spec['start'])
        target = int(values['target_parent']); donor = None
        if panel == 'replay':
            donor_values, donor_receipt = parent_case(cfg, task, task['donor_origin'])
            parents.append(donor_receipt); donor = kernel.checkpoint_from_case(donor_values, spec['start'])
            kwargs = dict(donor=donor)
        else:
            kwargs = dict(division_times=[] if task['arm'] == 'native_no_birth' else [spec['birth']],
                          marker_times=[200., 225.], donor=source if task['arm'] == 'replayed_birth' else None)
        target_task = dict(task, target_parent=target)
    else:
        old = prefix.checkpoint(parent_prefix(cfg, task['context']), task['source_clock'], task['pi'])
        state, meta = held.checkpoint(old)
        source = dict(time=100., state=state, accepted_state=state.copy(), meta=meta)
        target = int(task['target_parent']); target_task = dict(task)
        kwargs = dict(division_times=[spec['birth']], marker_times=[125., 150.],
                      cue_interval=spec['pulse_interval'] if task['cue'] == 'pulse' else None,
                      cue_factor=spec['cue_factor'], cue_offset=spec['cue_offset'])
    data, diagnostics = kernel.solve_extension(cfg, source, segments=spec['segments'],
        readout_times=spec['readout_times'], target_parent=target, **common, **kwargs)
    checks = case_checks(cfg, target_task, data, diagnostics)
    filename = 'cases/'+task['key']+'.npz'; path = root/filename
    with path.open('xb') as stream: np.savez_compressed(stream, **data)
    receipt = dict(target_task, file=filename, sha256=sha(path), seconds=time.perf_counter()-started,
                   numerical_pass=all(row['passed'] for row in checks), checks=checks,
                   parents=[dict(file=row['file'], sha256=row['sha256']) for row in parents], **diagnostics)
    write(root/'case_receipts'/f"{task['key']}.json", receipt)
    return receipt


class SavedCases:
    """An index and streaming accessor, never an in-memory ensemble of paths."""
    def __init__(self, root, receipts):
        self.root, self.receipts = Path(root), list(receipts)
        self.paths = {key(row): row['file'] for row in self.receipts}
        if len(self.paths) != len(self.receipts): raise ValueError('Duplicate saved case keys')
    def __getitem__(self, item): return load(self.root/self.paths[item])
    def load_row(self, row): return load(self.root/row['file'])
    def items(self):
        for item in self.paths: yield item, self[item]


def solver_checks(cfg, cases):
    gates = []; B = production_bounds(cfg['parameters']); lim = cfg['limits']
    for row in cases.receipts:
        if row['solver'] != 'BDF': continue
        otherkey = list(key(row)); otherkey[-1] = 'Radau'
        first, second = cases.load_row(row), cases[tuple(otherkey)]
        for stem in ('', 'd_'):
          for phase in range(len(row['segments'])):
            p = f'{stem}phase{phase}_'
            if p+'state' not in first: continue
            n = len(first[p+'capacities']); scale = np.r_[np.tile(B, n), np.full(n, cfg['initial_ligand'])]
            gates.append(check_row(row['key']+'/'+p+'solver_path', abs((first[p+'state'][:, :5*n]-second[p+'state'][:, :5*n])/scale).max(), lim['solver_path']))
        for wi in range(len(first['readout_times'])):
            p = f'w{wi}_'
            gates.append(check_row(row['key']+f'/window{wi}/solver', abs((first[p+'GN']-second[p+'GN'])/B[:2]).max(), lim['solver_window']))
    return gates


def stop_failed_pool(pool, futures):
    """Cancel queued work and stop this producer's own in-flight children.

    Python<3.14 lacks the public ``terminate_workers`` method. Its owned
    multiprocessing.Process objects provide the fallback; this never searches
    for or terminates any unrelated simulation process.
    """
    for future in futures: future.cancel()
    if hasattr(pool, 'terminate_workers'):
        pool.terminate_workers()
    else:
        for process in list((getattr(pool, '_processes', None) or {}).values()):
            if process.is_alive(): process.terminate()
        pool.shutdown(wait=True, cancel_futures=True)


def produce(cfg, root, progress=None):
    validate(cfg); root = Path(root); started = time.perf_counter(); receipts = []
    (root/'cases').mkdir(exist_ok=False); (root/'case_receipts').mkdir(exist_ok=False)
    targets = select_reverse_targets(cfg)
    with (root/'reverse_targets100.npz').open('xb') as stream: np.savez_compressed(stream, **targets)
    todo = tasks(cfg, targets); write(root/'tasks.json', todo)
    def notify(phase, complete=False):
        state = dict(phase=phase, completed=len(receipts), total=len(todo), complete=complete,
                     elapsed_seconds=time.perf_counter()-started)
        write(root/'progress.json', state)
        if progress: progress(state)
    notify('adaptive_cases')
    pool = ProcessPoolExecutor(max_workers=cfg['workers'], mp_context=get_context('spawn'),
            initializer=worker_init, initargs=(cfg['resources']['address_space_per_worker_gib'],))
    futures = []
    try:
        futures = [pool.submit(case_worker, cfg, str(root), task) for task in todo]
        for future in as_completed(futures):
            receipts.append(future.result()); notify('adaptive_cases')
    except Exception:
        stop_failed_pool(pool, futures)
        write(root/'case_index_partial.json', sorted(receipts, key=key)); notify('failed')
        raise
    else:
        pool.shutdown(wait=True)
    receipts.sort(key=key); write(root/'case_index.json', receipts)
    cases = SavedCases(root, receipts)
    gates = [check for receipt in receipts for check in receipt['checks']]
    gates.extend(solver_checks(cfg, cases))
    from benchmarks.stage_response.identity_next_readouts import summarize
    observations = summarize(cfg, receipts, cases.load_row)
    gates.append(check_row('selected_outcome_disagreements', len(observations['selected_outcome_disagreements']), cfg['limits']['target_decision_disagreements']))
    result = dict(version=cfg['version'], complete=True, numerical_pass=all(row['passed'] for row in gates),
                  suffix_cases=len(receipts), segments=sum(len(row['segments']) for row in receipts),
                  panel_paths={panel: sum(row['panel'] == panel for row in receipts) for panel in ('replay', 'inheritance', 'reverse')},
                  preparations=len(cfg['preparations']), new_formation_trajectories=0,
                  new_independent_preparations=0, new_developmental_histories=0,
                  elapsed_seconds=time.perf_counter()-started, checks=gates, **observations)
    if result['segments'] != 2496:
        raise ValueError('Registered2496 segment bound differs')
    write(root/'result.json', result); notify('producer_complete', True)
    return result


def run(protocol, root):
    protocol, root = Path(protocol), Path(root)
    cfg = json.loads(protocol.read_text()); validate(cfg)
    paths = cfg.get('registration_paths', dict(protocol=PROTOCOL, precheck=PRECHECK, method=METHOD))
    if set(paths) != {'protocol', 'precheck', 'method'} or protocol.resolve() != (REPO/paths['protocol']).resolve():
        raise ValueError('Actual registered protocol/method/precheck paths required')
    precheck = json.loads((REPO/paths['precheck']).read_text())
    if not precheck.get('passed') or precheck['protocol_sha256'] != sha(protocol):
        raise ValueError('An exact-protocol passing source-only receipt is required')
    for name, pin in precheck['scientific_source_hashes'].items():
        if sha(REPO/name) != pin: raise ValueError('Source changed since precheck: '+name)
    assert_parent(cfg, full_inventory=True)
    for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMBA_NUM_THREADS'):
        os.environ[name] = '1'
    root.mkdir(parents=True, exist_ok=False)
    shutil.copyfile(protocol, root/'registration.json')
    shutil.copyfile(REPO/paths['precheck'], root/'precheck.json')
    write(root/'sources.json', snapshot_sources([REPO/name for name in source_names(cfg=cfg, **paths)], REPO, root/'source'))
    import scipy
    write(root/'provenance.json', dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
        platform=platform.platform(), workers=cfg['workers'], per_worker_address_space_gib=8,
        threads={name: os.environ.get(name) for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMBA_NUM_THREADS')},
        start='Only exact accepted checkpoints and immutable stochastic prefixes from the sealed independent cohort.',
        new_formation_trajectories=0, new_independent_preparations=0, new_developmental_histories=0))
    assert_frozen(root)
    try:
        result = produce(cfg, root); assert_frozen(root); assert_parent(cfg, full_inventory=True)
    except Exception as error:
        write(root/'failure.json', dict(error=repr(error), traceback=traceback.format_exc()))
        write(root/'result.json', dict(complete=False, numerical_pass=False, error=repr(error)))
        write(root/'progress.json', dict(phase='failed', complete=False, numerical_pass=False, error=repr(error)))
        raise
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protocol', default=str(REPO/PROTOCOL)); parser.add_argument('--output', required=True)
    args = parser.parse_args()
    result = run(args.protocol, args.output)
    print(json.dumps({name: result[name] for name in ('version', 'complete', 'numerical_pass', 'suffix_cases', 'segments', 'elapsed_seconds')}))
