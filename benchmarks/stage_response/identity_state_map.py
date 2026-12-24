"""Registered fixed-kinetics state map; bounded deterministic root discovery."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import json
from multiprocessing import get_context
from pathlib import Path
import shutil
import time

import numpy as np

from benchmarks.stage_response.source_snapshot import snapshot_sources

from embryo.identity_state_map import (StateMap, endpoint_search, find_folds,
    mixture_search, partitions, single_search, uniform_modes)

REPO = Path(__file__).resolve().parents[2]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, data):
    path = Path(path)
    temporary = path.with_suffix(path.suffix+'.tmp')
    temporary.write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')
    temporary.replace(path)


def coverage(stages, tol):
    a, b = stages['primary']['roots'], stages['refinement']['roots']
    unmatched = lambda x, y: sum(not any(np.max(abs(np.array(v)-w)) < tol for w in y) for v in x)
    return dict(primary_only=unmatched(a, b), refinement_only=unmatched(b, a))


def summarize(cfg, singles, mixtures, endpoints, folds, modes):
    tol = cfg['limits']['dedup_distance']
    variants = {}
    for name in cfg['mixtures']['variants']:
        cases = [r for r in mixtures if r['variant'] == name]
        stable = [(c, r) for c in cases for r in c['roots'] if r['stability'] == 'stable' and r['distinct']]
        variants[name] = dict(cases=len(cases), roots=sum(len(c['roots']) for c in cases),
                             stable_distinct_roots=len(stable),
                             stable_distinct_count_partitions=sorted(set(tuple(c['counts']) for c, r in stable)),
                             stable_distinct_ligand_range=[min(r['ligand'] for c, r in stable), max(r['ligand'] for c, r in stable)] if stable else None,
                             coverage_disagreements=sum(any(coverage(c['stages'], tol).values()) for c in cases),
                             unresolved_seeds=sum(s['unresolved_seeds'] for c in cases for s in c['stages'].values()))
    actual = {}
    for step in cfg['actual_endpoints']['variants']:
        rows = [r for r in endpoints if r['step'] == step]
        actual[step] = dict(count=len(rows), valid_primary=sum(r['solvers']['primary']['valid'] for r in rows),
                            valid_reference=sum(r['solvers']['reference']['valid'] for r in rows),
                            nearby_primary=sum(r['solvers']['primary']['nearby'] for r in rows),
                            stable_primary=sum(r['solvers']['primary']['stability'] == 'stable' for r in rows),
                            max_residual=max(r['solvers']['primary']['residual'] for r in rows),
                            max_movement=max(r['solvers']['primary']['movement'] for r in rows),
                            max_reference_difference=max(r['reference_difference'] for r in rows))
    # Distinct endpoint states, retaining their matched graph labels and continuous separation.
    pairs = []
    lookup = {(r['step'], r['branch'], r['scale_index'], r['topology_index'], r['preparation_index']): r for r in endpoints}
    m = StateMap(cfg)
    for key, native in lookup.items():
        step, branch, li, bi, pi = key
        if branch != 0:
            continue
        restored = lookup[(step, 2, li, bi, pi)]
        a, b = native['solvers']['primary'], restored['solvers']['primary']
        gap = float(np.max(abs((np.array(a['state'])-b['state'])[:, :2]/m.B[:2])))
        pairs.append(dict(step=step, scale_index=li, topology_index=bi, preparation_index=pi,
                          same_graph=native['K'] == restored['K'], separation=gap,
                          stable_distinct=a['valid'] and b['valid'] and a['nearby'] and b['nearby'] and
                          a['stability'] == b['stability'] == 'stable' and gap >= cfg['limits']['distinct_gene_profile']))
    correspondence = []
    for key, row in lookup.items():
        if key[0] != 'h2':
            continue
        other = lookup[('h4',)+key[1:]]
        a, b = row['solvers']['primary'], other['solvers']['primary']
        B = m.network_scales(len(row['active_indices']))
        gap = float(np.max(abs(np.r_[np.array(a['state']).ravel(), a['ligand']]-np.r_[np.array(b['state']).ravel(), b['ligand']])/B))
        correspondence.append(dict(branch=key[1], scale_index=key[2], topology_index=key[3], preparation_index=key[4], root_gap=gap,
                                   stability_agrees=a['stability'] == b['stability']))
    # Checks certify accepted roots/implementations, not that every attempted seed found a root.
    checks = []
    def check(name, value, limit):
        checks.append(dict(name=name, value=float(value), limit=float(limit), passed=bool(value <= limit)))
    check('single/full_residual', max(r['residual'] for c in singles for r in c['roots']), cfg['limits']['root_residual'])
    check('mixture/reduced_residual', max(r['residual'] for c in mixtures for r in c['roots']), cfg['limits']['root_residual'])
    check('mixture/eigenmode_count', max(abs(len(r['eigenvalues'])-(4*cfg['cells']+1)) for c in mixtures for r in c['roots']), 0)
    check('fold/candidate_residual', max([r['residual'] for r in folds['roots']], default=0.), cfg['limits']['fold_residual'])
    # Endpoint nonconvergence remains a reported scientific/numerical limitation.
    for step, row in actual.items():
        check(step+'/endpoint_primary_residual', row['max_residual'], cfg['limits']['root_residual'])
        check(step+'/endpoint_reference_agreement', row['max_reference_difference'], cfg['limits']['reference_root_difference'])
    return dict(version=cfg['version'], complete=True, numerical_pass=all(c['passed'] for c in checks), checks=checks,
                single_cell=dict(points=len(singles), roots=sum(len(c['roots']) for c in singles),
                                 coverage_disagreements=sum(any(coverage(c['stages'], tol).values()) for c in singles),
                                 unresolved_seeds=sum(s['unresolved_seeds'] for c in singles for s in c['stages'].values())),
                mixtures=variants, endpoints=actual, native_restored_pairs=pairs, timestep_correspondence=correspondence,
                folds=folds['roots'], uniform=modes, new_developmental_histories=0,
                scope='Finite root search and local linear stability; no empirical calibration or autonomous identity proof.')


def run(protocol, output):
    cfg = json.loads(Path(protocol).read_text())
    parent = Path(cfg['parent']['root'])
    for name, expected in cfg['parent']['hashes'].items():
        if sha(parent/name) != expected:
            raise ValueError('Changed parent '+name)
    out = Path(output)
    out.mkdir(parents=True, exist_ok=False)
    (out/'source').mkdir()
    shutil.copyfile(protocol, out/'registration.json')
    paths = [REPO/'embryo'/s for s in ['identity_state_map.py', 'tristable.py']]
    paths += [Path(__file__), Path(__file__).with_name('identity_state_map_audit.py')]
    paths += [REPO/'tests/test_identity_state_map.py']
    paths += [Path(__file__).with_name('source_snapshot.py'), REPO/'tests/test_source_snapshot.py']
    hashes = snapshot_sources(paths, REPO, out/'source')
    write_json(out/'sources.json', hashes)
    started = time.perf_counter()
    def progress(phase, done, total):
        write_json(out/'progress.json', dict(phase=phase, done=done, total=total, complete=False, elapsed_seconds=time.perf_counter()-started))
    with ProcessPoolExecutor(max_workers=cfg['workers'], mp_context=get_context('spawn')) as pool:
        signals = cfg['single_cell']['signals']
        progress('single_cell', 0, len(signals))
        jobs = [pool.submit(single_search, cfg, S) for S in signals]
        singles = []
        for job in as_completed(jobs):
            singles.append(job.result())
            progress('single_cell', len(singles), len(jobs))
        singles.sort(key=lambda r: r['signal'])
        write_json(out/'single_cell.json', singles)
        templates = next(s['roots'] for s in singles if s['signal'] == cfg['mixtures']['template_signal'])
        cases = list(partitions(cfg['cells'], cfg['mixtures']['groups_max']))
        jobs = [pool.submit(mixture_search, cfg, variant, c, templates) for variant in cfg['mixtures']['variants'] for c in cases]
        progress('mixtures', 0, len(jobs))
        mixtures = []
        for job in as_completed(jobs):
            mixtures.append(job.result())
            progress('mixtures', len(mixtures), len(jobs))
        mixtures.sort(key=lambda r: (r['variant'], r['counts']))
        write_json(out/'mixtures.json', mixtures)
        progress('folds', 0, 1)
        folds = find_folds(cfg, singles)
        write_json(out/'folds.json', folds)
        jobs = [pool.submit(endpoint_search, cfg, step, branch, li, bi, pi)
                for step in cfg['actual_endpoints']['variants'] for branch in cfg['actual_endpoints']['branches']
                for li in range(2) for bi in range(2) for pi in range(24)]
        progress('actual_endpoints', 0, len(jobs))
        endpoints = []
        for job in as_completed(jobs):
            endpoints.append(job.result())
            progress('actual_endpoints', len(endpoints), len(jobs))
        endpoints.sort(key=lambda r: (r['step'], r['branch'], r['scale_index'], r['topology_index'], r['preparation_index']))
        write_json(out/'endpoints.json', endpoints)
    uniform = uniform_modes(cfg, next(c for c in mixtures if c['variant'] == 'reference' and c['counts'] == [cfg['cells']]))
    result = summarize(cfg, singles, mixtures, endpoints, folds, uniform)
    result.update(elapsed_seconds=time.perf_counter()-started, protocol_sha256=sha(out/'registration.json'),
                  artifact_hashes={p.name:sha(p) for p in out.glob('*.json') if p.name not in ('progress.json',)})
    write_json(out/'result.json', result)
    progress('calculation_complete_audit_pending', 1, 1)
    return result


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--protocol', default='docs/identity_state_map_protocol.json')
    p.add_argument('--output', required=True)
    args = p.parse_args()
    r = run(args.protocol, args.output)
    print(json.dumps(dict(numerical_pass=r['numerical_pass'], elapsed_seconds=r['elapsed_seconds'])))
