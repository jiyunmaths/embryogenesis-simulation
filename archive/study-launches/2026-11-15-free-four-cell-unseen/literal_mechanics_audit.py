"""Post-result supplemental independent saved-frame and mesh-work audit.

Runs no physical dynamics. The original panel's two superseded observables and
unamended work check remain visible, as do the amended checks. Internal-step
work uses archived dissipation because internal vertex states were not saved.
"""
from __future__ import annotations
import argparse
import copy
import hashlib
import importlib.util
import json
import os
import resource
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import shutil
import sys
import tempfile
import time

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-four-cell-full-clock-refinement-v1/source')
PARENT_PROTOCOL = SOURCE.parent/'protocol.json'
NAMES = ('audit_free_complex_clock_refinement.py', 'free_complex_independent_panel.py',
         'free_complex_independent_pair_compare.py', 'free_complex_independent_reader.py',
         'free_complex_mesh_independent.py', 'vertex_doublet_independent_equations.py')
CASES = tuple(f'n{n}_{clock}' for n in (6, 9, 12) for clock in ('base', 'refined'))


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def json_default(value):
    if isinstance(value, np.ndarray): return value.tolist()
    if isinstance(value, np.generic): return value.item()
    raise TypeError(type(value).__name__)


def adapted_config(parent, unseen):
    """Keep all parent thresholds, replacing only explicitly registered physics."""
    cfg = copy.deepcopy(parent['config'])
    p = cfg['registered_protocol']['physics']
    prep, r = unseen['preparation'], unseen['preparation']['reference']
    p.update(gamma_contact=prep['gamma_contact'], q_target=prep['q_reference'],
             reference_sphere_radius=r['radius'], reference_free_area_each=r['free_area_per_cell'],
             reference_interface_area_each=r['interface_area_per_pair'], reference_energy=r['total_energy'],
             reference_pressure=r['common_pressure'], reference_young_angle='2*acos(0.5)')
    return cfg


def verify_spec(unseen, spec):
    n, k = int(spec['subdivisions']), int(spec['clock_index'])
    if n not in unseen['subdivisions'] or k not in (0, 1): raise ValueError('unexpected case spec')
    label = 'base' if k == 0 else 'refined'
    if spec['case_id'] != f'n{n}_{label}' or spec['dt'] != unseen['requested_caps'][str(n)][k] or spec['energy_fraction'] != unseen['energy_fractions'][k]:
        raise ValueError('case spec conflicts with unseen registration')


def pin_manifest(root):
    root = Path(root)
    paths = [HERE/'literal_mechanics_audit.py', HERE/'test_literal_mechanics_audit.py', PARENT_PROTOCOL,
             *[SOURCE/name for name in NAMES], root/'registration.json', root/'resolved_config.json', root/'result.json']
    for case in CASES:
        npz = root/'cases'/f'{case}.npz'
        journal = root/'cases'/f'{case}_journal'/'maps'
        index = journal/'index.jsonl'
        rows = [json.loads(line) for line in index.read_text().splitlines()]
        with np.load(npz, allow_pickle=False) as data:
            if not bool(data['complete']) or int(data['accepted_maps']) != len(rows):
                raise ValueError('incomplete case or missing map rows: '+case)
        paths += [npz, index]
        for i, row in enumerate(rows):
            if row['map_index'] != i or row['filename'] != f'map_{i:06d}.npz': raise ValueError('unexpected map index')
            file = journal/row['filename']
            if sha(file) != row['sha256']: raise ValueError('map does not match journal hash')
            paths.append(file)
    if len(set(map(str, paths))) != len(paths): raise ValueError('duplicate input pins')
    return {str(path): sha(path) for path in paths}


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


def worker(root, output, cfg, spec, source_hashes):
    root, output = Path(root), Path(output)
    resource.setrlimit(resource.RLIMIT_AS, (4*1024**3, 4*1024**3))
    case = spec['case_id']
    started = time.monotonic()
    with tempfile.TemporaryDirectory(prefix='unseen-literal-audit-') as temp:
        view = Path(temp)
        source = view/'source'
        source.mkdir()
        for name in NAMES:
            src = SOURCE/name
            if sha(src) != source_hashes[str(src)]: raise ValueError('source hash changed before worker')
            shutil.copy2(src, source/name)
            if sha(source/name) != source_hashes[str(src)]: raise ValueError('source view copy mismatch')
        (view/'analysis').mkdir()
        (view/'analysis'/'cases').symlink_to(root/'cases', target_is_directory=True)
        attempt = view/'independent-output'
        (attempt/'results').mkdir(parents=True)
        auditor = load(source/'audit_free_complex_clock_refinement.py', '_unseen_literal_auditor')
        panel = auditor.literal_panel(view)
        reader = auditor.load_sibling(source/'free_complex_mesh_independent.py', '_unseen_mesh_reader')
        with np.load(root/'cases'/f'{case}.npz', allow_pickle=False) as data:
            original = panel.audit_case(data, spec, cfg['registered_protocol'])
            mesh = auditor.map_audit(view, case, data, cfg, reader, attempt)
        # Preserve original check and complete field names; do not alter original verdict.
        revised = dict(original['checks'])
        revised['whole_energy_accounting'] = mesh['trace_and_budget']['checks']['physical_work_budget']
        copied_maps = output/f'{case}_maps.jsonl'
        with copied_maps.open('x') as out, (attempt/'results'/f'{case}_maps.jsonl').open() as src:
            shutil.copyfileobj(src, out)
        value = {'case': case, 'original': original, 'mesh_audit': mesh,
                 'amended_original_checks': revised,
                 'superseded_original_gates': ['raw_facet_rim_force_rms_over_gamma_medium', 'late_rms_speed'],
                 'amended_work_replaces_original': 'whole_energy_accounting',
                 'unamended_work_check_preserved': original['checks']['whole_energy_accounting'],
                 'map_details': copied_maps.name, 'map_details_sha256': sha(copied_maps),
                 'internal_work_source': 'archived accepted-step dt and dissipation; internal vertices were not saved',
                 'worker_wall_seconds': time.monotonic()-started}
        file = output/f'{case}.json'
        with file.open('x') as out: json.dump(value, out, default=json_default, indent=1, allow_nan=False); out.write('\n')
        return {'case': case, 'sha256': sha(file), 'mesh_passed': mesh['passed'],
                'original_failed': [k for k, v in original['checks'].items() if not v],
                'amended_failed': [k for k, v in revised.items() if not v],
                'worker_seconds': value['worker_wall_seconds']}


def run(root, output, workers):
    root, output = Path(root).resolve(), Path(output).resolve()
    start = time.monotonic()
    pins = pin_manifest(root)
    unseen = json.loads((root/'registration.json').read_text())
    parent = json.loads(PARENT_PROTOCOL.read_text())
    producer = json.loads((root/'result.json').read_text())
    if producer['registration_sha256'] != pins[str(root/'registration.json')]:
        raise ValueError('unseen registration is not the producer-registered document')
    if unseen['frozen_inputs'][str(PARENT_PROTOCOL)] != pins[str(PARENT_PROTOCOL)]:
        raise ValueError('parent protocol differs from the unseen pinned input')
    for name in NAMES:
        if parent['source_sha256'][name] != pins[str(SOURCE/name)]:
            raise ValueError('independent reader differs from frozen parent source: '+name)
    records = producer['harness_summary']['cases']
    specs = {r['spec']['case_id']: r['spec'] for r in records}
    if set(specs) != set(CASES) or len(records) != 6: raise ValueError('unexpected case set')
    for spec in specs.values(): verify_spec(unseen, spec)
    cfg = adapted_config(parent, unseen)
    output.mkdir(parents=True, exist_ok=False)
    (output/'pins_before.json').write_text(json.dumps(pins, indent=1)+'\n')
    results, errors = [], []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futures = {pool.submit(worker, str(root), str(output), cfg, specs[c], pins): c for c in reversed(CASES)}
        for future in as_completed(futures):
            try: results.append(future.result())
            except Exception as exc: errors.append({'case': futures[future], 'error': repr(exc)})
    after = pin_manifest(root)
    receipt = {'version': 'unseen-post-result-literal-mechanics-audit-v1', 'post_result': True,
       'scope': 'Supplementary independent saved-frame force, volume, geometry and all map/work validation; does not change registered panel verdict.',
       'completed_all_six': len(results) == 6 and not errors, 'results': sorted(results, key=lambda x:x['case']),
       'errors': errors, 'pins_unchanged': pins == after, 'pins_before_sha256': sha(output/'pins_before.json'),
       'accepted_mesh_maps_audited': 32 if len(results) == 6 and not errors else None,
       'limitations': ['Internal-step dissipation is the archived diagnostic; internal vertices were not saved.',
                       'Physical mesh embedding is checked only at saved samples/maps.',
                       'Original raw-rim, full-speed and unamended work checks are retained verbatim.',
                       'No new dynamics or physical equilibrium roots were computed.'],
       'wall_seconds': time.monotonic()-start, 'registered_qualification_changed': False}
    (output/'receipt.json').write_text(json.dumps(receipt, indent=1, allow_nan=False)+'\n')
    print(json.dumps(receipt, indent=1), flush=True)
    if errors or pins != after: raise RuntimeError('Literal audit incomplete or inputs changed')


if __name__ == '__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--root', required=True);ap.add_argument('--output', required=True)
    ap.add_argument('--workers', type=int, default=4)
    args=ap.parse_args()
    if not 1 <= args.workers <= 4: ap.error('workers must be 1..4')
    run(args.root,args.output,args.workers)
