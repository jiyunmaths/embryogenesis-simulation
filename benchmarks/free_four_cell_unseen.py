"""Prospective free four-cell panel on an unseen preparation, with corrected rim and settling gates.

python -m benchmarks.free_four_cell_unseen --protocol docs/free_four_cell_unseen_protocol.json --output <new dir>

Physics, mesh maps, storage and every original case/pair/mesh check come from
the frozen full-clock harness, loaded from its archive and pinned by hash. Two
substitutions are declared: the qualified exact-clock stream, and a new
preparation (q=0.5 tensions, a different initial distortion). Two gates are
replaced prospectively (raw facet rim -> quadratic rim; full late speed ->
speed with reparameterization removed); the originals are still reported.
"""
from __future__ import annotations
import argparse, copy, hashlib, importlib.util, json, math, shutil, sys, time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
REPLACED = {'raw_facet_rim_force_rms_scaled': 'quadratic_rim', 'late_rms_speed_scaled': 'remaining_speed'}


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as stream:
        for block in iter(lambda: stream.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def load(path, name):
    if name not in sys.modules:
        spec = importlib.util.spec_from_file_location(name, path)
        module = importlib.util.module_from_spec(spec)
        sys.modules[name] = module
        spec.loader.exec_module(module)
    return sys.modules[name]


def jsonable(value):
    if isinstance(value, dict):
        return {(k if isinstance(k, str) else str(k)): jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [jsonable(v) for v in value]
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, (np.floating, np.integer, np.bool_)):
        return value.item()
    return value


def build_config(protocol):
    parent = json.loads((Path(protocol['parent_root'])/'protocol.json').read_text())['config']
    cfg = copy.deepcopy({k: v for k, v in parent.items() if k != 'clock_refinement'})
    prep = protocol['preparation']
    cfg['parameters'].update(gamma_contact=prep['gamma_contact'], q_init=prep['q_init'], q_reference=prep['q_reference'])
    cfg['unseen_preparation'] = prep
    cfg['scope'] = protocol['scope']
    return cfg


def specs(protocol):
    caps = protocol['requested_caps']
    fractions = protocol['energy_fractions']
    return [dict(case_id=f'n{n}_{label}', mesh_index=i, subdivisions=n, clock_index=k, dt=caps[str(n)][k], energy_fraction=fractions[k])
            for i, n in enumerate(protocol['subdivisions']) for k, label in enumerate(('base', 'refined'))]


def prepare_unseen(module, cfg, spec):
    """Same construction as the frozen harness, with the declared pair, sign and direction."""
    p, prep = cfg['parameters'], cfg['unseen_preparation']
    model = module.SharedVertexComplex.tetrahedral(spec['subdivisions'], cell_volume=p['cell_volume'], q=p['q_init'],
        gamma_medium=p['gamma_medium'], gamma_contact=p['gamma_contact'], mobility=p['mobility'],
        energy_fraction=spec['energy_fraction'], **cfg['solver'])
    y = model.initial_vertices
    reference = module.tetrahedral_reference(p['q_reference'], p['cell_volume'], p['gamma_medium'])
    L = model.reference_length
    a, b = prep['interface_pair']
    normal = module._TETRA[b]-module._TETRA[a]; normal /= np.linalg.norm(normal)
    direction = module._TETRA[a]+module._TETRA[b]; direction /= np.linalg.norm(direction)
    center = prep['interface_center_radius_scaled']*reference['radius']*direction
    displacement = prep['interface_shift_scaled']*L*np.exp(-np.sum((y-center)**2, axis=1)/(prep['interface_width_scaled']*L)**2)[:, None]*normal
    displacement += prep['central_shift_scaled']*L*np.exp(-np.sum(y*y, axis=1)/(prep['central_width_scaled']*L)**2)[:, None]*np.asarray(prep['central_direction'])
    initial, retraction = model.perturb_vertices(prep['affine_epsilon'], displacement)
    return model, initial, dict(retraction=retraction, displacement_evaluated_on_unperturbed_vertices=True,
        operation_order='affine transform, add precomputed smooth displacement, volume-only retraction', preparation=prep)


def worker(args):
    folder, cfg, spec, parent_source, clock_source = args
    sys.path.insert(0, str(clock_source))
    H = load(Path(parent_source)/'run_free_complex_mesh_qualification_v2.py', '_unseen_frozen_harness')
    stream = load(Path(clock_source)/'candidate_stream.py', '_unseen_exact_clock_stream')
    H.prepare = prepare_unseen
    H.load_storage = lambda source: stream
    return H.execute_case(folder, cfg, spec, str(parent_source))


def embedding(vertices, faces):
    from embryo.vertex_intersection import ExactTriangleIntersector
    lo, hi = vertices[faces].min(1), vertices[faces].max(1)
    i, j = np.triu_indices(len(faces), 1)
    keep = np.all((lo[i] <= hi[j]) & (lo[j] <= hi[i]), axis=1)
    return len(ExactTriangleIntersector(vertices, faces).nonlocal_pairs(np.column_stack((i[keep], j[keep]))))


def corrected(args):
    """Replacement gates, exact embedding, exact clock sum and a reduced independent reconstruction."""
    from embryo import rim_force_balance as R
    path, protocol = args
    rules = protocol['replacement_gates']
    with np.load(path, allow_pickle=False) as raw:
        if not bool(raw['complete']):
            return dict(complete=False)
        times, states = raw['times'], raw['vertices']
        cells = [raw[f'cell_faces_{i}'] for i in range(4)]
        gm, gc, mob, L = (float(raw[k]) for k in ('gamma_medium', 'gamma_contact', 'mobility', 'reference_length'))
        targets = raw['target_volumes']
        energy, volumes, dts = raw['sample_energy'], raw['sample_volumes'], raw['diag__accepted_dt']
        maps = int(raw['accepted_maps'])
    patches = R.topology(cells)
    classes = R.classify(patches, states.shape[1])
    faces = np.vstack(list(patches.values()))
    late = np.flatnonzero(times >= protocol['late_window'][0])
    quad, one, disc, remaining, full = [], [], [], [], []
    for i in late:
        s = R.snapshot(states[i], cells, gm, gc, mob, L, protocol['quadratic_ring_depth'])
        quad.append(s['quadratic_rim_rms_max']); one.append(s['one_facet_rim_rms_max']); disc.append(s['discrete_rim_force_max'])
        remaining.append(s['remaining_rms_speed_over_L']); full.append(s['rms_speed_over_L'])
    recon_energy, recon_volume = [], []
    for k, x in enumerate(states):
        f = R.constrained_force(x, cells, patches, gm, gc)
        recon_energy.append(abs(f['energy']-energy[k])/energy[k])
        recon_volume.append(float(np.max(abs(f['volumes']-volumes[k])/targets)))
    nonlocal_counts = [embedding(x, faces) for x in states]
    exact = sum((Fraction(float(h)) for h in dts), Fraction(0))
    return dict(complete=True, late_times=times[late], quadratic=quad, one_facet=one, discrete=disc, remaining=remaining, full=full,
        quadratic_max=max(quad), remaining_max=max(remaining), discrete_max=max(disc),
        exact_interval_sum_error=float(exact-Fraction(protocol['horizon'])), accepted_maps=maps,
        frames_checked=len(states), nonlocal_total=int(sum(nonlocal_counts)), nonlocal_frames=int(sum(c > 0 for c in nonlocal_counts)),
        reconstruction_energy_relative_max=max(recon_energy), reconstruction_volume_relative_max=max(recon_volume))


def judge(protocol, summary, extra):
    """Registered joint decision (pure function, tested)."""
    rules = protocol['replacement_gates']
    cases = {r['spec']['case_id']: r for r in summary['cases']}
    per_case = {}
    for spec in specs(protocol):
        cid, n = spec['case_id'], str(spec['subdivisions'])
        r, e = cases.get(cid, {}), extra.get(cid, {})
        original = r.get('checks') or {}
        kept = {k: v for k, v in original.items() if k not in REPLACED}
        replacement = dict(
            quadratic_rim=bool(e.get('complete') and e['quadratic_max'] <= rules['quadratic_rim_limits'][n]),
            remaining_speed=bool(e.get('complete') and e['remaining_max'] <= rules['remaining_speed_max']),
            exact_embedding=bool(e.get('complete') and e['nonlocal_total'] == 0),
            exact_clock=bool(e.get('complete') and abs(e['exact_interval_sum_error']) <= rules['exact_clock_absolute']),
            reconstruction=bool(e.get('complete') and e['reconstruction_energy_relative_max'] <= rules['reconstruction_relative']
                                and e['reconstruction_volume_relative_max'] <= rules['reconstruction_relative']))
        per_case[cid] = dict(complete=bool(r.get('trajectory_complete')) and r.get('operational_error') is None,
            kept_original=all(kept.values()) if kept else False, failed_kept=[k for k, v in kept.items() if not v],
            replaced_original={k: original.get(k) for k in REPLACED}, replacement=replacement,
            passed=bool(kept) and all(kept.values()) and all(replacement.values()))
    refined = [extra.get(f'n{n}_refined', {}) for n in protocol['subdivisions']]
    quad_trend = all(x.get('complete') for x in refined) and refined[0]['quadratic_max'] > refined[1]['quadratic_max'] > refined[2]['quadratic_max']
    paired = all(p.get('passed') for p in summary['paired_clock_checks'])
    mesh = bool(summary['mesh_checks']) and all(summary['mesh_checks'].values())
    qualified = all(c['passed'] for c in per_case.values()) and paired and mesh and quad_trend
    return dict(per_case=per_case, paired_clock_passed=paired, failed_paired=[p['subdivisions'] for p in summary['paired_clock_checks'] if not p.get('passed')],
        mesh_checks_passed=mesh, failed_mesh=[k for k, v in summary['mesh_checks'].items() if not v],
        quadratic_trend_decreasing=bool(quad_trend), qualified=bool(qualified),
        original_gates_would_qualify=bool(summary['source_checks_passed']))


def run(protocol_path, output, workers):
    started = time.perf_counter()
    protocol_path = Path(protocol_path)
    protocol = json.loads(protocol_path.read_text())
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    for rel, digest in protocol['sources'].items():
        if sha(ROOT/rel) != digest:
            raise RuntimeError(f'Source changed after registration: {rel}')
        (output/'source'/rel).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(ROOT/rel, output/'source'/rel)
    for path, digest in protocol['frozen_inputs'].items():
        if sha(path) != digest:
            raise RuntimeError(f'Frozen input changed: {path}')
    shutil.copy2(protocol_path, output/'registration.json')
    parent_source = Path(protocol['parent_root'])/'source'
    clock_source = Path(protocol['clock_root'])/'source'
    cfg = build_config(protocol)
    (output/'resolved_config.json').write_text(json.dumps(jsonable(cfg), indent=1))
    cases = output/'cases'
    cases.mkdir()
    jobs = [(str(cases), cfg, spec, str(parent_source), str(clock_source)) for spec in specs(protocol)]
    jobs.sort(key=lambda job: -job[2]['subdivisions'])
    with ProcessPoolExecutor(workers) as pool:
        records = list(pool.map(worker, jobs))
    records.sort(key=lambda r: (r['spec']['mesh_index'], r['spec']['clock_index']))
    mechanics_seconds = time.perf_counter()-started
    sys.path.insert(0, str(clock_source))
    H = load(parent_source/'run_free_complex_mesh_qualification_v2.py', '_unseen_frozen_harness')
    summary = H.summarize(cases, cfg, records)
    with ProcessPoolExecutor(workers) as pool:
        extra = dict(zip([r['spec']['case_id'] for r in records],
            pool.map(corrected, [(str(cases/f"{r['spec']['case_id']}.npz"), protocol) for r in records])))
    decision = judge(protocol, summary, extra)
    result = dict(version=protocol['version'], registration_sha256=sha(protocol_path), decision=decision,
        harness_summary=summary, corrected=extra, mechanics_seconds=mechanics_seconds,
        elapsed_seconds=time.perf_counter()-started, new_trajectories=6, physical_preparations=1, developmental_histories=0)
    (output/'result.json').write_text(json.dumps(jsonable(result), indent=1))
    receipt = dict(result_sha256=sha(output/'result.json'), qualified=decision['qualified'],
        original_gates_would_qualify=decision['original_gates_would_qualify'], elapsed_seconds=result['elapsed_seconds'])
    (output/'receipt.json').write_text(json.dumps(receipt, indent=1))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--protocol', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    r = run(args.protocol, args.output, args.workers)
    d = r['decision']
    print(json.dumps(dict(qualified=d['qualified'], original_gates_would_qualify=d['original_gates_would_qualify'],
        failed_paired=d['failed_paired'], failed_mesh=d['failed_mesh'],
        failed_cases={k: (v['failed_kept'], [g for g, ok in v['replacement'].items() if not ok]) for k, v in d['per_case'].items() if not v['passed']},
        elapsed=r['elapsed_seconds']), indent=1))
