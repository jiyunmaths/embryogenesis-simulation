"""Registered static spatial diagnosis and one free-patch ALE candidate.

No ODE, mechanical step, physical trajectory, fit or equilibrium root is run.
Each strength acts once on an unchanged input snapshot. The archived physical
reader independently checks forces and volumes; old failed gates stay failed.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import resource
import shutil
import sys
import time

sys.dont_write_bytecode = True

for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMBA_NUM_THREADS'):
    os.environ[name] = '1'

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
from embryo import free_patch_reparameterization as method
from embryo.vertex_complex import tetrahedral_mesh

PROTOCOL = REPO/'docs/free_multicell_spatial_repair_protocol.json'


def sha(path):
    with Path(path).open('rb') as stream: return hashlib.file_digest(stream, 'sha256').hexdigest()


def clean(value):
    if isinstance(value, dict): return {str(k): clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)): return [clean(v) for v in value]
    if isinstance(value, np.ndarray): return value.tolist()
    if isinstance(value, np.generic): return value.item()
    return value


def write(path, value):
    with Path(path).open('x') as stream: json.dump(clean(value), stream, indent=2, allow_nan=False); stream.write('\n')


def pins(cfg):
    for name, expected in cfg['inputs_sha256'].items():
        if sha(name) != expected: raise ValueError('Saved input changed: '+name)
    for name, expected in cfg['repo_input_sha256'].items():
        if sha(REPO/name) != expected: raise ValueError('Original physical source changed: '+name)


def topology(reader, cells):
    result = reader.topology(cells)
    if result['errors']: raise ValueError('Malformed original topology: '+str(result['errors']))
    return result


def quality(vertices, faces):
    t = vertices[faces]; edges = np.stack((t[:, 1]-t[:, 0], t[:, 2]-t[:, 1], t[:, 0]-t[:, 2]), axis=1)
    cross = np.cross(t[:, 1]-t[:, 0], t[:, 2]-t[:, 0]); norms = np.linalg.norm(cross, axis=1)
    return float(np.min(2*np.sqrt(3)*norms/np.sum(edges*edges, axis=(1, 2))))


def motion_partition(vertices, mechanics, free, interfaces, rim):
    """Exact orthogonal frames; every unclassified/junction component is kept."""
    x = vertices; velocity = mechanics['velocity']; mass = mechanics['mass']
    quantities = defaultdict(float); handled = set()
    for kind, patches in [('free', free), ('interface', list(interfaces.values()))]:
        for faces in patches:
            interior, _, _ = method.patch_samples(faces)
            crosses = np.cross(x[faces[:, 1]]-x[faces[:, 0]], x[faces[:, 2]]-x[faces[:, 0]])
            normal = np.zeros_like(x)
            for k in range(3): np.add.at(normal, faces[:, k], crosses)
            for i in interior:
                if int(i) in handled: raise ValueError('Overlapping patch interiors')
                unit = normal[i]/np.linalg.norm(normal[i]); v = velocity[i]; vn = (v@unit)*unit
                quantities[kind+'_normal'] += mass[i]*float(vn@vn)
                vt = v-vn; quantities[kind+'_tangent'] += mass[i]*float(vt@vt); handled.add(int(i))
    for kind, edges in [('rim', rim['contact_rim_edges'])]:
        neighbors = defaultdict(set)
        for a, b in edges: neighbors[int(a)].add(int(b)); neighbors[int(b)].add(int(a))
        for i, adjacent in neighbors.items():
            if i in handled or len(adjacent) != 2: continue
            a, b = sorted(adjacent); tangent = x[a]-x[b]; tangent /= np.linalg.norm(tangent)
            vt = (velocity[i]@tangent)*tangent; vn = velocity[i]-vt
            quantities[kind+'_tangent'] += mass[i]*float(vt@vt)
            quantities[kind+'_transverse'] += mass[i]*float(vn@vn); handled.add(i)
    remaining = sorted(set(range(len(x)))-handled)
    quantities['triple_and_junction_full'] = float(np.sum(mass[remaining, None]*velocity[remaining]**2))
    total = float(np.sum(mass[:, None]*velocity**2))
    return dict(weighted_squared_speeds=dict(quantities), fractions={k: v/max(total, 1e-300) for k, v in quantities.items()},
                full_weighted_squared_speed=total, orthogonal_closure_absolute=abs(sum(quantities.values())-total),
                full_rms_speed=float(np.sqrt(total/mass.sum())))


def observe(x, cells, top, L, cfg, reader):
    eq = method.mechanics(x, cells, top['free'], top['interfaces'])
    rim = method.rim_balance(x, top['free'], top['interfaces'])
    independent, velocity = reader.mechanics(x, cells, top, detailed=True)
    pressure_gradient = eq['pressure_gradient']; residual = eq['residual']; mass = eq['mass']
    rim_ids = np.unique(rim['contact_rim_edges'])
    norm = lambda y: float(np.sqrt(np.sum(y[rim_ids]**2/mass[rim_ids, None])))
    edge_closure = float(np.max(abs(sum(rim['loads'].values())-eq['gradient'])))
    force_error = float(np.max(abs(eq['gradient']-independent['raw']['energy_gradient'])))
    volume_error = float(np.max(abs(eq['volumes']-independent['volumes'])))
    result = dict(energy=eq['energy'], volumes=eq['volumes'], pressure=eq['pressure'],
        raw_rim=rim['pairs'], maximum_raw_facet_rms=rim['maximum_raw_facet_rms'],
        minimum_quality=quality(x, top['physical']), partition=motion_partition(x, eq, top['free'], top['interfaces'], rim),
        variational_rim_dual_norm=norm(residual), rim_boundary_dual_norm=norm(rim['loads']['contact_rim']),
        interior_crease_at_rim_dual_norm=norm(rim['loads']['interior_crease']), pressure_at_rim_dual_norm=norm(pressure_gradient),
        full_surface_gradient_at_rim_dual_norm=norm(eq['gradient']),
        edge_load_gradient_closure=edge_closure, independent_force_error=force_error,
        independent_velocity_error=float(np.max(abs(eq['velocity']-velocity))), independent_volume_error=volume_error,
        maximum_volume_rate=float(np.max(abs(eq['volume_rate']))),
        dissipation_identity=abs(float(np.sum(eq['gradient']*eq['velocity']))+eq['dissipation']),
        free_areas=np.asarray([method.area_gradient(x, f)[0].sum() for f in top['free']]),
        interface_areas=np.asarray([method.area_gradient(x, f)[0].sum() for _, f in sorted(top['interfaces'].items())]))
    gates = cfg['static_gates']
    result['independent_checks_pass'] = (edge_closure <= gates['variational_edge_load_closure_absolute'] and
        force_error <= gates['independent_geometry_absolute'] and volume_error <= gates['independent_geometry_absolute'] and
        result['independent_velocity_error'] <= gates['independent_velocity_absolute'])
    return result


def derivative_checks(x, cells, top, L, cfg):
    eq = method.mechanics(x, cells, top['free'], top['interfaces']); errors = []
    for seed in [81, 82]:
        direction = np.random.default_rng(seed).normal(size=x.shape); direction /= np.linalg.norm(direction)
        epsilon = cfg['bounded_work']['directional_finite_difference_epsilon_over_L']*L
        p, m = x+epsilon*direction, x-epsilon*direction
        energy = lambda z: sum(method.area_gradient(z, f)[0].sum() for f in top['free'])+1.2*sum(method.area_gradient(z, f)[0].sum() for f in top['interfaces'].values())
        error = abs((energy(p)-energy(m))/(2*epsilon)-np.sum(eq['gradient']*direction))
        volume = max(abs((method.volume_gradient(p, f)[0]-method.volume_gradient(m, f)[0])/(2*epsilon)-np.sum(g*direction)) for f, g in zip(cells, eq['volume_gradients']))
        errors.append(dict(seed=seed, energy=float(error), volume=float(volume)))
    return dict(rows=errors, passed=all(r['energy'] <= cfg['static_gates']['directional_energy_derivative_absolute'] and r['volume'] <= cfg['static_gates']['directional_volume_derivative_absolute'] for r in errors))


def map_observation(x, cells, top, L, before, strength, cfg, reader):
    target = np.full(len(cells), cfg['analytic_references']['cell_volume'])
    out, record = method.candidate_map(x, cells, top['free'], L, strength, cfg['map']['trust_coefficient'], target)
    after = observe(out, cells, top, L, cfg, reader); faces = top['physical']
    oldcross = np.cross(x[faces[:, 1]]-x[faces[:, 0]], x[faces[:, 2]]-x[faces[:, 0]])
    newcross = np.cross(out[faces[:, 1]]-out[faces[:, 0]], out[faces[:, 2]]-out[faces[:, 0]])
    normals = oldcross/np.linalg.norm(oldcross, axis=1)[:, None]
    normal = float(np.max(abs(np.einsum('fkd,fd->fk', (out-x)[faces], normals))))/L
    relative = lambda a, b: float(np.max(abs(a-b)/np.maximum(abs(b), 1e-300)))
    energy_defect = abs(after['energy']-before['energy'])/before['energy']
    projection = record['volume_projection_maximum_displacement']/L
    gt = cfg['static_gates']; fixed = record['fixed_ids']
    checks = dict(volume=relative(after['volumes'], target) <= gt['maximum_relative_volume_error'],
        physical_quality=after['minimum_quality'] >= gt['minimum_triangle_quality'],
        orientation=bool(np.all(np.einsum('ij,ij->i', oldcross, newcross) > 0)),
        all_interfaces_boundaries_bitwise_fixed=bool(np.array_equal(out[fixed], x[fixed])),
        energy_defect=energy_defect <= gt['maximum_relative_energy_jump'],
        free_area=relative(after['free_areas'], before['free_areas']) <= gt['maximum_free_area_relative_change'],
        interface_area_exact=bool(np.array_equal(after['interface_areas'], before['interface_areas'])),
        normal_displacement=normal <= gt['maximum_incident_face_normal_displacement_over_L'],
        projection_displacement=projection <= gt['maximum_projection_displacement_over_L'],
        hausdorff_bound=record['hausdorff_upper_bound']/L <= gt['maximum_hausdorff_bound_over_L'],
        independent_reconstruction=after['independent_checks_pass'])
    bq, aq = (o['partition']['weighted_squared_speeds'] for o in (before, after))
    tangent_ratio = aq['free_tangent']/max(bq['free_tangent'], 1e-300)
    normal_ratio = aq['free_normal']/max(bq['free_normal'], 1e-300)
    row = dict(strength=strength, admissible=all(checks.values()), checks=checks,
        energy_change=after['energy']-before['energy'], energy_relative_defect=energy_defect,
        hausdorff_bound_over_L=record['hausdorff_upper_bound']/L,
        maximum_normal_displacement_over_L=normal, projection_displacement_over_L=projection,
        mesh_h_over_L=record['mesh_h']/L, free_tangential_squared_speed_ratio=tangent_ratio,
        free_normal_squared_speed_ratio=normal_ratio,
        efficacy=(tangent_ratio <= 1-gt['minimum_free_tangential_squared_speed_reduction_fraction'] and normal_ratio <= 1+gt['maximum_free_normal_squared_speed_increase_fraction']),
        after=after, projection=record['projection'], maximum_raw_displacement_over_L=record['raw_maximum_displacement']/L,
        barycentric_hausdorff_certificate=True, physical_steps=0, physical_elapsed_time=0.)
    return row, dict(raw=record['raw_vertices'], after=out)


def run(output):
    started = time.perf_counter(); cfg = json.loads(PROTOCOL.read_text()); pins(cfg)
    output = Path(output); output.mkdir(parents=True, exist_ok=False)
    write(output/'registration.json', cfg)
    sources = ['embryo/free_patch_reparameterization.py', 'benchmarks/free_multicell_spatial_repair.py',
               'tests/test_free_patch_reparameterization.py', 'docs/free_multicell_spatial_repair_protocol.json',
               'docs/free_multicell_spatial_repair.md', 'benchmarks/audit_free_multicell_spatial_repair.py', *cfg['repo_input_sha256']]
    source_pins = {name: sha(REPO/name) for name in sources}
    for name in sources:
        target = output/'source'/name; target.parent.mkdir(parents=True, exist_ok=True); shutil.copyfile(REPO/name, target)
    write(output/'sources.json', source_pins)
    reader_path = Path(cfg['parent_root'])/'source/free_complex_independent_reader.py'
    spec = importlib.util.spec_from_file_location('spatial_repair_frozen_reader', reader_path)
    reader = importlib.util.module_from_spec(spec); spec.loader.exec_module(reader)
    records, index = [], []
    def assess(identifier, x, cells, top, L, kind, subdivisions, time_value=None):
        before = observe(x, cells, top, L, cfg, reader)
        derivatives = derivative_checks(x, cells, top, L, cfg)
        evaluated = [map_observation(x, cells, top, L, before, a, cfg, reader) for a in cfg['map']['strengths']]
        maps = [row for row, _ in evaluated]
        arrays = dict(before=x, reference_length=np.asarray(L), target_volumes=np.ones(len(cells)))
        arrays.update({f'cell_faces_{i}': f for i, f in enumerate(cells)})
        arrays.update({f'map{i}_{key}': value for i, (_, pair) in enumerate(evaluated) for key, value in pair.items()})
        with (output/(identifier+'.npz')).open('xb') as stream: np.savez_compressed(stream, **arrays)
        index.append(dict(id=identifier, file=identifier+'.npz', sha256=sha(output/(identifier+'.npz'))))
        rows = dict(id=identifier, kind=kind, subdivisions=subdivisions, time=time_value,
                    before=before, derivative_checks=derivatives, maps=maps)
        records.append(rows); write(output/(identifier+'.json'), rows)
        print(json.dumps(dict(state=identifier, reconstruction_pass=before['independent_checks_pass'], map_admissible=[m['admissible'] for m in maps], tangent_ratio=[m['free_tangential_squared_speed_ratio'] for m in maps])), flush=True)
    L = (3/(4*np.pi))**(1/3)
    for n in cfg['analytic_references']['subdivisions']:
        z = tetrahedral_mesh(n, q=.6); top = topology(reader, z['cell_faces'])
        assess('analytic-n'+str(n), z['vertices'], z['cell_faces'], top, L, 'analytic', n)
    for name in cfg['saved_snapshots']['case_ids']:
        path = Path(cfg['parent_root'])/'analysis/cases'/(name+'.npz')
        with np.load(path, allow_pickle=False) as data:
            times = data['times']; states = data['vertices']; cells = [data['cell_faces_'+str(i)] for i in range(4)]
            length = float(data['reference_length'])
            if not np.array_equal(data['target_volumes'], np.full(4, cfg['analytic_references']['cell_volume'])):
                raise ValueError('Original physical volume targets differ from the registered test')
        top = topology(reader, cells)
        for t in cfg['saved_snapshots']['times']:
            indices = np.flatnonzero(times == t)
            if len(indices) != 1: raise ValueError('Missing exact saved time: '+name)
            x = states[indices[0]].copy()
            assess(name+'-t'+str(int(t)), x, cells, top, length, 'saved', int(name.split('_')[0][1:]), t)
    refinements = []
    for row in records:
        for field in ['hausdorff_bound_over_L', 'energy_relative_defect', 'projection_displacement_over_L']:
            values = [m[field] for m in row['maps']]
            refinements.append(dict(name=row['id']+'/'+field, values=values, passed=all(b <= a+1e-12 for a, b in zip(values, values[1:]))))
    analytical = [r for r in records if r['kind'] == 'analytic']
    for index, a in enumerate(cfg['map']['strengths']):
        for field in ['hausdorff_bound_over_L', 'maximum_normal_displacement_over_L']:
            values = [r['maps'][index][field] for r in analytical]
            refinements.append(dict(name='analytic-strength'+str(a)+'/'+field, values=values, passed=all(b <= a+1e-12 for a, b in zip(values, values[1:]))))
    efficacy = [r['maps'][0]['efficacy'] for r in records if r['kind'] == 'saved' and r['subdivisions'] in (9, 12)]
    arithmetic = all(r['before']['independent_checks_pass'] and r['derivative_checks']['passed'] for r in records)
    admissibility = all(m['admissible'] for r in records for m in r['maps'])
    refinement_pass = all(r['passed'] for r in refinements)
    qualified = arithmetic and admissibility and refinement_pass and all(efficacy)
    write(output/'index.json', index)
    result = dict(version=cfg['version'], complete=True, independent_arithmetic_pass=arithmetic,
        all_static_map_admissibility_pass=admissibility, all_refinement_gates_pass=refinement_pass,
        saved_fine_mesh_efficacy_gates=efficacy, candidate_static_qualified=qualified,
        moving_run_admitted=False, original_general_mechanics_qualified=False,
        new_physical_steps=0, new_trajectories=0, new_chemical_integrations=0, new_developmental_histories=0,
        records=records, refinements=refinements, readiness=cfg['readiness'],
        elapsed_seconds=time.perf_counter()-started, peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024)
    pins(cfg)
    if any(sha(REPO/name) != pin or sha(output/'source'/name) != pin for name, pin in source_pins.items()):
        raise ValueError('Scientific source changed during registered static test')
    write(output/'result.json', result)
    print(json.dumps({k: result[k] for k in ['complete','independent_arithmetic_pass','candidate_static_qualified','moving_run_admitted','elapsed_seconds','peak_rss_bytes']}), flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__); parser.add_argument('--output', required=True)
    args = parser.parse_args(); run(args.output)
