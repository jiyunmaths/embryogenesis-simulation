"""Read-only saved-data audit of the registered CPU follow-up.

Numerical acceptance and model/source-clock sensitivity are deliberately separate.
This module does not infer germline phenotypes, commitment, or equilibrium angles.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def normalized_difference(first, second):
    """Mixed absolute/relative distance, defined even at an exact zero."""
    a, b = np.asarray(first, float), np.asarray(second, float)
    if a.shape != b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError('Matching finite arrays required')
    return float(np.max(np.abs(a-b) / np.maximum(1., np.maximum(abs(a), abs(b))), initial=0.))


def compare_chemical_clocks(first, second, limit=.01):
    """Source-clock robustness, not an independent-solver accuracy gate."""
    a, b = first['concentrations'], second['concentrations']
    if not np.array_equal(first['times'], second['times']):
        return dict(robust=False, reason='observation times differ')
    error = normalized_difference(a[:, :2], b[:, :2])
    profiles = sorted(k for k in first if k.startswith('profile_'))
    other_profiles = sorted(k for k in second if k.startswith('profile_'))
    same = profiles == other_profiles and len(profiles) == 3
    disagreements = {}
    for name in profiles:
        if name not in second or first[name].shape != second[name].shape:
            disagreements[name] = None
            same = False
        else:
            disagreements[name] = int(np.count_nonzero(first[name] != second[name]))
            same &= disagreements[name] == 0
    return dict(robust=bool(error < limit and same), normalized_NG_difference=error,
                limit=limit, profiles_equal=bool(same), category_disagreements=disagreements)


def relative_difference(first, second):
    a, b = np.asarray(first, float), np.asarray(second, float)
    if a.shape != b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError('Matching finite arrays required')
    return float(np.max(abs(a-b)/np.maximum(1e-30, np.maximum(abs(a), abs(b))), initial=0.))


def compare_mechanical_clocks(first, second, endpoint_a, endpoint_b, radius, limits):
    """Compare only matching physical setups on the same lattice."""
    a = np.asarray(endpoint_a['phi'], float) + endpoint_a['phase_carry']
    b = np.asarray(endpoint_b['phi'], float) + endpoint_b['phase_carry']
    if a.shape != b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError('Matching finite mechanical lattices required')
    target = relative_difference(endpoint_a['target'], endpoint_b['target'])
    centers = float(np.max(np.linalg.norm(np.asarray(first['centers']) -
                                         np.asarray(second['centers']), axis=1), initial=0.) / radius)
    volumes = relative_difference(first['volumes'], second['volumes'])
    field = float(np.max(abs(a-b), initial=0.))
    checks = dict(endpoint_field=field < limits.get('field', .01),
                  target_volume=target < limits.get('relative_target_volume', .005),
                  endpoint_volume=volumes < limits.get('relative_volume', .005),
                  center_position=centers < limits.get('relative_center', .01))
    return dict(robust=bool(all(checks.values())), checks=checks,
                endpoint_field_max=field, normalized_target_volume=target,
                normalized_endpoint_volume=volumes, center_displacement_over_radius=centers)


def spatial_observables(first, second):
    """Physical observables only; different-grid fields are never interpolated."""
    output = {}
    for key in ('volumes', 'centers', 'target', 'peak_phi', 'nearest_center_distance',
                'nearest_distance_over_equivalent_diameter', 'boundary_occupancy',
                'visible_effective_volume_relative'):
        if key in first and key in second:
            output[key] = dict(first=first[key], second=second[key],
                               normalized_difference=normalized_difference(first[key], second[key]))
    output['interpretation'] = ('Descriptive spatial-resolution comparison; no field interpolation, '
                                'equilibrium contact angle, or biological calibration is inferred.')
    return output


def _read(path):
    return json.loads(Path(path).read_text())


def _locate(path, root, directory):
    value = Path(path)
    for candidate in (value, root/value, directory/value):
        if candidate.is_file():
            return candidate
    raise FileNotFoundError(str(path))


def _verify_map(mapping, root, directory, errors, prefix):
    for name, sha in mapping.items():
        if isinstance(sha, dict):
            _verify_map(sha, root, directory, errors, prefix + '/' + str(name))
            continue
        try:
            path = _locate(name, root, directory)
            if digest(path) != sha:
                errors.append(f'{prefix}: hash mismatch: {path}')
        except (OSError, TypeError) as exc:
            errors.append(f'{prefix}: {exc}')


def _job_lists(protocol):
    jobs = protocol.get('jobs', [])
    if isinstance(jobs, dict):
        jobs = [dict(value, key=key) for key, value in jobs.items()]
    chemical = protocol.get('phenotype_jobs', [])
    mechanical = protocol.get('compaction_jobs', [])
    if chemical or mechanical:
        return chemical, mechanical
    return ([j for j in jobs if j.get('kind') == 'phenotype'],
            [j for j in jobs if j.get('kind') == 'compaction'])


def _coordinates(spec, key):
    history = spec.get('history', spec.get('seed'))
    clock = spec.get('clock')
    if history is None:
        import re
        found = re.search(r'(120[123])', key)
        history = int(found.group(1)) if found else None
    if clock is None:
        clock = 'refined' if 'refined' in key else ('fine' if 'fine' in key else None)
    return history, clock


def chemical_saved_checks(root, key, result, config):
    """Recompute solver/stock/algebraic/classification checks from saved arrays."""
    from itertools import combinations
    from scipy.optimize import brentq
    errors, comparisons = [], {}
    snapshot = _read(root/'snapshots'/(key+'.json'))
    c = snapshot['config']; v = np.asarray(snapshot['volumes']); e = c['eta']*v
    n = len(v); graph = np.asarray(snapshot['conductance'])
    H = np.diag(c['theta']*e + np.asarray(snapshot['uptake']))
    H += c['length_squared']*(np.diag(graph.sum(1))-graph)
    chemistry = config.get('phenotype', config); limits = chemistry['limits']
    alpha, K = c['alpha'], c['K']
    x = brentq(lambda z:alpha/(1+(z*z/(K*K*(1+z*z)))**2)-z, 1e-12, alpha)
    gstar = x/(1+x*x); xm = alpha/(1+(2*K)**-4)
    cases = {case['name']:case for case in config['cases']}
    if set(result.get('cases', {})) != set(cases):
        errors.append('registered case inventory differs')
    variants = ('Radau_original', 'BDF_original', 'Radau_tighter', 'BDF_tighter')
    for case_name, case in cases.items():
        comparisons[case_name] = {}
        for mode in ('full', 'quasisteady'):
            values = {}
            for variant in variants:
                try:
                    record = result['cases'][case_name]['solves'][mode][variant]
                    path = _locate(record['npz'], root, root/'phenotype'/key)
                    with np.load(path) as data:
                        a = {k:data[k].copy() for k in data.files}
                    meta = _read(_locate(record['json'], root, path.parent))['metadata']
                    y, internal = a['concentrations'], a['internal_concentrations']
                    source_y = np.asarray(snapshot['amounts'])/np.r_[v,v,e].reshape(3,n)
                    if not np.array_equal(y[0,:2],source_y[:2]):
                        raise ValueError('intervention changed initial N/G')
                    if mode == 'full' and not np.array_equal(y[0,2],source_y[2]):
                        raise ValueError('full model reset initial ligand')
                    if any(not np.isfinite(z).all() for z in (y, internal)):
                        raise ValueError('nonfinite concentrations')
                    if min(float(y.min()), float(internal.min())) < -limits['negative_scaled']:
                        raise ValueError('raw negative concentration excursion')
                    if meta['clipping_count'] != 0 or not all(w['dynamic_state_exact'] for w in meta['boundaries']):
                        raise ValueError('clipping or discontinuous dynamic boundary')
                    for lo, hi in ((.15,.85),(.2,.8),(.25,.75)):
                        expected = np.where((y[:,0] > hi*xm)&(y[:,1] < gstar),1,
                            np.where((y[:,0] < lo*xm)&(y[:,1] > gstar),-1,0))
                        if not np.array_equal(expected, a[f'profile_{lo:g}_{hi:g}']):
                            raise ValueError('stored profile disagrees with continuous values')
                    if mode == 'full':
                        q0 = float(np.asarray(snapshot['amounts'])[2].sum())
                        error = 0.
                        for amounts, budgets in ((a['amounts'], a['budgets']),
                                (a['internal_amount_states'][:,:3*n].reshape(-1,3,n),
                                 a['internal_amount_states'][:,3*n:])):
                            P, B, U = budgets.T
                            denominator = np.maximum(1., np.maximum(q0, np.maximum(abs(P), abs(B)+abs(U))))
                            error = max(error,float(np.max(abs(amounts[:,2].sum(1)-q0-P+B+U)/denominator)))
                        if error >= limits['budget']:
                            raise ValueError('independent ligand budget failed')
                    else:
                        left = internal[:,2]@H.T
                        right = internal[:,0]*np.asarray(snapshot['secretion'])*case.get('q_factor',1.)
                        residual = normalized_difference(left, right)
                        if residual >= limits['qs_algebraic']:
                            raise ValueError('independent algebraic balance failed')
                    values[variant] = a
                except (KeyError, OSError, ValueError, TypeError) as exc:
                    errors.append(f'{case_name}/{mode}/{variant}: {exc}')
            tests = []
            for va, vb in combinations(variants,2):
                if va not in values or vb not in values:
                    continue
                a, b = values[va], values[vb]
                agreement = compare_chemical_clocks(a,b, limits['solver_mixed'])
                all_species_error = normalized_difference(a['concentrations'],b['concentrations'])
                passed = agreement['robust'] and all_species_error < limits['solver_mixed']
                tests.append(dict(first=va,second=vb,passed=passed,all_species_mixed=all_species_error))
                if not passed:
                    errors.append(f'{case_name}/{mode}: independent solver comparison failed {va}/{vb}')
            comparisons[case_name][mode] = tests
    return dict(passed=not errors, errors=errors, solver_pairs=comparisons)


def mechanical_saved_checks(directory, config):
    from scipy.ndimage import label
    directory = Path(directory)
    history = _read(directory/'history.json')
    setup = _read(directory/'setup.json')
    settings = setup['setup']['mechanical_config']
    dx = 2*settings['extent']/settings['grid']
    limits = config['compaction']['limits']; errors=[]
    with np.load(directory/'endpoint.npz') as data:
        p = np.asarray(data['phi'],float)+data['phase_carry']
        target = data['target'].copy()
    if not np.isfinite(p).all() or not np.isfinite(target).all() or np.any(target<=0):
        raise ValueError('nonfinite mechanics state or invalid targets')
    h = p*p*(3-2*p)
    volumes = h.sum((1,2,3))*dx**3
    coords = (np.arange(settings['grid'])+.5)*dx-settings['extent']
    centers=np.column_stack([np.sum(h.sum(tuple(i for i in (1,2,3) if i!=axis))*coords,axis=1)*dx**3/volumes
                             for axis in (1,2,3)])
    boundary=max(float(np.take(h.sum(0),i,axis=j).max()) for i in (0,-1) for j in (0,1,2))
    components=[int(label(field>=.5)[1]) for field in p]
    if components != [1]*len(p): errors.append('endpoint cell cores disconnected or absent')
    final=history[-1]
    if relative_difference(volumes,final['volumes'])>=1e-10:
        errors.append('saved endpoint volumes disagree with fields')
    if normalized_difference(centers,final['centers'])>=1e-10:
        errors.append('saved endpoint centers disagree with fields')
    if boundary>=limits['boundary']: errors.append('endpoint boundary occupancy failed')
    if np.max(abs(volumes/target-1))>=limits['volume']: errors.append('endpoint target volume failed')
    for row in history:
        if row['max_volume_error']>=limits['volume']: errors.append('sampled volume failure')
        if row['boundary_occupancy']>=limits['boundary']: errors.append('sampled boundary failure')
        if row['min_radius_voxels']<limits['min_radius']: errors.append('sampled radius failure')
        if row['clipped_fraction']!=0: errors.append('sampled clipping failure')
        if 'components' in row and row['components'] != [1]*len(p): errors.append('sampled connectivity failure')
    return dict(passed=not errors,errors=errors,endpoint_components=components,
                recomputed_endpoint_boundary=boundary,observation_count=len(history))


def review(root):
    root = Path(root)
    protocol = _read(root/'protocol.json')
    errors = []
    pin_maps = [protocol[k] for k in ('pinned_sha256', 'pins', 'source_sha256', 'code_sha256', 'sha256')
                if isinstance(protocol.get(k), dict)]
    for manifest_name in ('manifest.json', 'pins.json', 'source-pins.json'):
        if (root/manifest_name).exists():
            manifest = _read(root/manifest_name)
            pin_maps.append(manifest.get('sha256', manifest.get('files', manifest)))
    if not pin_maps:
        errors.append('No registered source/code hash map found')
    for mapping in pin_maps:
        _verify_map(mapping, root, root, errors, 'registered pins')
    phenotype_specs, compaction_specs = _job_lists(protocol)
    expected_chemical = len(phenotype_specs) or 6
    expected_mechanical = len(compaction_specs) or 8
    chemical = {}; mechanical = {}; pending = []
    for kind, specs, count, store in (
            ('phenotype', phenotype_specs, expected_chemical, chemical),
            ('compaction', compaction_specs, expected_mechanical, mechanical)):
        keys = [s['key'] if isinstance(s, dict) else s for s in specs]
        if not keys:
            keys = sorted(p.parent.name for p in (root/kind).glob('*/result.json'))
        for key in keys:
            path = root/kind/key/'result.json'
            if not path.exists():
                pending.append(f'{kind}/{key}')
                continue
            result = _read(path)
            store[key] = result
            if not result.get('complete'):
                pending.append(f'{kind}/{key}')
            if result.get('complete') and not result.get('passed'):
                errors.append(f'{kind}/{key}: worker numerical gate failed')
            _verify_map(result.get('saved_sha256', {}), root, path.parent, errors, f'{kind}/{key}')
            _verify_map(result.get('input_sha256', {}), root, path.parent, errors, f'{kind}/{key} inputs')
            if kind == 'compaction' and result.get('endpoint_sha256'):
                if digest(path.parent/'endpoint.npz') != result['endpoint_sha256']:
                    errors.append(f'{kind}/{key}: endpoint hash mismatch')
        if len(store) != count:
            pending.append(f'{kind}: {len(store)}/{count} results')
    integrations = sum(int(v.get('integrations', 0)) for v in chemical.values())
    expected_integrations = expected_chemical * 11 * 2 * 4
    if not pending and integrations != expected_integrations:
        errors.append(f'Expected {expected_integrations} integrations, found {integrations}')
    source_pairs = []
    independent = {}
    config = protocol.get('config', protocol)
    for key, result in chemical.items():
        if result.get('complete'):
            try:
                independent[key] = chemical_saved_checks(root,key,result,config)
                errors.extend(f'phenotype/{key}: {e}' for e in independent[key]['errors'])
            except (OSError, ValueError, KeyError, TypeError) as exc:
                errors.append(f'phenotype/{key}: independent audit failed: {exc}')
    specs_by_key = {s['key']:s for s in phenotype_specs if isinstance(s, dict)}
    by_history = {}
    for key in chemical:
        history, clock = _coordinates(specs_by_key.get(key, {}), key)
        if history is not None and clock:
            by_history.setdefault(history, {})[clock] = key
    for history, pair in sorted(by_history.items()):
        if set(pair) != {'fine', 'refined'}:
            continue
        a, b = chemical[pair['fine']], chemical[pair['refined']]
        cases = {}
        for case in sorted(set(a.get('cases', {})) & set(b.get('cases', {}))):
            cases[case] = {}
            for mode in ('full', 'quasisteady'):
                try:
                    x = a['cases'][case]['solves'][mode]['Radau_tighter']['npz']
                    y = b['cases'][case]['solves'][mode]['Radau_tighter']['npz']
                    with np.load(_locate(x, root, root/'phenotype'/pair['fine'])) as p:
                        first = {k:p[k].copy() for k in p.files}
                    with np.load(_locate(y, root, root/'phenotype'/pair['refined'])) as p:
                        second = {k:p[k].copy() for k in p.files}
                    cases[case][mode] = compare_chemical_clocks(first, second)
                except (KeyError, OSError, ValueError) as exc:
                    cases[case][mode] = dict(robust=False, reason=str(exc))
        source_pairs.append(dict(history=history, cases=cases,
            robust=bool(cases and all(v.get('robust', False) for c in cases.values() for v in c.values()))))
    mechanics_by_setup = {}
    mechanics_by_resolution = {}
    mechanical_pairs, spatial_pairs, independent_mechanics = [], [], {}
    mechanical_limits = config.get('compaction', {}).get('limits', {})
    for key, result in mechanical.items():
        directory = root/'compaction'/key
        try:
            independent_mechanics[key]=mechanical_saved_checks(directory,config)
            errors.extend(f'compaction/{key}: {e}' for e in independent_mechanics[key]['errors'])
            setup_file = _read(directory/'setup.json')
            spec = setup_file.get('spec', setup_file)
            setup = setup_file.get('setup', setup_file)
            mechanical_config = setup.get('mechanical_config', {})
            kind = spec.get('kind', setup.get('kind'))
            radius = float(spec.get('radius', setup.get('equivalent_radius')))
            grid = int(spec.get('grid', mechanical_config.get('grid', 120)))
            dt = float(spec.get('dt', mechanical_config.get('dt')))
            mechanics_by_setup.setdefault((kind, radius, grid), []).append((dt, key))
            mechanics_by_resolution.setdefault((kind, radius, dt), []).append((grid, key))
        except (OSError, KeyError, TypeError, ValueError) as exc:
            errors.append(f'compaction/{key}: cannot identify physical setup: {exc}')
    for (kind, radius, grid), members in sorted(mechanics_by_setup.items()):
        if len(members) != 2:
            errors.append(f'compaction/{kind}/{radius}/{grid}: expected two timestep paths')
            continue
        (dt_a, key_a), (dt_b, key_b) = sorted(members)
        try:
            with np.load(root/'compaction'/key_a/'endpoint.npz') as data:
                a = {k:data[k].copy() for k in ('phi', 'phase_carry', 'target')}
            with np.load(root/'compaction'/key_b/'endpoint.npz') as data:
                b = {k:data[k].copy() for k in ('phi', 'phase_carry', 'target')}
            comparison = compare_mechanical_clocks(mechanical[key_a]['endpoint'],
                mechanical[key_b]['endpoint'], a, b, radius, mechanical_limits)
            mechanical_pairs.append(dict(kind=kind, radius=radius, grid=grid,
                first=key_a, second=key_b, first_dt=dt_a, second_dt=dt_b, **comparison))
            if not comparison['robust']:
                errors.append(f'compaction/{kind}/{radius}/{grid}: timestep comparison failed')
        except (KeyError, OSError, ValueError) as exc:
            errors.append(f'compaction clock comparison: {exc}')
    for (kind, radius, dt), members in sorted(mechanics_by_resolution.items()):
        if len(members) < 2:
            continue
        (grid_a, key_a), (grid_b, key_b) = sorted(members)
        spatial_pairs.append(dict(kind=kind, radius=radius, dt=dt,
            first_grid=grid_a, second_grid=grid_b,
            observables=spatial_observables(mechanical[key_a]['endpoint'], mechanical[key_b]['endpoint'])))
    return dict(schema='review-followup-saved-audit-v1', complete=not pending,
                passed=bool(not pending and not errors), errors=errors, pending=pending,
                chemical_integrations=integrations, expected_integrations=expected_integrations,
                phenotype_sources=len(chemical), compaction_cases=len(mechanical),
                source_clock_pairs=source_pairs,
                independent_chemical_checks=independent,
                independent_mechanical_checks=independent_mechanics,
                source_clock_robust=bool(len(source_pairs)==3 and all(p['robust'] for p in source_pairs)),
                mechanical_clock_pairs=mechanical_pairs, spatial_pairs=spatial_pairs,
                phenotype_results={k:dict(passed=v.get('passed'), cases={c:r.get('full_vs_quasisteady')
                    for c,r in v.get('cases', {}).items()}) for k,v in chemical.items()},
                mechanical_results=mechanical,
                interpretation=('Numerical gates and source-clock robustness are separate. These acute '
                    'frozen assays do not validate germline genotypes, biological age, fate commitment, '
                    'or equilibrium contact angles.'))


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', required=True)
    args = parser.parse_args()
    print(json.dumps(review(args.root), indent=2, allow_nan=False))
