"""Importable workers and saved-array measurements for the common-input assay."""
import copy
import hashlib
import itertools
import json
from pathlib import Path
import time
import traceback

import numpy as np
from scipy.integrate import trapezoid

from . import regulatory_response as source
from .forced_regulation import ForcedRegulation, LigandInput, integrate
from .frozen_assays import write
from .regulation import RegulatoryNetwork

VARIANTS = ('Radau_original', 'BDF_original', 'Radau_tighter', 'BDF_tighter')
PRIMARY = 'pchip_1_Radau_tighter'
INITIALS = ('N_high', 'G_high', 'self')


def read(path):
    return json.loads(Path(path).read_text())


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def logerr(a, b):
    return float(np.max(np.abs(np.log(a)-np.log(b))))


def recipes(config):
    return [f'pchip_{stride}_{variant}' for stride in config['input_strides'] for variant in VARIANTS] + ['linear_1_Radau_tighter']


def profile_labels(states, parameters):
    model = RegulatoryNetwork(np.eye(1), **parameters)
    return {f'{lo:g}/{hi:g}': model.classify(states, (lo, hi)).ravel()
            for lo, hi in source.THRESHOLDS}


def score(states, times, late_window):
    ratio = np.log(states[:, 0])-np.log(states[:, 1])
    late = times >= times[-1]-late_window-1e-12
    if not np.isclose(times[late][0], times[-1]-late_window):
        raise ValueError('Late-window start must be sampled')
    return np.array([ratio[-1], trapezoid(ratio[late], times[late])/late_window])


def measurements(arrays, parameters, config):
    """Recompute gates from stored trajectories, separately from solver execution."""
    errors = dict(solver_log=0., replay_log=0., input_refinement_log=0., interpolation_log=0.)
    labels, endpoints = {}, {}
    names = recipes(config)
    for initial in INITIALS:
        for stride in config['input_strides']:
            for a, b in itertools.combinations(VARIANTS, 2):
                errors['solver_log'] = max(errors['solver_log'], logerr(
                    arrays[f'{initial}__pchip_{stride}_{a}'], arrays[f'{initial}__pchip_{stride}_{b}']))
        for variant in VARIANTS:
            errors['input_refinement_log'] = max(errors['input_refinement_log'], logerr(
                arrays[f'{initial}__pchip_1_{variant}'], arrays[f'{initial}__pchip_2_{variant}']))
        errors['interpolation_log'] = max(errors['interpolation_log'], logerr(
            arrays[f'{initial}__{PRIMARY}'], arrays[f'{initial}__linear_1_Radau_tighter']))
        # Includes every forcing and numerical variant, including the linear check.
        if initial == 'self':
            for name in names:
                errors['replay_log'] = max(errors['replay_log'], logerr(
                    arrays[f'{initial}__{name}'], arrays['source_Radau_tighter'][::8, :2]))
        label_sets = [profile_labels(arrays[f'{initial}__{name}'], parameters) for name in names]
        labels[initial] = {}
        for threshold in label_sets[0]:
            all_labels = [item[threshold] for item in label_sets]
            labels[initial][threshold] = dict(
                endpoint=int(all_labels[0][-1]),
                endpoint_agreement=all(x[-1] == all_labels[0][-1] for x in all_labels),
                trajectory_agreement=all(np.array_equal(x, all_labels[0]) for x in all_labels),
                retained_throughout=all(np.all(x == x[0]) for x in all_labels))
        endpoints[initial] = arrays[f'{initial}__{PRIMARY}'][-1].tolist()
    errors['source_solver_log'] = max(logerr(arrays['source_'+a], arrays['source_'+b])
                                      for a, b in itertools.combinations(VARIANTS, 2))
    passed = all(value < config['limits'][key] for key, value in errors.items() if key != 'source_solver_log')
    passed = passed and errors['source_solver_log'] < config['limits']['solver_log']
    return dict(errors=errors, passed=bool(passed), profiles=labels, endpoints=endpoints)


def worker(arguments):
    """Run one input case; errors are durable and are never silently retried."""
    root, job = arguments
    root = Path(root); protocol = read(root/'protocol.json'); config = protocol['config']
    folder = root/'cases'; key = job['key']; begin = time.monotonic()
    try:
        for path in (job['snapshot'], job['source_arrays'], job['source_record']):
            if digest(path) != protocol['pinned_sha256'][path]:
                raise ValueError('Changed input: '+path)
        snapshot = read(job['snapshot']); record = read(job['source_record'])
        target, donor = source.indices(snapshot, protocol['selected'], job['recipient'])
        if (target, donor) != (record['target'], record['donor']) or not record['passed']:
            raise ValueError('Source recipient or acceptance mismatch')
        source_config = copy.deepcopy(protocol['source_config'])
        source_config['interval'] = config['dense_interval']
        stride = round(config['interval']/config['dense_interval'])
        if stride != 8:
            raise ValueError('Unexpected source sampling ratio')
        arrays, source_records = {}, {}
        with np.load(job['source_arrays'], allow_pickle=False) as old:
            for variant in VARIANTS:
                method, tol = variant.split('_')
                result = source.solve(snapshot, target, donor, 'crossed', 0, source_config, method, tol)
                for new, saved in ((result['times'][::stride], old['times']),
                                   (result['concentrations'][::stride], old[variant]),
                                   (result['budgets'][::stride], old[variant+'_budgets'])):
                    if not np.array_equal(new, saved):
                        raise ValueError('Dense source sampling did not exactly reproduce saved '+variant)
                arrays['source_'+variant] = result['concentrations'][:, :, target]
                arrays['input_times'] = result['times']
                source_records[variant] = result['metadata']
            arrays['times'] = old['times'].copy()
        parameters = {k: snapshot['config'][k] for k in ('alpha', 'K', 'tau_g')}
        if parameters != protocol['parameters']:
            raise ValueError('Kinetics differ among sources')
        context = ForcedRegulation(**parameters)
        initials = dict(protocol['initials'], self=arrays['source_Radau_tighter'][0, :2].tolist())
        records = {}
        for initial in INITIALS:
            for name in recipes(config):
                kind, spacing, method, tol = name.split('_'); spacing = int(spacing)
                forcing = LigandInput(arrays['input_times'][::spacing],
                                      arrays['source_Radau_tighter'][::spacing, 2], kind)
                rtol, atol = config['tolerances'][tol]
                states, metadata = integrate(context, forcing, initials[initial], arrays['times'],
                                              method, rtol, atol, config['max_step'])
                arrays[f'{initial}__{name}'] = states
                records[f'{initial}__{name}'] = metadata
        output = folder/(key+'.npz')
        np.savez_compressed(output, **arrays)
        result = dict(job=job, initials=initials, source_exact=True,
                      source_records=source_records, integrations=records,
                      **measurements(arrays, parameters, config),
                      file=str(output), sha256=digest(output), seconds=time.monotonic()-begin)
        write(folder/(key+'.json'), result)
        if not result['passed']:
            raise ValueError('Registered gate failed: '+json.dumps(result['errors']))
        return result
    except Exception:
        write(folder/(key+'_failure.json'), dict(error=traceback.format_exc(), seconds=time.monotonic()-begin))
        raise


def assess(root, protocol):
    """Saved-data-only assessment, including effect-level uncertainty and clocks."""
    root = Path(root); config = protocol['config']; names = recipes(config)
    paths, records, results = {}, {}, {}
    for job in protocol['jobs']:
        key = job['key']; record = read(root/'cases'/(key+'.json'))
        if digest(record['file']) != record['sha256'] or record['job'] != job:
            raise ValueError('Output provenance mismatch')
        with np.load(record['file'], allow_pickle=False) as z:
            arrays = {k: z[k] for k in z.files}
        result = measurements(arrays, protocol['parameters'], config)
        for field in ('errors', 'passed', 'profiles', 'endpoints'):
            if result[field] != record[field]:
                raise ValueError('Stored measurement differs: '+field)
        paths[key] = arrays; records[key] = record; results[key] = result
    def key(stage, branch, clock, recipient):
        return f'{stage}_{branch}_{clock}_{recipient}'
    clock_errors, categorical = {}, {}
    for stage, branch, recipient in itertools.product(('mothers', 'daughters'), ('control', 'combined'), ('N_high', 'G_high')):
        a, b = [key(stage, branch, clock, recipient) for clock in ('fine', 'refined')]
        clock_errors[a] = max(logerr(paths[a][f'{initial}__{name}'], paths[b][f'{initial}__{name}'])
                              for initial in INITIALS[:2] for name in names)
        for initial in INITIALS[:2]:
            labels = [profile_labels(paths[k][f'{initial}__{name}'], protocol['parameters'])
                      for k in (a, b) for name in names]
            categorical[a+'__'+initial] = {threshold: dict(
                endpoint=int(labels[0][threshold][-1]),
                endpoint_agreement=all(x[threshold][-1] == labels[0][threshold][-1] for x in labels),
                trajectory_agreement=all(np.array_equal(x[threshold], labels[0][threshold]) for x in labels),
                retained_throughout=all(np.all(x[threshold] == x[threshold][0]) for x in labels))
                for threshold in labels[0]}
    def effect(terms):
        # terms = [(stage, initial, coefficient), ...]; branch/recipient shared.
        values = {}
        for clock in ('fine', 'refined'):
            values[clock] = np.array([sum(coefficient*score(
                paths[key(stage, branch, clock, recipient)][f'{initial}__{name}'],
                paths[key(stage, branch, clock, recipient)]['times'], config['late_window'])
                for stage, initial, coefficient in terms) for name in names])
        primary = names.index(PRIMARY)
        discrepancy = np.max(abs(values['fine']-values['refined']), axis=0)
        numerical = np.maximum(np.ptp(values['fine'], axis=0), np.ptp(values['refined'], axis=0))
        bound = np.maximum(config['effect_floor'], config['numerical_factor']*np.maximum(discrepancy, numerical))
        f, r = values['fine'][primary], values['refined'][primary]
        # Require the sign and floor for every registered numerical reconstruction.
        all_values = np.r_[values['fine'], values['refined']]
        resolved = (np.all(all_values > bound, axis=0) | np.all(all_values < -bound, axis=0))
        return dict(zip(('endpoint', 'last_unit_mean'), [dict(
            fine=float(f[i]), refined=float(r[i]), numerical_spread=float(numerical[i]),
            source_clock_discrepancy=float(discrepancy[i]), resolution_bound=float(bound[i]),
            resolved=bool(resolved[i])) for i in range(2)]))
    separations, input_effects = [], []
    for branch, recipient in itertools.product(('control', 'combined'), ('N_high', 'G_high')):
        for stage in ('mothers', 'daughters'):
            separations.append(dict(stage=stage, branch=branch, recipient=recipient,
                **effect([(stage, 'N_high', 1), (stage, 'G_high', -1)])))
        for initial in INITIALS[:2]:
            input_effects.append(dict(branch=branch, recipient=recipient, initial=initial,
                **effect([('daughters', initial, 1), ('mothers', initial, -1)])))
    passed = (all(r['passed'] for r in results.values())
              and max(clock_errors.values()) < config['limits']['source_clock_log'])
    return dict(complete=True, passed=bool(passed), independent_histories=[1101], new_histories=0,
                cases=results, source_clock_errors=clock_errors, categorical=categorical,
                state_separations=separations, input_effects=input_effects,
                protocol_sha256=digest(root/'protocol.json'),
                output_sha256={r['file']: r['sha256'] for r in records.values()})
