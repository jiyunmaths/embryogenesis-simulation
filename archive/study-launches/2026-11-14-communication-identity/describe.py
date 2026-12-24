"""Summarize independently qualified saved comparisons without new solves."""
import hashlib
import json
from pathlib import Path

import numpy as np

ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/communication-identity-v1')
ARCHIVE = Path(__file__).resolve().parent


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8*1024*1024), b''): h.update(block)
    return h.hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def stats(values):
    a = np.asarray(values, float)
    if not np.isfinite(a).all(): raise ValueError('Nonfinite qualified measurement')
    return dict(n=int(a.size), min=float(a.min()) if a.size else None,
                median=float(np.median(a)) if a.size else None,
                max=float(a.max()) if a.size else None)


def describe(root=ROOT):
    root = Path(root)
    names = ['registration.json', 'result.json', 'independent_audit.json',
             'verification.json', 'formation/result.json', 'formation/anchor.json',
             'causal/result.json', 'diagnostics/result.json']
    saved = {name: read(root/name) for name in names}
    result, audit, verification = [saved[name] for name in names[1:4]]
    if not (result['complete'] and result['numerical_pass'] and audit['qualified'] and verification['passed']):
        raise ValueError('Independent qualification and verification required')
    for name in names:
        if name == 'verification.json':
            if sha(root/name) != sha(ARCHIVE/name):
                raise ValueError('Local and archived verification differ')
        elif verification['verified_artifacts'].get(name) != sha(root/name):
            raise ValueError('Verified assessment input changed: '+name)
    if (audit['result_sha256'] != sha(root/'result.json')
            or audit['registration_sha256'] != sha(root/'registration.json')
            or verification['result_sha256'] != sha(root/'result.json')
            or verification['independent_audit_sha256'] != sha(root/'independent_audit.json')):
        raise ValueError('Qualification receipts bind different evidence')
    for stage in ('formation', 'causal'):
        if result['stages'][stage]['result_sha256'] != sha(root/stage/'result.json'):
            raise ValueError('Stage changed after producer summary: '+stage)
    formation, causal, diagnostics = [saved[name] for name in
        ['formation/result.json', 'causal/result.json', 'diagnostics/result.json']]
    groups = []
    for ci in range(2):
      for solver in saved['registration.json']['causal']['solvers']:
       for mode in saved['registration.json']['causal']['mechanism_modes']:
        records = [r for r in causal['records'].values()
                   if r['source_clock'] == ci and r['solver'] == solver and r['context'] == mode]
        if len(records) != 24: raise ValueError('All 24 preparations required')
        profiles = {}
        for code, label in [(0, 'N'), (1, 'G')]:
            origins = [(r, i) for r in records for i, old in enumerate(r['stable_codes']) if old == code]
            profiles[label] = dict(origins=len(origins),
                production=stats([r['marker_production_ratio'][i] for r, i in origins]),
                actual_last75_production=stats([r['actual_last75_production_ratio'][i] for r, i in origins]))
        groups.append(dict(source_clock=ci, solver=solver, context=mode, profiles=profiles,
            all_cell_counts_by_window=np.asarray([r['all_cell_band_counts'] for r in records]).sum(0).tolist(),
            endpoint_transition_matrix=np.asarray([r['endpoint_transition_matrix'] for r in records]).sum(0).tolist()))
    metrics = dict(version='communication-identity-description-v1', qualified=True,
        input_hashes={name: sha(root/name) for name in names},
        formation=dict(rows={context: obs['rows'] for context, obs in formation['observations'].items()},
            robust_rows=formation['robust_rows'], prespecified_effects=formation['prespecified_effects'],
            cellwise_step_disagreements={context: dict(count=len(obs['individual_clock_mismatches']),
                maximum_individual_normalized_GN_clock_difference=obs['maximum_individual_normalized_GN_clock_difference'])
                for context, obs in formation['observations'].items()},
            checks=formation['checks'], anchor=saved['formation/anchor.json']),
        causal=dict(rows=causal['rows'], robust_rows=causal['robust_rows'],
            paired_contrasts=causal['paired_contrasts'], robust_paired_contrasts=causal['robust_paired_contrasts'],
            solver_decision_disagreements=causal['solver_decision_disagreements'],
            source_decision_disagreements=causal['source_decision_disagreements'],
            groups=groups, numerical=causal['numerical'],
            case_count=causal['case_count'], segment_count=causal['segment_count']),
        prior_diagnostics=dict(groups=diagnostics['groups'], g_fold=diagnostics['g_fold'],
                               signal_floor=diagnostics['signal_floor']),
        independent_check_count=audit['check_count'], elapsed_seconds=result['elapsed_seconds'],
        new_integrations=0, new_root_searches=0, new_chemical_preparations=0,
        new_developmental_histories=0,
        scope='Postprocessing of independently audited fixed comparisons. Same 24 chemical preparations; '
              'origins, source clocks, solver replicas and reception interventions do not add replication. '
              'No new scientific solves, threshold selection, fitting or biological identity validation.')
    destination=ARCHIVE/'assessment_metrics.json'
    if destination.exists(): raise FileExistsError(destination)
    destination.write_text(json.dumps(metrics, indent=2, allow_nan=False)+'\n')
    return metrics


if __name__ == '__main__':
    metrics=describe()
    print(json.dumps(dict(qualified=metrics['qualified'],
        independent_check_count=metrics['independent_check_count'],
        formation=metrics['formation']['robust_rows'], causal=metrics['causal']['robust_rows'],
        new_integrations=0)))
