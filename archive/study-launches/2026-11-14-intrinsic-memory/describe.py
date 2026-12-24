"""Describe the qualified finite memory matrix; no new fits or integrations."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/intrinsic-memory-v1')
ARCHIVE = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def stats(values):
    values = np.asarray(values, float)
    if not np.isfinite(values).all():
        raise ValueError('Nonfinite descriptive input')
    return dict(min=float(values.min()), median=float(np.median(values)), max=float(values.max()))


def count(values):
    return int(np.asarray(values, bool).sum())


def source_mismatches(out, primary):
    """Retain individual disagreement entries rather than just count equality."""
    flags = ['codes', 'root_qualified', 'settled', 'retained', 'turnover', 'recovered',
             'pair_merged', 'conditional_memory', 'GN_encoded_memory',
             'conditional_memory_with_response', 'GN_encoded_memory_with_response']
    categorical = {key: np.argwhere(np.asarray(out[key])[0, primary] !=
                                    np.asarray(out[key])[1, primary]).tolist()
                   for key in flags}
    for key in ['context_memory', 'native_attractor', 'mix_recovery',
                'RE_reset_recovery', 'context_GN_encoded_memory', 'pulse_recovery']:
        categorical[key] = {context: np.argwhere(np.asarray(values)[0, primary] !=
                                               np.asarray(values)[1, primary]).tolist()
                            for context, values in out[key].items()}
    continuous = {}
    for key in ['GN', 'normalized_state', 'normalized_root', 'source_distance',
                'recovery_distance', 'root_native_distance', 'production_turnover']:
        values = np.asarray(out[key])
        continuous[key] = stats(abs(values[0, primary] - values[1, primary]))
    return dict(categorical=categorical, absolute_continuous_differences=continuous,
                producer_full_solver_source_sensitivity=out['source_sensitive'])


def describe(cfg, result, audit, verification=None, preflight=None):
    if not (result['complete'] and result['numerical_pass'] and audit['qualified']):
        raise ValueError('Producer and independent qualification are required before outcome review')
    if verification is not None and not verification['passed']:
        raise ValueError('Available verification receipt is not qualified')
    out = result['readouts']; primary = list(cfg['solvers']).index(cfg['primary_solver'])
    pairs = out['context_variants']; locate = lambda c, v: pairs.index(dict(context=c, variant=v))
    times = cfg['readout_times']; profiles = cfg['profiles']; P = cfg['populations']
    GN = np.asarray(out['GN']); states = np.asarray(out['normalized_state'])
    codes = np.asarray(out['codes']); roots = np.asarray(out['root_state'])
    nroots = np.asarray(out['normalized_root']); retained = np.asarray(out['retained'])
    settled = np.asarray(out['settled']); rootq = np.asarray(out['root_qualified'])
    recovered = np.asarray(out['recovered']); turnovers = np.asarray(out['production_turnover'])
    recovered_distance = np.asarray(out['recovery_distance'])
    root_distance = np.asarray(out['root_native_distance'])
    source_distance = np.asarray(out['source_distance'])
    maxreal = np.asarray(out['root_max_real'])
    per_source = []
    for ci in range(2):
        contexts = {}
        for context, variants in cfg['variants'].items():
            native = locate(context, 'native'); profile_rows = []
            for fi, profile in enumerate(profiles):
                profile_rows.append(dict(profile=profile,
                    retained_count=count(retained[ci, primary, native, :, fi]),
                    qualified_root_count=count(rootq[ci, primary, native, :, fi]),
                    settled_count=count(settled[ci, primary, native, :, fi]),
                    window_GN=[dict(time=time,
                        G=stats(GN[ci, primary, native, :, fi, ti, 0]),
                        N=stats(GN[ci, primary, native, :, fi, ti, 1]),
                        band_counts={name: int((codes[ci, primary, native, :, fi, ti] == band).sum())
                                     for band, name in enumerate(['N', 'G', 'C', 'Other'])},
                        full_GNRE_F=[stats(states[ci, primary, native, :, fi, ti, coordinate])
                                     for coordinate in range(5)],
                        source_distance=stats(source_distance[ci, primary, native, :, fi, ti]))
                        for ti, time in enumerate(times)],
                    physical_roots=roots[ci, primary, native, :, fi].tolist(),
                    normalized_roots=nroots[ci, primary, native, :, fi].tolist(),
                    root_max_real=stats(maxreal[ci, primary, native, :, fi]),
                    endpoint_root_distance=stats(np.asarray(out['root_distance'])[ci, primary, native, :, fi]),
                    dominant_production_turnover=stats(turnovers[ci, primary, native, :, fi])))
            variant_rows = {}
            for variant in variants:
                cv = locate(context, variant)
                variant_rows[variant] = dict(
                    retained_counts=retained[ci, primary, cv].sum(0).tolist(),
                    settled_counts=settled[ci, primary, cv].sum(0).tolist(),
                    recovered_counts=recovered[ci, primary, cv].sum(0).tolist(),
                    recovery_distance=[stats(recovered_distance[ci, primary, cv, :, fi]) for fi in range(2)],
                    native_root_distance=[stats(root_distance[ci, primary, cv, :, fi]) for fi in range(2)],
                    dominant_production_turnover=[stats(turnovers[ci, primary, cv, :, fi]) for fi in range(2)],
                    pair_merged_count=count(np.asarray(out['pair_merged'])[ci, primary, cv]),
                    pair_root_distance=stats(np.asarray(out['pair_root_distance'])[ci, primary, cv]),
                    pair_profile_distance=stats(np.asarray(out['pair_profile_distance'])[ci, primary, cv]),
                    pair_root_GN_RMS_separation=stats(np.asarray(out['pairroot_separation'])[ci, primary, cv]))
            contexts[context] = dict(
                preparation_ids=list(range(P)),
                memory_count=count(np.asarray(out['context_memory'][context])[ci, primary]),
                native_attractor_count=count(np.asarray(out['native_attractor'][context])[ci, primary]),
                mix_recovery_count=count(np.asarray(out['mix_recovery'][context])[ci, primary]),
                native_profiles=profile_rows, variants=variant_rows)
            if context in out['RE_reset_recovery']:
                contexts[context]['RE_reset_recovery_count'] = count(np.asarray(out['RE_reset_recovery'][context])[ci, primary])
                contexts[context]['GN_encoded_memory_count'] = count(np.asarray(out['context_GN_encoded_memory'][context])[ci, primary])
            if context in out['pulse_response']:
                delta = np.asarray(out['pulse_response'][context])[ci, primary]
                contexts[context]['pulse'] = dict(
                    window_ending=cfg['pulse']['end'], response_vectors=delta.tolist(),
                    contrast=stats(np.asarray(out['pulse_contrast'][context])[ci, primary]),
                    resolved_count=count(np.asarray(out['pulse_contrast'][context])[ci, primary] >= cfg['limits']['response_floor']),
                    paired_recovery_count=count(np.asarray(out['pulse_recovery'][context])[ci, primary]),
                    normalized_GNRE_instantaneous_differences=[dict(time=time,
                        profile=[dict(profile=profile,
                            coordinates=[stats(states[ci, primary, locate(context, 'pulse'), :, fi, ti, coordinate] -
                                               states[ci, primary, native, :, fi, ti, coordinate])
                                         for coordinate in range(4)])
                                 for fi, profile in enumerate(profiles)])
                        for ti, time in enumerate(times)])
        per_source.append(dict(source_clock=ci, source_dt=out['source_dt'][ci],
                               primary_solver=cfg['primary_solver'], all_preparations=P,
                               contexts=contexts))
    checks = {check['name']: check for check in result['numerical_checks']}
    numerical_names = ['solver_path', 'solver_window', 'physical_box', 'gene_budget',
        'ligand_budget', 'source_equality', 'prefix_equality', 'internal_prefix_equality',
        'boundary_continuity', 'rhs_reconstruction', 'signal_reconstruction',
        'window_reconstruction', 'root_reconstruction', 'solver_decision_disagreements']
    return dict(qualified=True, primary_solver=cfg['primary_solver'],
        preparation_unit='24 reused chemical preparations; profiles, source clocks and solvers are nested',
        producer_elapsed_seconds=result['elapsed_seconds'], cases=result['trajectory_count'],
        segments=result['solver_segments'], producer_checks=len(result['numerical_checks']),
        independent_checks=len(audit['checks']), independent_numerical_checks=len(audit['numerical_checks']),
        numerical_maxima={name: checks[name] for name in numerical_names},
        preflight=preflight, verification=verification,
        rows=[row for row in result['rows'] if row['solver'] == cfg['primary_solver']],
        robust_rows=[row for row in result['robust_rows'] if row['solver'] == cfg['primary_solver']],
        per_source=per_source, source_sensitivity=source_mismatches(out, primary),
        old_stock_reference=dict(variables=['G', 'N', 'R'],
            original_stock_fraction_upper_bound=out['passive_reference'],
            caveat='Linear-loss passive label reference, not lineage tracing or an ERK protein count'),
        support_interpretation=dict(common='intracellular memory conditional on supplied common receptor signal',
            autocrine='isolated self-ligand-supported memory, if present',
            blocked='ligand-independent regulator states, if present',
            no_auto='continuous paired-root merging is assessed; loss of strict bands alone is structurally confounded'),
        new_integrations=0, new_developmental_histories=0,
        scope='Frozen isolated compartments at fixed reference kinetics; no autonomous biological lineage, further inheritance, 3D development or experimental validation.')


def main():
    # Outcome files are read only after both independent numerical qualifications.
    result = json.loads((ROOT / 'result.json').read_text())
    audit = json.loads((ROOT / 'independent_audit.json').read_text())
    if not (result['complete'] and result['numerical_pass'] and audit['qualified']):
        raise ValueError('New outcomes are not yet qualified for descriptive interpretation')
    cfg = json.loads((ROOT / 'registration.json').read_text())
    verification_path = ROOT / 'verification.json'
    verification = json.loads(verification_path.read_text()) if verification_path.exists() else None
    preflight_path = ROOT / 'preflight.json'
    if not preflight_path.exists():
        preflight_path = ARCHIVE / 'preflight.json'
    preflight = json.loads(preflight_path.read_text())
    report = describe(cfg, result, audit, verification, preflight)
    inputs = ['registration.json', 'result.json', 'independent_audit.json']
    if verification is not None:
        inputs.append('verification.json')
    report.update(inputs={name: sha(ROOT / name) for name in inputs}, descriptor_sha256=sha(__file__))
    with (ARCHIVE / 'assessment_metrics.json').open('x') as stream:
        stream.write(json.dumps(report, indent=2, allow_nan=False) + '\n')
    print(json.dumps(dict(qualified=True, cases=report['cases'], segments=report['segments'],
        producer_checks=report['producer_checks'], independent_checks=report['independent_checks'],
        robust_rows=report['robust_rows'], source_sensitivity=report['source_sensitivity']['categorical']), indent=2))


if __name__ == '__main__':
    main()
