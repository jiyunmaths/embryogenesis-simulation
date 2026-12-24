"""Describe the finite saved challenge without new integrations or thresholds."""
import hashlib
import json
from pathlib import Path

import numpy as np

ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/local-profile-challenge-accuracy-v1')
ARCHIVE = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def stats(values):
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    return dict(min=float(values.min()), median=float(np.median(values)), max=float(values.max())) if values.size else None


def main():
    result = json.loads((ROOT/'result.json').read_text())
    audit = json.loads((ROOT/'independent_audit.json').read_text())
    verification = json.loads((ROOT/'verification.json').read_text())
    assert result['complete'] and result['numerical_pass'] and audit['qualified'] and verification['passed']
    cfg = json.loads((ROOT/'registration.json').read_text())
    out = result['readouts']
    mi = list(cfg['solvers']).index(cfg['primary_solver'])
    codes = np.asarray(out['target_codes'])
    all_codes = np.asarray(out['codes'])
    robust = [row for row in result['robust_rows'] if row['solver'] == cfg['primary_solver']]
    conditional = [row for row in result['rows'] if row['solver'] == cfg['primary_solver']]
    flags = ['effective', 'held_effective', 'held_sustained', 'sham_stable', 'sham_unstable',
             'recovered', 'persisted', 'coexpressed', 'other', 'unresolved', 'ineffective', 'ineligible']
    mismatches = {key: np.argwhere(np.asarray(out[key])[0, mi] != np.asarray(out[key])[1, mi]).tolist()
                  for key in flags}
    rows = []
    for ci in range(2):
        for di, direction in enumerate(['low', 'high']):
            table = next(row for row in conditional if row['source_clock'] == ci and row['direction'] == direction)
            eligible = np.asarray(out['eligible'])[di]
            effective = np.asarray(out['effective'])[ci, mi, di]
            stable = np.asarray(out['sham_stable'])[ci, mi, di]
            recovered = np.asarray(out['recovered'])[ci, mi, di]
            arms = {}
            for ai, arm in enumerate(cfg['arms']):
                if arm not in ['sham', direction+'_withdraw', direction+'_hold']:
                    continue
                arms[arm] = dict(
                    window_band_counts=[{name: int((row == code).sum()) for code, name in enumerate(['N', 'G', 'C', 'Other'])}
                                        for row in codes[ci, mi, :, ai, di]],
                    distance_vs_sham=[stats(values) for values in np.asarray(out['target_rms_vs_sham'])[ci, mi, :, ai, di]],
                    distance_from_source=[stats(values) for values in np.asarray(out['target_rms_from_source'])[ci, mi, :, ai, di]])
                non_target_counts = []
                for ti in range(len(cfg['readout_times'])):
                    changed = all_codes[ci, mi, ti, ai] != all_codes[ci, mi, ti, 0]
                    for pi, target in enumerate(out['targets'][di]):
                        if target >= 0:
                            changed[pi, target] = False
                    counts = changed.sum(-1)
                    non_target_counts.append(dict(counts=counts.tolist(), summary=stats(counts),
                                                  preparation_ids_with_any=np.flatnonzero(counts).tolist()))
                arms[arm]['indirect_non_target_band_changes_vs_sham'] = non_target_counts
            rows.append(dict(source_clock=ci, source_dt=out['source_dt'][ci], direction=direction,
                             all_preparations=cfg['populations'], eligible=int(eligible.sum()),
                             effective=int(effective.sum()), effective_and_stable=int((effective & stable).sum()),
                             recovered=int(recovered.sum()), flags=table['totals'], arms=arms,
                             adjacent_neighbor_rms=[stats(values) for values in np.asarray(out['neighbor_rms_vs_sham'])[ci, mi, :, di]],
                             non_target_rms=[stats(values) for values in np.asarray(out['non_target_rms_vs_sham'])[ci, mi, :, di]]))
    checks = {check['name']: check for check in result['numerical_checks']}
    report = dict(qualified=True, preflight=json.loads((ROOT/'preflight.json').read_text())['test_summary'],
                  producer_elapsed_seconds=result['elapsed_seconds'], cases=result['trajectory_count'],
                  segments=result['solver_segments'], producer_checks=len(result['numerical_checks']),
                  independent_checks=len(audit['checks']), independent_numerical_checks=len(audit['numerical_checks']),
                  numerical_maxima={name: checks[name] for name in ['solver_path', 'solver_window', 'relative_budget',
                      'physical_box', 'source_equality', 'prefix_equality', 'internal_prefix_equality',
                      'boundary_continuity', 'intervention_locality', 'rhs_reconstruction', 'transport_sum',
                      'solver_decision_disagreements']},
                  accuracy_comparison=result['accuracy_comparison'],
                  original_numerical_failure=result['original_numerical_failure'],
                  both_source_clock_robust=robust, per_source=rows, source_response_flag_mismatches=mismatches,
                  source_sensitive_preparation_ids=[np.flatnonzero(np.asarray(out['source_sensitive'])[mi, di]).tolist() for di in range(2)],
                  target_band_source_mismatches=np.argwhere(codes[0, mi] != codes[1, mi]).tolist(),
                  inputs={name: sha(ROOT/name) for name in ['registration.json', 'result.json', 'independent_audit.json', 'verification.json']},
                  descriptor_sha256=sha(__file__), new_integrations=0,
                  scope='Descriptive registered windows from all24 reused chemical preparations. Both source clocks retained; directions and solvers are not replicates; flags overlap.')
    with (ARCHIVE/'assessment_metrics.json').open('x') as stream:
        stream.write(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(json.dumps({k: v for k, v in report.items() if k not in ['both_source_clock_robust', 'per_source']}, indent=2))
    print(json.dumps(dict(robust=[{k: v for k, v in row.items() if k != 'preparations'} for row in robust],
                          per_source=[{k: v for k, v in row.items() if k not in ['arms', 'adjacent_neighbor_rms', 'non_target_rms']} for row in rows]), indent=2))


if __name__ == '__main__':
    main()
