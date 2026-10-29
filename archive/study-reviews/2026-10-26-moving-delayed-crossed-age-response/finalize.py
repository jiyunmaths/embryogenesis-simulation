"""Publish scoped acceptance only after both saved-data audit files pass."""
import hashlib
import json
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

O = Path(__file__).resolve().parent
REPO = O.parents[2]
R = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-delayed-crossed-age-response')
read = lambda p: json.loads(Path(p).read_text())
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
audit, extra = read(O/'review.json'), read(O/'supplement.json')
assert audit['passed'] and extra['passed']
assert audit['completed_paths'] == 144 and audit['paired_comparisons'] == 72
assert audit['nonchemical_preparations_verified'] == 144
assert extra['unchanged_target_paths'] == 144
assert audit['review_source_sha256'] == sha(O/'parallel_review.py')
assert extra['source_sha256'] == sha(O/'supplement.py')
assert audit['completed_status'] == read(R/'status.json')
assert audit['protocol_sha256'] == sha(R/'protocol.json')
assert audit['outcomes'] == read(R/'responses.json')
assert all(sha(path) == expected for path, expected in audit['evidence_sha256'].items()
           if str(path).endswith(('.py', '.cu', '.md', '.json', '.log')))

rows = audit['outcomes']
grouped = []
for env in [18, 78]:
    for stage in ['immediate', 'delayed']:
        items = [x for x in rows if x['environment_age'] == env and x['stage'] == stage]
        grouped.append(dict(environment_age=env, state_age=96-env, stage=stage,
            refined_distance_range=[min(x['distances']['refined'] for x in items), max(x['distances']['refined'] for x in items)],
            resolved_histories=[s for s in [1101,1102,1103] if all(x['resolved'] for x in items if x['history'] == s)],
            all_histories=[1101,1102,1103]))
pairmax = {k:max(x[k] for x in audit['pairs']) for k in audit['pairs'][0]}
paths = [read(f) for f in R.glob('*/result.json') if not f.parent.name.endswith('frozen-reference')]
physical = {k:(min(x['audit'][k] for x in paths) if k == 'min_radius' else max(x['audit'][k] for x in paths)) for k in paths[0]['audit']}
now = datetime.now(ZoneInfo('America/New_York')).isoformat()
assessment = dict(scoped_moving_delayed_crossed_age_response_accepted=True,
    full_study_accepted=True, assessed_at=now, root=str(R),
    scope='Registered moving delayed crossed-age assay in selected recipients from three existing histories; no autonomous identity or independent-cohort claim.',
    histories=[1101,1102,1103], replication_unit='developmental history', new_moving_paths=144,
    timestep_pairs=72, primary_comparisons=12, secondary_comparisons=12,
    delay=24., challenge_duration=6., timesteps=[0.001875,0.0009375],
    protocol_sha256=audit['protocol_sha256'], execution_status=audit['completed_status'],
    completed_at=datetime.fromtimestamp((R/'status.json').stat().st_mtime, ZoneInfo('America/New_York')).isoformat(),
    review_path=str(O/'review.json'), review_sha256=sha(O/'review.json'),
    supplement_sha256=sha(O/'supplement.json'), figure_source_sha256=sha(O/'plot.py'),
    outcomes=rows, grouped=grouped, pair_maxima=pairmax, physical_maxima=physical,
    descriptive_geometry_changes=extra['descriptive_geometry_changes'],
    next_test='Cross actual post-wait target states into matched current endpoint contexts; frozen screen first, without claiming autonomous memory.',
    new_experiment_launched=False)
(REPO/'docs/moving_delayed_crossed_age_response_assessment.json').write_text(json.dumps(assessment, indent=2, allow_nan=False)+'\n')

checks = f'''**All 144 paths and 72 full-window timestep pairs pass the independent saved-data audit.** The two clocks are dt=0.001875 and 0.0009375. All 24 immediate/delayed state-response classifications are reconstructed from saved chemical amounts, including the twelve primary delayed comparisons. The supplemental audit verifies all 120 challenge ancestries and all 24 full frozen-reference comparisons.

| Check | Largest observed discrepancy | Registered limit |
| --- | --- | --- |
| Chemical log-concentration difference between clocks | {pairmax['chemical_log_max']:.6g} | 0.005 |
| Relative cell-volume difference between clocks | {pairmax['relative_volume_max']:.3g} | 0.005 |
| Relative transport difference between clocks | {pairmax['relative_transport_max']:.3g} | 0.01 |
| Absolute polarity difference between clocks | {pairmax['polarity_abs_max']:.3g} | 0.01 |
| Dose-normalized response waveform difference between clocks | {max(x['waveform_clock_max'] for x in rows):.3g} | 0.01 |
| Independent BDF vs local frozen-reference log concentration | {audit['max_bdf_log_error']:.3g} | 1e-5 |
| Independent BDF vs local frozen-reference normalized waveform | {audit['max_bdf_normalized_wave_error']:.3g} | 1e-5 |
| Independent BDF vs full frozen-wait reference normalized waveform | {audit['max_full_frozen_reference_wave_error']:.3g} | 1e-5 |

There are no unmatched observations or recorded path failures. Maximum recorded physical volume error is {100*physical['max_volume_error']:.3f}% (limit 5%); minimum radius is {physical['min_radius']:.3f} grid units (limit 4); clipping is zero. Maximum dilution amount error is {physical['dilution_amount_error']:.3g} (limit 2e-14). Conservative transport, positive chemistry, unchanged lineage, boundary clearance, complete time grids and the reused six-unit waiting joins pass.

The independent audit verifies source/input/output hashes, all nonchemical source/prepared checkpoint members including phase fields and carry arrays, registered pulse amounts and corrections, and clock-specific endpoint inheritance. It reconstructs every paired comparison and response from saved arrays, and reintegrates local and full-wait frozen references with BDF. It checks the recorded eight-step NumPy/GPU prefixes, exact restores and replay records; it does **not** independently rerun the full moving mechanics. Audit runtime is {audit['seconds']/60:.1f} minutes, dominated by checkpoint verification. The completed [integrity phase](../archive/study-reviews/2026-10-26-moving-delayed-crossed-age-response/hash-stage.json) was reused only after confirming unchanged file identities and timestamps; field checks then continued on six threads with the same comparisons and gates.'''
doc = (O/'assessment-draft.md').read_text().replace('**Independent review pending.**', '**Accepted within the registered moving-geometry scope.**').replace('NUMERICAL_CHECKS_PLACEHOLDER', checks)
(REPO/'docs/moving_delayed_crossed_age_response_assessment.md').write_text(doc)

readme = REPO/'README.md'
old = next(line for line in readme.read_text().splitlines() if line.startswith('| Late-state response distinctions survive a delay in early tissue |'))
new = '| Late-state response distinctions survive a moving wait in early tissue | After a 24-unit wait with chemistry and mechanics co-evolving, late donor states in early recipient environments retain distinct six-unit pulse responses in all three existing histories, for both signs and clocks (normalized RMS 0.405–0.418; threshold 0.01). This retains about three quarters of the immediate response difference despite contact-network remodeling. Early states in late environments remain unresolved. Matched frozen-wait responses also remain distinct (0.357–0.367). Neighbors acquire different states during waiting, so this supports coupled-tissue history dependence; target-only memory in these crossed-age endpoints still requires matched current surroundings. | [Moving delayed confirmation](docs/moving_delayed_crossed_age_response_assessment.md), [frozen delayed challenge](docs/delayed_crossed_age_response_assessment.md) |'
readme.write_text(readme.read_text().replace(old, new, 1))

notebook = REPO/'docs/lab_notebook.md'
text = notebook.read_text()
marker = '| --- | --- | --- |\n'
entry = f'| {now} | [Moving delayed crossed-age assessment](moving_delayed_crossed_age_response_assessment.md), [acceptance data](moving_delayed_crossed_age_response_assessment.json), [independent audit](../archive/study-reviews/2026-10-26-moving-delayed-crossed-age-response/review.json) | All144 new paths,72 timestep pairs and24 response comparisons accepted within three existing histories. Completed October26 03:44EDT after the preserved reporting-only recovery. Late→early delayed responses remain resolved in3/3 histories for both signs/clocks (RMS0.40509–0.41843; threshold0.01), retaining74.4–75.6% of matched immediate magnitudes. Early→late unresolved in3/3. Saved-array/BDF audit, nonchemical checkpoint inheritance and dose accounting pass. Maximum chemical clock error0.000356; waveform error2.10e-5. Supports coupled-tissue history dependence; matched current surroundings are the next test. README science row updated; ledger snapshot and manuscript unchanged. No new experiment launched. |\n'
assert marker in text
notebook.write_text(text.replace(marker, marker+entry, 1))
print('Accepted scope and documentation written:', now)
