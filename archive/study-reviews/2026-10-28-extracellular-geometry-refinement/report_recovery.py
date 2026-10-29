"""Assess the recovered suite after the unchanged independent saved-data audit."""
from pathlib import Path
import hashlib
import json
import shutil
import numpy as np

HERE = Path(__file__).resolve().parent
read = lambda f: json.loads(Path(f).read_text())
sha = lambda f: hashlib.sha256(Path(f).read_bytes()).hexdigest()
parent = Path(read('docs/extracellular_geometry_refinement_config.json')['root'])
root = parent/'chemistry-recovery'
r = read(HERE/'review-recovery.json')
s = read(root/'summary.json')
gs = read(parent/'geometry-summary.json')
p = read(root/'protocol.json')
assert r['saved_data_consistent'] and r['geometry_reproduced']
assert sha(root/'protocol.json') == r['protocol_sha256']
assert sha(root/'summary.json') == r['summary_sha256']
for group in ('source_sha256', 'input_sha256'):
    for f, h in p[group].items():
        assert sha(f) == h, f

failures = [dict(job=x['key'], check=k) for x in r['results'] for k, v in x['checks'].items() if not v]
failures.extend(x for x in r['comparisons'] if not x['passed'])
agreement = []
previous = parent/'chemistry'
for result in s['results']:
    job = result['job']['key']
    old_result = previous/job/'result.json'
    if not old_result.exists():
        continue
    before = read(old_result)
    for name, f in before['files'].items():
        if name == 'frozen16':
            continue
        with np.load(f['path']) as old, np.load(result['files'][name]['path']) as new:
            np.testing.assert_array_equal(old['times'], new['times'])
            agreement.append(dict(job=job, path=name, max_log=float(abs(np.log(old['leaf']/new['leaf'])).max())))
maxima = {k: max(x['maxima'][k] for x in r['results']) for k in r['results'][0]['maxima']}
maximum_step = max(e[-1] for x in r['results'] if (e := x['refinement_errors']))
record = dict(scoped_numerical_acceptance=r['all_gates_passed'], independent_histories=[1101], new_histories=0,
              accepted_scope='One-history, 12-unit prescribed event-resolved extracellular proxy; no regulatory feedback to mechanics or biological identity claim.'
              if r['all_gates_passed'] else 'Failed refinement; only individually passing checks are supported.',
              geometry_reproduced=True, recovery=p['recovery'], recovery_root=str(root), failures=failures,
              comparisons=r['comparisons'], diagnostics=r['diagnostics'], results=r['results'], maxima=maxima,
              maximum_finest_step_log=maximum_step, original_completed_path_agreement=agreement,
              geometry_seconds=gs['seconds'], chemical_seconds=s['seconds'], review_seconds=r['seconds'],
              protocol_sha256=r['protocol_sha256'], summary_sha256=r['summary_sha256'],
              geometry_protocol_sha256=sha(parent/'geometry-protocol.json'), geometry_summary_sha256=sha(parent/'geometry-summary.json'),
              review_path=str(HERE/'review-recovery.json'), review_sha256=sha(HERE/'review-recovery.json'),
              review_source_sha256=sha(HERE/'review.py'), report_source_sha256=sha(__file__),
              focused_tests=dict(passed=110, skipped=2, seconds=10.90))
Path('docs/extracellular_geometry_refinement_assessment.json').write_text(json.dumps(record, indent=2)+'\n')
rows = []
for x in sorted(r['results'], key=lambda x: x['key']):
    finest = '—' if not x['refinement_errors'] else f"{x['refinement_errors'][-1]:.6g}"
    rows.append(f"| {x['key']} | {x['solver_log']:.3g} | {finest} | {x['maxima']['concentration_log']:.3g} | {'Pass' if x['passed'] else '**Fail**'} |")
comparisons = '\n'.join(f"| {x['kind']} | {x['start']} {x.get('arm', '')} | {x['max_log']:.6g} | {'Pass' if x['passed'] else '**Fail**'} |" for x in r['comparisons'])
profiles = []
for x in r['results']:
    if x['key'].startswith('refined_') and not x['key'].endswith(('_s2', '_s4')):
        a = x['profiles']['0.2/0.8']
        profiles.append(f"| {x['key'].removeprefix('refined_')} | {a['N_high']} | {a['G_high']} | {a['intermediate']} | {a['same_profile']}/{a['initially_resolved_descendants']} | {x['final_N_log_sd']:.4f} |")
diagnostics = '\n'.join(f"| {x['start']} | {x['snapshot_015_03']:.6g} | {x['event_graph_effect_at_03']:.6g} | {x['final_moving_vs_division_only']:.6g} |" for x in r['diagnostics'])
outcome = 'passes the registered bounded numerical screens' if r['all_gates_passed'] else 'does not pass all registered numerical screens'
text = f'''# Dense division-geometry replay assessment

The recovered follow-up **{outcome}**. Both GPU geometry paths reproduce exactly:
all 82 old observations, all 32 event audits and both complete endpoint states
match the accepted inputs. Denser recording changed neither mechanics nor the
division schedule. The prior sparse replay remains failed.

The [registered study](extracellular_geometry_refinement.md) reuses **one history
(1101)**. Two clocks, two chemical preparations and the control/sampling branches
are nested comparisons, not independent histories. The extracellular capacity
is the declared proxy E=0.1 V; chemistry is replayed on prescribed geometry and
does not feed back onto mechanics. Initial N/G/F profiles are transplanted into
a mature geometry at physical time 258, followed through 16-to-32 cleavage to
time 270. The near-uniform and patterned preparations answer different questions.

## Recovery and provenance

The first CPU attempt stopped on a roundoff-sized negative conductance at a
vanishing edge. The [documented repair](extracellular_geometry_recovery.md) uses
convex linear interpolation instead of slope-form subtraction. It changes no
model equation, acceptance limit, timestep, preparation or horizon, and does not
clip conductances. All original files remain intact. All twelve CPU jobs were
regenerated in `chemistry-recovery`; no GPU rerun was needed. Against the ten
previously completed cases, the largest saved-path change is
{max(x['max_log'] for x in agreement):.3g} in log concentration.

The independent audit is unchanged: it reconstructs geometry separately using
`numpy.interp`, solves concentration equations with dilution, and checks ligand
production/loss balances and division maps. The focused suite passes 110 tests;
two opt-in CUDA component tests are skipped. The actual GPU path and endpoint
reproduction checks passed separately.

## Numerical checks

| Replay | Radau/BDF max log | Finest midpoint max log | Independent concentration max log | Result |
| --- | ---: | ---: | ---: | --- |
{chr(10).join(rows)}

The midpoint steps are 0.01875, 0.009375 and 0.0046875. The largest finest-step
error is **{maximum_step:.6g}**, against the unchanged **0.001** limit.
Maximum independent concentration error is {maxima['concentration_log']:.3g},
event amount error {maxima['event_relative']:.3g}, continuous ligand-budget
residual {maxima['budget_relative']:.3g}, and frozen-equivalence error
{maxima['frozen_log']:.3g}. Their limits are 1e-5, 1e-10, 1e-8 and 1e-5.

| Comparison | Preparation | Maximum log discrepancy | Result |
| --- | --- | ---: | --- |
{comparisons}

The common-sample comparison limit is **0.01**. Both sides of all division
events are retained. Agreement at these spacings is a bounded accuracy screen,
not proof of an asymptotic convergence order or of arbitrary sampling accuracy.

| Diagnostic | 0.15 vs 0.3 spacing | Adding measured event graphs at 0.3 | Final moving vs division-only |
| --- | ---: | ---: | ---: |
{diagnostics}

These diagnostics use maximum absolute log concentration differences. They are
not substitute acceptance gates; the event-graph diagnostic changes the former
assumption that division graphs could be inferred across sparse snapshots.
Both 0.15-versus-0.3 differences still exceed 0.01, although the registered
0.075-versus-0.15 comparisons pass. Adding the measured event graphs at fixed
0.3 spacing changes the near-uniform trajectory by about 0.171 log units.
Event resolution therefore matters independently of the chemistry timestep;
passing mechanics-clock agreement alone would not have detected this issue.

## What the profiles show

The refined-clock, dense-geometry reference gives the following descriptive
profiles at the declared 0.2/0.8 N thresholds with the G condition also applied:

| Preparation and geometry | N-high | G-high | Intermediate | Same initially resolved profile / eligible descendants | SD(log N) |
| --- | ---: | ---: | ---: | ---: | ---: |
{chr(10).join(profiles)}

A 0/0 entry means that the near-uniform preparation had no initially resolved
profiles; it is not a failed-retention count. The full 0.15/0.85 and 0.25/0.75
threshold checks are retained in the JSON. Patterned-start retention and the
moving near-uniform counts agree at all three threshold settings and both
mechanics clocks. In the near-uniform division-only control, the stricter
0.15/0.85 setting gives 16 N-high, 14 G-high and two intermediate profiles;
its 18/14 count is therefore threshold-dependent. Daughter profiles are compared with
their initial maternal profiles after the entire 12-unit window, not merely
with copied concentrations at birth. Counts alone do not measure differences
in expression amplitude or response: the patterned moving/control endpoints
differ by about 0.348 in maximum log concentration despite retaining the same
profile counts.

This supports a bounded formation-versus-retention observation in the regulatory
comparator under recorded division geometry. It does not establish committed
identity, autonomous memory, population-level inheritance, biological transport
accuracy, or development from a zygote under the regulatory equations. The
endpoint is not assumed to be a steady state. Receptor/polarity inheritance and
physical extracellular spaces remain prescribed rather than validated.

The next implementation test is online amount-based chemistry over this same
division window, initially with mechanics independent of the regulatory circuit,
compared against this reference. A declared chemistry-to-mechanics law and its
controls are a separate scientific intervention; do not infer that feedback has
already been tested here.

GPU recording: {gs['seconds']/60:.1f} minutes. Recovered CPU chemistry:
{s['seconds']:.1f} seconds. Independent audit: {r['seconds']:.1f} seconds.
Geometry output is compact; existing large checkpoints were read, not duplicated.

[Machine-readable assessment](extracellular_geometry_refinement_assessment.json) ·
[Independent review](../archive/study-reviews/2026-10-28-extracellular-geometry-refinement/review-recovery.json).
'''
Path('docs/extracellular_geometry_refinement_assessment.md').write_text(text)
launch = read('docs/extracellular_geometry_refinement_launch.json')
launch.update(stage='complete_reviewed_after_cpu_recovery', completed=True, reviewed_utc=r['reviewed_utc'],
              scoped_numerical_acceptance=r['all_gates_passed'], recovery_root=str(root),
              recovery_protocol_sha256=r['protocol_sha256'], assessment='docs/extracellular_geometry_refinement_assessment.json')
Path('docs/extracellular_geometry_refinement_launch.json').write_text(json.dumps(launch, indent=2)+'\n')
assert not (parent/'status-before-recovery.json').exists()
shutil.copy2(parent/'status.json', parent/'status-before-recovery.json')
status = dict(state='complete_reviewed', recovered=True, passed=r['all_gates_passed'], root=str(root), review=str(HERE/'review-recovery.json'))
for path in (parent/'status.json', root/'status.json'):
    path.write_text(json.dumps(status, indent=2)+'\n')
print(json.dumps(dict(accepted=r['all_gates_passed'], failures=failures, maxima=maxima, finest=maximum_step), indent=2))
