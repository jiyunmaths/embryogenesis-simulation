"""Report completed numerical gates without promoting identity/feedback claims."""
from pathlib import Path
import json,hashlib

here=Path(__file__).resolve().parent
read=lambda f:json.loads(Path(f).read_text())
sha=lambda f:hashlib.sha256(Path(f).read_bytes()).hexdigest()
root=Path(read('docs/online_regulation_config.json')['root'])
r=read(here/'review.json');p=read(root/'protocol.json');s=read(root/'summary.json')
assert r['saved_data_consistent'] and r['protocol_sha256']==sha(root/'protocol.json') and r['summary_sha256']==sha(root/'summary.json')
failures=[dict(clock=x['clock'],start=x['start'],check=k) for x in r['results'] for k,v in x['checks'].items() if not v]
failures.extend(x for x in r['source_clock'] if not x['passed'])
for x in s['results']:
    failures.extend(dict(clock=x['clock'],**v) for v in x['comparisons'] if not v['passed'])
record=dict(scoped_numerical_acceptance=r['all_gates_passed'],failures=failures,review=r,
    review_path=str(here/'review.json'),review_sha256=sha(here/'review.json'),
    scope='One history, one generation, two preparations; regulatory chemistry has no mechanics feedback.',
    preflight=read(root/'preflight.json'),mechanics_seconds=s['seconds'])
Path('docs/online_regulation_assessment.json').write_text(json.dumps(record,indent=2)+'\n')
rows=[]
for x in r['results']:
    y=x['profiles']['0.2/0.8']
    rows.append(f"| {x['clock']} {x['start']} | {max(x['native_reference_log'].values()):.6g} | {x['substep_log']:.6g} | {x['solver_log']:.3g} | {y['N_high']}/{y['G_high']}/{y['intermediate']} | {'Pass' if x['passed'] else '**Fail**'} |")
outcome='passes' if r['all_gates_passed'] else '**does not pass**'
text=f'''# Online regulatory chemistry assessment

The bounded integration test {outcome} all registered numerical gates.
It reuses history 1101 over physical time 258–270, with 16-to-32 cleavage.
There are no new developmental histories and no regulatory feedback to mechanics.
Both original mechanical trajectories reproduce exactly, including their
observations, division audits and complete endpoint fields/corrections/RNGs.

PyTorch float64 amounts and compensated SSP-RK2 updates run alongside the
unchanged optimized CUDA mechanics. Each realized division partitions amounts,
secretion and uptake; the live chemistry uses no future daughter information.
The [registered design](online_regulation.md) fixes the parameters and gates.

| Clock and preparation | Half-step vs native-geometry reference, max log | Full/half step, max log | Independent Radau/BDF max log | N-high/G-high/intermediate | Result |
| --- | ---: | ---: | ---: | ---: | --- |
{chr(10).join(rows)}

The same-geometry chemical limit is 0.001. Comparison with the older 0.075
recorded-geometry replay and between mechanical clocks uses 0.01, since those
also include geometric sampling/time differences. The independent reference
solves concentration equations with dilution on the saved native-step geometry;
source/loss budgets and both sides of division are checked separately.
All failures and profile-threshold sensitivity are retained in the JSON.

This test concerns integration accuracy and conditional regulatory profiles.
It does not establish autonomous identity, feedback-driven shape organization,
physical extracellular transport accuracy or development from a zygote under
the regulatory equations. The initial profiles are transplanted into a mature
geometry; E=0.1 V and inherited secretion/uptake remain explicit assumptions.
Do not compare profile retention with the older GM inheritance result as a
matched kinetics experiment: the preparation and follow-up duration differ.

Online mechanics/chemistry elapsed {s['seconds']/60:.1f} minutes; the independent
audit took {r['seconds']/60:.1f} minutes. No feedback experiment was queued.

[Machine-readable assessment](online_regulation_assessment.json) ·
[Independent review](../archive/study-reviews/2026-10-28-online-regulation/review.json).
'''
Path('docs/online_regulation_assessment.md').write_text(text)
status=dict(state='complete_reviewed',passed=r['all_gates_passed'],reviewed_utc=r['reviewed_utc'],assessment='docs/online_regulation_assessment.json')
(root/'status.json').write_text(json.dumps(status,indent=2)+'\n')
launch=Path('docs/online_regulation_launch.json')
if launch.exists():
    data=read(launch);data.update(status);launch.write_text(json.dumps(data,indent=2)+'\n')
print(json.dumps(status,indent=2))
