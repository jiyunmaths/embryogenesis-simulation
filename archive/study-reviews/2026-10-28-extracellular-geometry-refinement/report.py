"""Write the final numerical assessment only after the independent audit."""
from pathlib import Path
import json,hashlib

here=Path(__file__).parent
read=lambda f:json.loads(Path(f).read_text())
sha=lambda f:hashlib.sha256(Path(f).read_bytes()).hexdigest()
root=Path(read('docs/extracellular_geometry_refinement_config.json')['root'])
r=read(here/'review.json');s=read(root/'chemistry/summary.json');gs=read(root/'geometry-summary.json')
assert r['saved_data_consistent'] and r['geometry_reproduced']
failures=[dict(job=x['key'],check=k) for x in r['results'] for k,v in x['checks'].items() if not v]
failures.extend(x for x in r['comparisons'] if not x['passed'])
record=dict(scoped_numerical_acceptance=r['all_gates_passed'],independent_histories=[1101],new_histories=0,
    accepted_scope='One-history, 12-unit prescribed event-resolved extracellular proxy; no coupled regulatory mechanics or biological identity claim.' if r['all_gates_passed'] else 'Failed refinement; only individually passing reference checks are supported.',
    geometry_reproduced=True,failures=failures,comparisons=r['comparisons'],diagnostics=r['diagnostics'],results=r['results'],
    geometry_seconds=gs['seconds'],chemical_seconds=s['seconds'],review_seconds=r['seconds'],
    protocol_sha256=r['protocol_sha256'],summary_sha256=r['summary_sha256'],
    geometry_protocol_sha256=sha(root/'geometry-protocol.json'),geometry_summary_sha256=sha(root/'geometry-summary.json'),
    review_path=str((here/'review.json').resolve()),review_sha256=sha(here/'review.json'),review_source_sha256=sha(here/'review.py'))
Path('docs/extracellular_geometry_refinement_assessment.json').write_text(json.dumps(record,indent=2)+'\n')
rows=[]
for x in sorted(r['results'],key=lambda x:x['key']):
    finest='—' if not x['refinement_errors'] else f"{x['refinement_errors'][-1]:.6g}"
    rows.append(f"| {x['key']} | {x['solver_log']:.3g} | {finest} | {x['maxima']['concentration_log']:.3g} | {'Pass' if x['passed'] else '**Fail**'} |")
comparisons='\n'.join(f"| {x['kind']} | {x['start']} {x.get('arm','')} | {x['max_log']:.6g} | {'Pass' if x['passed'] else '**Fail**'} |" for x in r['comparisons'])
outcome='passes the registered bounded numerical screens' if r['all_gates_passed'] else 'does not pass all registered numerical screens'
text=f'''# Dense division-geometry replay assessment

The follow-up **{outcome}**. The two original geometry paths reproduce exactly:
all 82 old observations, all 32 event audits and both complete endpoint states
match the accepted inputs. Denser recording changed neither the mechanics nor
the division schedule. The prior failed replay remains failed.

This [registered study](extracellular_geometry_refinement.md) reuses one history,
two numerical clocks and the same near-uniform/patterned chemical preparations.
It records geometry every 0.075 units, and measured graphs on both sides of every
division. Graph interpolation now stops at each event. The extracellular volume
and contact transport laws remain illustrative proxies. The three midpoint
steps are 0.01875, 0.009375 and 0.0046875; the accuracy target remains 0.001.

## Independent numerical checks

| Replay | Radau/BDF max log | Finest midpoint max log | Independent concentration max log | Result |
| --- | ---: | ---: | ---: | --- |
{chr(10).join(rows)}

| Comparison | Preparation | Maximum log discrepancy | Result |
| --- | --- | ---: | --- |
{comparisons}

The common-sample comparison limit is 0.01. Both sides of every event and all
conservation checks are retained in the [machine-readable assessment](extracellular_geometry_refinement_assessment.json).
The independent audit solves concentration equations with dilution and separately
reconstructs the event graphs. The 0.15-versus-0.3 comparison and the effect of
adding measured event graphs to the old 0.3 reconstruction are diagnostics,
not substitutes for the finest sampling gate. No gate or horizon was changed.

## Scope

There is one reused developmental history and no new independent history.
Numerical agreement does not establish a biological transport closure, autonomous
identity, ongoing formation from a zygote, or regulatory feedback onto mechanics.
Initial N/G/F states were transplanted into a mature starting geometry. The
12-unit endpoint is not automatically a steady state or committed fate.
Profile counts and threshold sensitivity are descriptive and retained in the JSON.

GPU recording: {gs['seconds']/60:.1f} minutes. CPU chemistry: {s['seconds']:.1f}
seconds. Independent audit: {r['seconds']:.1f} seconds. Geometry output consists
of compact records; existing large checkpoints were read rather than duplicated.
The retained preflight record documents an unchanged digest/write helper check
after a historical CPU dispatcher hash mismatch; all GPU numerical sources match.

[Independent review](../archive/study-reviews/2026-10-28-extracellular-geometry-refinement/review.json).
'''
Path('docs/extracellular_geometry_refinement_assessment.md').write_text(text)
launch=read('docs/extracellular_geometry_refinement_launch.json')
launch.update(stage='complete_reviewed',completed=True,reviewed_utc=r['reviewed_utc'],
              scoped_numerical_acceptance=r['all_gates_passed'],assessment='docs/extracellular_geometry_refinement_assessment.json')
Path('docs/extracellular_geometry_refinement_launch.json').write_text(json.dumps(launch,indent=2)+'\n')
print(json.dumps({k:v for k,v in record.items() if k!='results'},indent=2))
