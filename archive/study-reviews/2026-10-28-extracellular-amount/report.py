"""Build the scoped amount-kernel assessment from the independent audit."""
from pathlib import Path
import hashlib,json
here=Path(__file__).parent;review=here/'review.json';r=json.loads(review.read_text())
root=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/extracellular-amount-qualification')
p=json.loads((root/'protocol.json').read_text());s=json.loads((root/'summary.json').read_text())
sp=json.loads((root/'kernel_reference_check/protocol.json').read_text());ss=json.loads((root/'kernel_reference_check/summary.json').read_text())
sha=lambda f:hashlib.sha256(Path(f).read_bytes()).hexdigest()
assert r['all_gates_passed'] and r['saved_data_consistent']
a=dict(scoped_numerical_acceptance=True,
 accepted_scope='Frozen-equation recovery on 54 selected source paths from three existing histories; analytical closed exchange, conservative field remaps/division and second-order coupling under the registered prescribed geometry. No qualification of phase-field extracellular reconstruction or coupled 3D development.',
 independent_histories=[1101,1102,1103],new_histories=0,tests_passed=90,
 protocol_sha256=sha(root/'protocol.json'),summary_sha256=sha(root/'summary.json'),
 supplement_protocol_sha256=sha(root/'kernel_reference_check/protocol.json'),supplement_summary_sha256=sha(root/'kernel_reference_check/summary.json'),
 review_path=str(review.resolve()),review_sha256=sha(review),review_source_sha256=sha(here/'review.py'),
 saved_array_files=r['saved_paths'],frozen_source_paths=r['frozen_replays'],frozen_source_clock_pairs=len(s['clocks']),
 frozen_max_log=r['frozen_max_log'],solver_max_log=r['solver_max_log'],source_clock_max_log=r['source_clock_max_log'],
 direct_kernel_analytic_relative_max=r['direct_kernel_analytic_relative_max'],closed_amount_drift_max=r['direct_kernel_amount_drift_max'],
 event_amount_error=r['event_amount_error'],coordinate_log=r['coordinate_log'],independent_concentration_log=r['independent_concentration_log'],
 continuous_amount_budget_error=r['continuous_amount_budget_error'],coupling_steps=r['coupling_steps'],coupling_errors=r['coupling_errors'],coupling_error_ratios=r['coupling_error_ratios'],
 initial_wall_seconds=s['seconds'],supplement_wall_seconds=ss['seconds'],output_bytes=sum(f.stat().st_size for f in root.rglob('*') if f.is_file()))
Path('docs/extracellular_amount_assessment.json').write_text(json.dumps(a,indent=2)+'\n')
table_rows=[]
for i,(dt,err) in enumerate(zip(a['coupling_steps'],a['coupling_errors'])):
    ratio='—' if i==0 else format(a['coupling_error_ratios'][i-1],'.3f')
    table_rows.append(f'| {dt:g} | {err:.6g} | {ratio} |')
table='\n'.join(table_rows)
text=f'''# Extracellular amount bookkeeping: scoped qualification

**The amount kernel passes the registered numerical tests for changing volumes,
conservative remapping and division.** It reproduces the accepted frozen N/G/F
model, preserves the declared molecule and cell-capacity budgets, and converges
at second order under prescribed geometric forcing. This is a numerical result;
it does not establish a new developmental mechanism or qualify a physical
extracellular reconstruction from cell phase fields.

## Implemented behavior

The reusable [CPU kernel](../embryo/extracellular_amount.py) stores V*N, V*G and
E*F. Concentrations are recovered using current positive cell/extracellular
volumes. Changing volume alone therefore dilutes or concentrates molecules
without creating them. Secretion q and uptake U remain attached to cells rather
than automatically scaling with extracellular space.

Field remaps transfer amounts through a declared nonnegative matrix with columns
summing to one. Division partitions intracellular amounts, cell volume, q and U
between daughters, and separately partitions extracellular capacity and ligand.
The cell and space fractions can differ. Both daughters initially retain the
mother's concentrations without added noise. A new exchange graph is required
from the caller; the kernel does not invent anatomical connections. Cell removal
preserves extracellular ligand while deleting the removed cell's source and
uptake. Invalid capacities, maps and partition fractions are rejected.

Intracellular dilution during volume changes and conservative q/U inheritance
are explicit modeling choices. Their numerical consistency does not establish
how receptor synthesis, intracellular regulation or membrane area behave in
an embryo. The previous clearance-split uncertainty remains.

## Frozen recovery

Ninety focused tests pass. The [registered qualification](extracellular_amount.md)
replays 54 accepted source paths: first removal in each high/low/mixed class,
three clearance splits, three existing histories and both source clocks. Every
path runs for the full original 240 units with independent Radau/BDF solves.
All full-path checks and final profile labels agree with the accepted model.
These are 27 paired source-clock comparisons nested in three histories, not
new embryos or new scientific replication.

Maximum concentration log discrepancy against the saved frozen paths is
**{a['frozen_max_log']:.3g}** (limit 1e-5). New solver discrepancy is
{a['solver_max_log']:.3g}; source-clock discrepancy is {a['source_clock_max_log']:.3g}
(limit 0.01). This qualifies the coordinate change on the selected paths, not
every parameter regime or possible biological trajectory.

## Conservation and independent references

| Check | Largest error | Registered limit |
| --- | ---: | ---: |
| Direct kernel versus exact diffusion references | {a['direct_kernel_analytic_relative_max']:.3g} relative | 1e-8 |
| Total ligand drift, closed exchange | {a['closed_amount_drift_max']:.3g} relative | 1e-10 |
| Remap/division budgets, including V/E/q/U | {a['event_amount_error']:.3g} relative | 1e-10 |
| Saved amount versus concentration-coordinate references | {a['coordinate_log']:.3g} max log | 1e-7 |
| Independently integrated concentration reference | {a['independent_concentration_log']:.3g} max log | 1e-7 |
| Smooth source-minus-loss amount budget | {a['continuous_amount_budget_error']:.3g} relative | 1e-10 |

The four analytical cases cover expanding, fixed and contracting extracellular
capacities, plus a change in graph support. All use exact matrix-exponential
references. The coupled reference adds changing cell volumes, separate secretion/
uptake, a nontrivial field remap and unequal division. The independent
concentration equations explicitly include both intracellular and extracellular
dilution. Source, bulk-loss and uptake integrals independently close the smooth
ligand budget; discrete events conserve the registered amounts.

The [audit notes](../archive/study-reviews/2026-10-28-extracellular-amount/review_notes.md)
record two corrections: a 2.78e-17 amount/concentration representation roundtrip
was checked by reproducing its exact arithmetic, and a separate registered
supplement executed the kernel itself against analytical references initially
generated with a direct matrix RHS. No simulation output, reference forcing,
horizon or registered gate was changed.

## Accuracy of geometry coupling

The reference stepper evaluates prescribed geometry at each interval's midpoint
and integrates the stiff amount equations with Radau. It lands exactly on remap
and division events. This tests the chemical response to supplied geometry;
it is not a mechanics solver or a time-accuracy guarantee for a future coupled
phase-field update.

| Geometry timestep | Maximum sampled concentration log error | Improvement from halving timestep |
| --- | ---: | ---: |
{table}

The three ratios are approximately four, meeting the registered second-order
screen. The finest error is **{a['coupling_errors'][-1]:.3g}**, below the 0.001 limit.
The coarsest step does not meet that absolute target; the accepted statement is
convergence and the finest-step result on this reference problem, not acceptance
of every listed timestep for development.

## Scope and next step

The main run took {a['initial_wall_seconds']:.1f} seconds and the direct-kernel supplement
{a['supplement_wall_seconds']:.1f} seconds on CPU. Outputs occupy {a['output_bytes']/1e6:.1f} MB on data4.
The separate [saved-data review](../archive/study-reviews/2026-10-28-extracellular-amount/review.py)
checks 91 array files, including event records, source/input hashes, analytical
formulas, final labels, independent concentration dynamics and every declared
event budget. The live GPU code and developmental defaults remain unchanged.

The next bounded task is to supply an existing simulated geometry trajectory to
this kernel, with a declared extracellular-capacity/contact-route proxy and
explicit transfers at divisions. Compare that prescribed replay with frozen
geometry and refine the replay clock before enabling chemical feedback onto
mechanics. Numerical conservation alone does not validate extracellular porosity,
fluid channels, advection, cavity transport or spatial accuracy of remapping.
Those physical closures and the clearance split remain explicit uncertainties.

[Machine-readable assessment](extracellular_amount_assessment.json) and
[full review](../archive/study-reviews/2026-10-28-extracellular-amount/review.json)
contain the acceptance scope and provenance.
'''
Path('docs/extracellular_amount_assessment.md').write_text(text)
Path('docs/extracellular_amount_launch.json').write_text(json.dumps(dict(root=str(root),registered_utc=p['created_utc'],supplement_registered_utc=sp['created_utc'],
 workers=3,completed=True,backend='CPU amount-coordinate reference kernel',assessment='docs/extracellular_amount_assessment.json'),indent=2)+'\n')
print(json.dumps(a,indent=2))
