"""Assess the registered replay without promoting failed screens to acceptance."""
from pathlib import Path
import hashlib,json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

here=Path(__file__).parent
root=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/extracellular-geometry-replay')
read=lambda p:json.loads(Path(p).read_text())
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
r=read(here/'review.json');p=read(root/'protocol.json');s=read(root/'summary.json')
assert r['saved_data_consistent']
for rec in r['results']:
    assert all(value for key,value in rec['checks'].items() if key!='finest')
failures=[dict(job=x['key'],check=k) for x in r['results'] for k,v in x['checks'].items() if not v]
failures.extend(x for x in r['comparisons'] if not x['passed'])
maxima={k:max(x['maxima'][k] for x in r['results']) for k in r['results'][0]['maxima']}
a=dict(scoped_moving_replay_acceptance=r['all_gates_passed'],bookkeeping_and_reference_checks_passed=True,
       accepted_scope='Amount transfer and independent integration on the declared offline reconstruction. Moving replay is not qualified: patterned-start coupling timestep and snapshot sampling screens fail.',
       independent_histories=[1101],new_histories=0,tests_passed=95,jobs=10,solver_paths=56,
       protocol_sha256=sha(root/'protocol.json'),summary_sha256=sha(root/'summary.json'),
       review_path=str((here/'review.json').resolve()),review_sha256=sha(here/'review.json'),review_source_sha256=sha(here/'review.py'),
       maxima=maxima,solver_log_max=max(x['solver_log'] for x in r['results']),
       failures=failures,comparisons=r['comparisons'],contrasts=r['contrasts'],results=r['results'],
       simulation_seconds=s['seconds'],review_seconds=r['seconds'],output_bytes=sum(f.stat().st_size for f in root.rglob('*') if f.is_file()))
Path('docs/extracellular_geometry_replay_assessment.json').write_text(json.dumps(a,indent=2)+'\n')
Path('docs/extracellular_geometry_replay_launch.json').write_text(json.dumps(dict(root=str(root),created_utc=p['created_utc'],
      completed=True,reviewed=True,workers=4,backend='CPU amount-coordinate prescribed-geometry replay',
      scientific_acceptance=False,assessment='docs/extracellular_geometry_replay_assessment.json'),indent=2)+'\n')

colors={'near_uniform':'#0072B2','patterned':'#D55E00'}
labels={'near_uniform':'Near-uniform start','patterned':'Patterned start'}
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
fig,axes=plt.subplots(1,2,figsize=(11,4.1),layout='constrained')
for init in colors:
    rec=next(x for x in r['results'] if x['key']==f'refined_{init}_moving')
    axes[0].loglog(p['config']['dt'],rec['refinement_errors'],'o-',color=colors[init],label=labels[init])
    x=np.load(root/f'refined_{init}_moving/Radau.npz');y=np.load(root/f'refined_{init}_moving_sparse/Radau.npz')
    err=abs(np.log(x['common_leaf']/y['common_leaf'])).max(axis=(1,2))
    axes[1].plot(x['common_times'],err,color=colors[init],label=labels[init])
axes[0].axhline(.001,color='.3',ls='--',label='Accuracy limit')
axes[0].set(xlabel='Maximum geometry step',ylabel='Maximum concentration log error',title='A. Timestep screen',xticks=p['config']['dt'])
axes[0].set_xticklabels([str(dt) for dt in p['config']['dt']],rotation=20)
axes[0].xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
axes[0].legend(frameon=False,fontsize=8)
axes[1].axhline(.01,color='.3',ls='--',label='Sensitivity limit')
e=read(p['sources']['refined']['events']);origin=read(p['sources']['refined']['rows'])[0]['time']
axes[1].axvspan(e[0]['time']-origin,e[-1]['time']-origin,color='.85',alpha=.6,label='Division interval')
axes[1].set(xlabel='Elapsed replay time',ylabel='Maximum concentration log difference',title='B. Snapshot spacing: 0.3 versus 0.6')
axes[1].legend(frameon=False,fontsize=8)
fig.suptitle('Recorded dividing geometry: qualification incomplete',fontsize=13)
for ext in ('png','svg'):fig.savefig(f'docs/images/extracellular-geometry-replay.{ext}',dpi=160)
plt.close(fig)

rows=[]
for init in colors:
    for clock in ('fine','refined'):
        rec=next(x for x in r['results'] if x['key']==f'{clock}_{init}_moving')
        rows.append('| '+labels[init]+' | '+clock+' | '+' | '.join(f'{v:.6g}' for v in rec['refinement_errors'])+' | '+('Pass' if rec['checks']['finest'] else '**Fail**')+' |')
step_table='\n'.join(rows)
comparisons='\n'.join('| '+x['kind'].replace('_',' ')+' | '+labels[x['start']]+' '+x.get('arm','').replace('_',' ')+' | '+f"{x['max_log']:.6g}"+' | '+('Pass' if x['passed'] else '**Fail**')+' |' for x in r['comparisons'])
profiles=[]
for init in colors:
    for arm in ('moving','division_only','moving_sparse'):
        rec=next(x for x in r['results'] if x['key']==f'refined_{init}_{arm}')
        v=rec['profiles']['0.2/0.8']
        profiles.append(f"| {labels[init]} | {arm.replace('_',' ')} | {v['N_high']} / {v['G_high']} / {v['intermediate']} | {rec['final_N_log_sd']:.5g} |")
profile_table='\n'.join(profiles)
text=f'''# Regulatory replay through recorded 16-to-32 division

**The conservation and independent-reference checks pass, but the moving replay
does not pass qualification.** Both patterned-start midpoint runs miss the finest
step accuracy target. Both starting states fail the 0.3-versus-0.6 snapshot
sensitivity screen. These failures identify what must be resolved before using
this replay to make a developmental claim.

## What was tested

The [registered design](extracellular_geometry_replay.md) uses the first 12 units
of the accepted zero-noise inheritance pilot in history 1101, starting at physical
time 258. It reuses two integration clocks of that one history and transplants
near-uniform or patterned N/G/F chemistry from the accepted frozen preparation.
The prior regulatory study's excluded comparisons remain excluded; only its
qualified formation states are used. All selected geometry/chemical arrays match
the hashes in their original independent reviews.

One extracellular compartment per living cell has E=0.1 V. The old conductance
proxy and extended exchange scale are retained, with theta=0.5 bulk clearance.
Secretion and uptake capacities follow cells and partition at division. The
offline reconstruction interpolates extensive geometry in eventual-daughter
coordinates, aggregates unborn daughters into mothers, and uses exact event
volume anchors. Event contact graphs were not saved; their interpolation is
an assumption, not a measurement of extracellular anatomy.

A division-only control freezes the initial extensive geometry while executing
the same division schedule. Identical daughters must reproduce frozen 16-cell
chemistry. A second moving reference doubles saved snapshot spacing while
retaining exact event anchors. Four CPU workers completed ten bounded jobs;
no GPU development was rerun, and no new independent history was added.

## Numerical evidence

Ninety-five focused software tests pass. Twenty continuous Radau/BDF references,
32 midpoint-step paths and four frozen-16 references are saved. The independent
audit implements the concentration equations and dilution directly, integrates
ligand secretion/bulk-loss/uptake budgets, checks every event and reconstructs
geometry separately without importing the production modules.

| Check | Maximum error | Limit | Result |
| --- | ---: | ---: | --- |
| Radau versus BDF references | {a['solver_log_max']:.3g} max log | 1e-5 | Pass |
| Independent concentration implementation | {maxima['concentration_log']:.3g} max log | 1e-5 | Pass |
| Smooth ligand source-minus-loss budget | {maxima['budget_relative']:.3g} relative | 1e-8 | Pass |
| Event molecule budgets | {maxima['event_relative']:.3g} relative | 1e-10 | Pass |
| Division-only versus frozen 16 compartments | {maxima['frozen_log']:.3g} max log | 1e-5 | Pass |

The amount-transfer checks also preserve q/U and cell/extracellular capacity.
Birth concentration differences are at roundoff ({maxima['birth_log']:.3g} max log).
The reference-model bookkeeping therefore survives the recorded division schedule;
this does not validate the inferred birth contacts or a biological inheritance law.

| Starting chemistry | Geometry source clock | dt=0.15 | dt=0.075 | dt=0.0375 | dt=0.01875 | Finest <0.001 |
| --- | --- | ---: | ---: | ---: | ---: | --- |
{step_table}

Errors decrease with refinement, but the patterned-start finest errors exceed
the registered target. No timestep or tolerance was changed after these results.
Division-only errors are near solver/roundoff limits, so a convergence order
cannot be estimated from those controls. All ratios are retained in the JSON.

| Comparison | Preparation | Maximum log difference | Result |
| --- | --- | ---: | --- |
{comparisons}

The limit is 0.01 for these comparisons. Agreement between the two original
mechanics clocks does not resolve the sparse-recording uncertainty: the 0.3
versus 0.6 sensitivity is larger than that screen allows. This does not prove
the 0.3 reconstruction is wrong; it means this experiment has not established
insensitivity to how the recorded geometry is reconstructed. Even passing a
downsampling check would not validate sub-0.3 behavior.

![Numerical qualification screens](images/extracellular-geometry-replay.png)

## Descriptive behavior, not an accepted developmental result

| Starting chemistry | Refined-source replay | Final N-high / G-high / intermediate | Final SD(log N) |
| --- | --- | ---: | ---: |
{profile_table}

These are observations at elapsed time 12 using the existing 0.2/0.8 profile
thresholds. They do not establish stable attractors or committed identities.
The JSON also reports 0.15/0.85 and 0.25/0.75 sensitivity and maternal-profile
comparisons. Initial profiles were transplanted onto a mature source geometry;
near-uniform here does not mean a zygote or biological progenitor population.
Differences between moving and division-only chemistry are exploratory until
the timestep and reconstruction failures are resolved. Counts and numerical
repeats do not increase the independent-history count beyond one.

## Decision and next test

Keep this study failed as a whole, while retaining its successful bookkeeping
checks. Before coupled regulatory/mechanical development, collect denser compact
geometry records through the existing cleavage window, including conductances
immediately before and after each division. Compare newly recorded spacings such
as 0.15 and 0.075 using the same declared reconstruction, chemical preparations,
clearance split and 12-unit horizon. Separately refine the midpoint chemical-
geometry step beyond 0.01875. Register that follow-up before execution; do not
repair the current result by relaxing gates or replacing its arrays.

The main replay took {s['seconds']:.1f} seconds and the independent audit
{r['seconds']:.1f} seconds. Compact outputs occupy {a['output_bytes']/1e6:.1f} MB
under the data4 output directory. This computation is complete; no further
simulation was launched. The physical extracellular closure remains a model
assumption even after future numerical refinement.

[Machine-readable assessment](extracellular_geometry_replay_assessment.json),
[saved-data audit](../archive/study-reviews/2026-10-28-extracellular-geometry-replay/review.json),
and [reproduction driver](../archive/study-reviews/2026-10-28-extracellular-geometry-replay/run.py).
'''
Path('docs/extracellular_geometry_replay_assessment.md').write_text(text)
print(json.dumps({k:v for k,v in a.items() if k not in ('results',)},indent=2))
