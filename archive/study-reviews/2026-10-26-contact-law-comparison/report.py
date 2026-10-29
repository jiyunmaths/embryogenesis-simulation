"""Summarize the accepted fixed contact-law experiment; retain finite-time limits."""
import hashlib
import json
from pathlib import Path
import shutil

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
REPO=HERE.parents[2]
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/contact-law-comparison')
def read(p):return json.loads(Path(p).read_text())
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,x):Path(p).write_text(json.dumps(x,indent=2,allow_nan=False)+'\n')


def main():
    p=read(ROOT/'protocol.json');summary=read(ROOT/'summary.json');review=read(ROOT/'review.json');sp=read(ROOT/'spectra.json')
    assert review['accepted'] and review['summary_sha256']==digest(ROOT/'summary.json')
    rec=[read(Path(i['folder'])/'result.json') for i in summary['results']]
    fine=[r for r in rec if r['clock']=='fine'];histories=p['config']['histories'];branches=p['config']['branches']
    names={'off':'Feedback off','tension_adhesion':'Tension/adhesion','polarity':'Polarity','full':'Full'}
    def result(h,b,age,law,start):return next(r for r in fine if (r['history'],r['branch'],r['age'],r['law'],r['start'])==(h,b,age,law,start))
    def spectral(h,b,age,law):return next(r for r in sp if (r['clock'],r['history'],r['branch'],r['age'],r['law'])==('fine',h,b,age,law))
    counts=[];count_rows=[]
    for age in [18,258]:
        for start in ['inherited','uniform_probe']:
            nested=[]
            for law in ['distance','membrane']:
                chosen=[r for r in fine if (r['age'],r['start'],r['law'])==(age,start,law)]
                late={str(th):sum(r['outcomes']['Radau']['thresholds'][j]['late_persistent'] for r in chosen) for j,th in enumerate(p['config']['thresholds'])}
                by_history={str(h):sum(r['outcomes']['Radau']['thresholds'][1]['late_persistent'] for r in chosen if r['history']==h) for h in histories}
                settled={s:sum(r['endpoints']['Radau']['stationary_label']==s for r in chosen) for s in ['uniform','pattern','unresolved','intermediate']}
                counts.append(dict(age=age,start=start,law=law,late_counts=late,by_history=by_history,settled=settled));nested.append(late['0.1'])
            count_rows.append(f"| {age} | {'Inherited' if start=='inherited' else 'Near-uniform probe'} | {nested[0]}/12 | {nested[1]}/12 |")
    onset_rows=[];spectral_rows=[];cross_law=[]
    for h in histories:
        for b in branches:
            old,new=[result(h,b,258,law,'uniform_probe') for law in ['distance','membrane']]
            onset=[x['outcomes']['Radau']['thresholds'][1]['first_sustained_onset'] for x in [old,new]]
            modes=[spectral(h,b,258,law)['growing_modes'] for law in ['distance','membrane']]
            growth=[spectral(h,b,258,law)['max_growth'] for law in ['distance','membrane']]
            onset_rows.append(f"| {h} | {names[b]} | {modes[0]} / {modes[1]} | {'—' if onset[0] is None else f'{onset[0]:.1f}'} | {'—' if onset[1] is None else f'{onset[1]:.1f}'} |")
            spectral_rows.append(dict(history=h,branch=b,growing_modes_distance=modes[0],growing_modes_membrane=modes[1],growth_distance=growth[0],growth_membrane=growth[1]))
            for age in [18,258]:
                for start in ['inherited','uniform_probe']:
                    old,new=[result(h,b,age,law,start) for law in ['distance','membrane']]
                    with np.load(ROOT/old['key']/'paths.npz') as a,np.load(ROOT/new['key']/'paths.npz') as z:
                        x=a['Radau'][-1].copy();y=z['Radau'][-1].copy()
                    lx=np.log(x[:16]);ly=np.log(y[:16]);lx-=lx.mean();ly-=ly.mean()
                    cross_law.append(dict(history=h,branch=b,age=age,start=start,max_endpoint_log_difference=float(abs(np.log(x/y)).max()),
                        resolved_opposite_roles=int(np.sum((lx*ly<0)&(abs(lx)>.1)&(abs(ly)>.1)))))
    trace_changes={}
    for age in [18,78,258]:
        ratios=[spectral(h,b,age,'membrane')['trace']/spectral(h,b,age,'distance')['trace']-1 for h in histories for b in branches]
        trace_changes[str(age)]=[min(ratios),max(ratios)]
    assessment=dict(accepted_frozen_contact_law_comparison=True,independent_histories=3,new_histories=0,
        logical_trajectories=192,solver_integrations=384,independent_integrations=96,
        calibration={k:p[k] for k in ['reference_length','permeability_a','permeability_b','reference_trace_distance','reference_trace_membrane']},
        counts=counts,mature_spectra=spectral_rows,trace_relative_change_ranges=trace_changes,
        descriptive_cross_law_endpoints=cross_law,
        max_solver_log_error=review['max_solver_log_error'],max_independent_solver_log_error=review['max_independent_solver_log_error'],
        max_clock_log_error=review['max_clock_log_error'],max_clock_spectrum_error=max(x['relative_error'] for x in summary['spectral_pairs']),
        production_seconds=summary['seconds'],audit_seconds=review['seconds'],
        live_operator_changed=False,membrane_development_validated=False,contact_area_accuracy_validated=False,
        protocol_sha256=digest(ROOT/'protocol.json'),summary_sha256=digest(ROOT/'summary.json'),review_sha256=digest(ROOT/'review.json'))
    write(HERE/'assessment.json',assessment);write(REPO/'docs/contact_law_comparison_assessment.json',assessment)
    x=np.arange(12);contexts=[(h,b) for h in histories for b in branches]
    fig,axes=plt.subplots(2,1,figsize=(12.5,7.5),sharex=True)
    for law,color,offset,label in [('distance','#2078a8',-.10,'Area / distance'),('membrane','#d96a27',.10,'Membrane area, fixed permeability')]:
        growth=[spectral(h,b,258,law)['max_growth'] for h,b in contexts]
        contrast=[result(h,b,258,law,'uniform_probe')['outcomes']['Radau']['final_contrast'] for h,b in contexts]
        axes[0].scatter(x+offset,growth,color=color,label=label,s=42)
        axes[1].scatter(x+offset,np.maximum(contrast,1e-12),color=color,s=42)
    axes[0].axhline(0,color='#555555',ls='--',lw=1);axes[0].set_ylabel('Maximum chemical growth rate');axes[0].set_title('Linear opportunity for onset on mature geometry')
    axes[1].axhline(.1,color='#555555',ls='--',lw=1);axes[1].set_yscale('log');axes[1].set_ylabel('Log-activator contrast');axes[1].set_title('Near-uniform start after 240 elapsed units')
    axes[1].set_xticks(x,[f'{h} · {names[b]}' for h,b in contexts],rotation=45,ha='right')
    for ax in axes:
        ax.set_xlim(-.6,11.6);ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',alpha=.2)
        for end in [3.5,7.5]:ax.axvline(end,color='#cccccc',lw=.8)
    fig.suptitle('The transport law changes mature initiation opportunities',fontsize=16)
    fig.legend(*axes[0].get_legend_handles_labels(),loc='upper center',bbox_to_anchor=(.5,.94),ncol=2,frameon=False)
    fig.text(.5,.022,'Three histories; four inherited contexts each. All geometry is frozen and came from area/distance development.\nBottom display floors values below 10⁻¹². Dashed lines: zero growth (top) and primary contrast threshold (bottom).',ha='center',fontsize=10)
    fig.tight_layout(rect=[0,.12,1,.89])
    for ext in ['png','pdf']:fig.savefig(HERE/f'contact-law-comparison.{ext}',dpi=180)
    plt.close(fig)
    text=fr'''# Contact transport comparison: persistence survives, mature initiation changes

**Early pattern formation and inherited-pattern retention survive the change
to membrane-limited transport in all three histories. Mature initiation is
more sensitive: the specified small perturbation forms a sustained pattern
in 2/12 frozen contexts under area/distance exchange and 7/12 under the
matched membrane law.** These contexts are nested within three histories,
not twelve independent samples. All registered numerical gates and the
separate audit pass.

[Design and equations](contact_law_comparison.md),
[configuration](contact_law_comparison_config.json),
[assessment data](contact_law_comparison_assessment.json),
[independent audit](../archive/study-reviews/2026-10-26-contact-law-comparison/review.json).
New data are in
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/contact-law-comparison`.

## One fixed comparison, not an outcome-dependent rescaling

Both laws use the same measured volumes, retained contacts and inferred areas.
The original conductance is $g^D=\widehat A/\ell$; the alternative is
$g^P=\widehat A/\ell_*$, equivalent to species permeabilities
$P_a=D_a/\ell_*$ and $P_b=D_b/\ell_*$. The reference length is
**{p['reference_length']:.9f}**, with
$P_a={p['permeability_a']:.9f}$ and $P_b={p['permeability_b']:.9f}$ in model units.
It matches the pooled initial feedback-off fine-clock transport trace exactly
({p['reference_trace_distance']:.9f} under both laws). The same constant then
applies to every context, source clock and age, without recalibration.

The two species' permeability ratio remains 27.5. Effective permeability has
dimensions length/time; bulk diffusivity has dimensions length²/time. This
comparison distinguishes the assumed contact resistance. It neither calibrates
actual molecular permeability nor validates the diffuse contact area. No live
CPU/GPU default was changed.

## Formation and retention remain possible under both laws

All 16 cells evolve freely on each frozen graph for 240 elapsed units. The table
counts contexts exceeding contrast 0.1 at every sample in the final 24 units.
Counts are identical at sensitivity thresholds 0.05 and 0.2.

| Frozen geometry age | Chemical start | Area/distance | Membrane law |
| --- | --- | ---: | ---: |
{chr(10).join(count_rows)}

Early inherited starts develop patterns in **3/3 histories under all four
contexts**, for both laws. Every such endpoint meets the declared settled
pattern criteria. The early standard perturbation also forms in all contexts;
two membrane endpoints (history 1101 feedback-off and tension/adhesion) are still
relaxing at elapsed 240, with residuals about 3.4e-6, above the unchanged 1e-6
settling gate. Their persistent finite-window contrast is accepted, but they
are not labeled settled equilibria and the horizon was not extended.

All inherited mature patterns remain above threshold throughout the sampled
window under both laws, and all satisfy the settled-pattern criteria at the
end. Membrane transport lowers their final contrast at every tested mature
context: its final SD spans 1.490–1.676 versus 1.603–1.809 for area/distance.
A descriptive comparison using the previous 0.1-log-unit relative-role deadband
finds no mature inherited cell changing to the resolved opposite role between
the two laws. Concentrations still change; retention does not mean identical
chemical states.

## The mature opportunity to initiate depends on transport

The table uses fine-clock geometries at physical t=258. Onset is elapsed time
after a small amount-preserving uniform-state perturbation, requiring 24
sustained units above contrast 0.1. A dash means no such onset by 240, **not**
proof of a stable uniform state.

| History | Inherited context | Growing modes: distance / membrane | Distance onset | Membrane onset |
| --- | --- | ---: | ---: | ---: |
{chr(10).join(onset_rows)}

The key exception is **history 1103**. Under area/distance transport, both
polarity-associated mature graphs have no growing uniform-state mode. Under
membrane transport each has one: maximum growth 0.039094 in polarity-only and
0.010273 in full coupling. The polarity-only probe forms by elapsed 137.5.
The full-coupling probe has contrast only 0.0047 at elapsed 240, below every
formation threshold despite its positive linear growth rate. It remains a
finite-time nonformation result, not a stable uniform endpoint.

Histories 1101/1102 retain linearly stable uniform chemistry in their
polarity/full contexts under both laws, while inherited patterns persist.
Thus the initiation/maintenance distinction survives in those contexts.
However, the claim that **both polarity-associated mature graphs lose every
growing mode in all three histories is specific to the area/distance law**.
This screen narrows the mechanism's robustness rather than erasing the original
scoped result. The old mature-reset cohort is a separate preparation and was
not rerun here.

The four distance-law feedback-off/tension–adhesion probes in histories 1101/1102
also retain positive growing modes yet do not reach the pattern threshold in
240 units. Their endpoints remain unresolved, not stable uniform. Conversely,
history 1102 membrane polarity is linearly stable but has not satisfied the
endpoint settling criteria by 240. Frozen spectra, finite-time formation and
observed equilibration are different measurements and are reported separately.

![Mature spectra and initiation outcomes](../archive/study-reviews/2026-10-26-contact-law-comparison/contact-law-comparison.png)

## Why the laws diverge on older geometry

The matched rule gives an edgewise ratio $g^P/g^D=\ell/\ell_*$. As centers
separate, the area/distance law adds a distance penalty; membrane exchange
retains only the contact-area dependence. The initial per-context trace
differences span −3.2% to +2.3%, with exact pooled reference matching. On the
same t=78 geometries, membrane transport has 15.6–21.9% higher mean modal
relaxation rate; at t=258 the increase is 23.5–30.6%. This shifts the spectrum
and can restore supported chemical growth modes. The mean rate alone does
not establish onset; the dispersion calculation and trajectories do.

Early pattern *membership* is also sensitive. In a descriptive endpoint
comparison, one cell has the resolved opposite relative role under membrane
transport for history 1101 feedback-off and tension/adhesion inherited starts.
For the standardized early perturbation, 10/12 contexts have 1–5 opposite-role
cells between laws. Preserving pattern formation does not preserve which cells
become high. These are nested, threshold-defined comparisons, not biological
identity transitions.

## Numerical evidence and limits

-24 software tests pass, including unequal-volume conservation, shared-mode
dispersion, identical-law recovery for equal center separations, fixed-
permeability size scaling, amount-preserving perturbations and sustained-onset
classification.
-144 graph spectra and 192 logical trajectories (384 Radau/BDF integrations)
pass the unchanged source-clock and solver gates. Maximum sampled log error
is {review['max_solver_log_error']:.3g} between solvers (<1e-5) and
{review['max_clock_log_error']:.6g} between source clocks (<0.01).
-The separate implementation reconstructs conductances and generalized spectra,
all saved outcome classifications and endpoints, then independently integrates
all 96 fine-clock cases with DOP853 and tighter tolerances. Its maximum sampled
log difference is {review['max_independent_solver_log_error']:.3g} (<1e-5).
Graph/spectral/growth reconstruction errors are below 3.7e-14.

The first audit stopped because its source lookup mixed formation and
maintenance t=78 records, whose elapsed-time metadata differ. This
[documented loader correction](../archive/study-reviews/2026-10-26-contact-law-comparison/review-loader-fix.md)
selects the declared stage; no simulation result, criterion or horizon changed.
Production took {summary['seconds']:.1f}s and the completed audit
{review['seconds']:.1f}s on CPU. No full phase fields were read or copied.

These graphs were shaped during development **under the original transport
law**. Switching transport on frozen inherited geometry does not show how
membrane transport changes cleavage, moving polarity/mechanics, or the eventual
geometry. It also does not qualify a continuum limit or actual membrane areas.
The cohort is three histories, with contexts, ages, chemical starts and
numerical repeats nested within each history.

## Next decision

The frozen comparison is complete. Next qualify the membrane transport update
on the existing optimized PyTorch/custom-CUDA backend, retaining the fixed
calibration and separate polarity-alignment graph. Focus the subsequent moving
comparison on **history 1103 polarity**, where the frozen initiation prediction
changes, with matched near-uniform and inherited patterned starts and both
transport laws. Register its horizon, same-start timestep comparison and
CPU/GPU prefix checks before launch. The moving test remains pending; the
current live transport default and previous evidence remain unchanged.
'''
    # Keep CommonMark list spacing explicit.
    text=text.replace('\n-24','\n- 24').replace('\n-144','\n- 144').replace('\n-The separate','\n- The separate')
    (REPO/'docs/contact_law_comparison_assessment.md').write_text(text)
    target=ROOT/'report';target.mkdir(exist_ok=True)
    for path in [HERE/'assessment.json',HERE/'report.py',HERE/'review.py',HERE/'review-loader-fix.md',
                 REPO/'docs/contact_law_comparison_assessment.md',REPO/'docs/contact_law_comparison_assessment.json',*HERE.glob('*.png'),*HERE.glob('*.pdf')]:
        shutil.copy2(path,target/path.name)
    write(ROOT/'status.json',dict(state='completed_reviewed',completed=192,accepted_frozen_comparison=True,
        independent_histories=3,review_sha256=digest(ROOT/'review.json'),assessment='docs/contact_law_comparison_assessment.md',moving_comparison_started=False))
    print('Accepted frozen contact-law comparison: assessment and figures saved.')


if __name__=='__main__':main()
