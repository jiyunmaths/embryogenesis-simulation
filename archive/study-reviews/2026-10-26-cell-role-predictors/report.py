"""Render the complete exploratory comparisons, retaining null and adverse fits."""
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
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/cell-role-predictors')


def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    a=json.loads((ROOT/'analysis.json').read_text());review=json.loads((ROOT/'review.json').read_text())
    records=json.loads((ROOT/'records.json').read_text());p=json.loads((ROOT/'protocol.json').read_text())
    extraction=json.loads((ROOT/'extraction.json').read_text())
    assert review['accepted'] and review['analysis_sha256']==digest(ROOT/'analysis.json')
    histories=p['config']['histories'];windows=list(p['config']['windows'])
    models=list(dict.fromkeys(x['model'] for x in a['fits']))
    def fits(window,model):return [next(x for x in a['fits'] if (x['clock'],x['window'],x['model'],x['history'])==('fine',window,model,h)) for h in histories]
    main_rows=[]
    for h,base,forecast in zip(histories,fits('formation','initial_chemistry'),fits('formation','linear_forecast')):
        main_rows.append(f"| {h} | {base['r2']:.3f} | {forecast['r2']:.3f} | {forecast['rank_correlation']:.3f} | {100*forecast['role_scores']['0.1']['balanced_accuracy']:.1f}% |")
    complete_rows=[]
    for m in models:
        vals=[x['r2'] for w in windows for x in fits(w,m)]
        complete_rows.append('| '+m.replace('_',' ')+' | '+' | '.join(f'{x:.3f}' for x in vals)+' |')
    sisters=[]
    for h in histories:
        vals=[float(np.mean([x['sister_to_nonsister_ratio'] for x in a['sisters'] if x['clock']=='fine' and x['history']==h and x['window']==w])) for w in ['initial',*windows]]
        sisters.append(dict(history=h,initial=vals[0],formation=vals[1],maintenance=vals[2]))
    sister_rows=['| '+str(x['history'])+' | '+' | '.join(f'{x[k]:.3f}' for k in ['initial',*windows])+' |' for x in sisters]
    attrs=[x for x in models if x not in ['zero','initial_chemistry','linear_forecast'] and not x.startswith('chemistry_plus_')]
    geometry_values=[x['r2'] for w in windows for m in attrs for x in fits(w,m)]
    deltas={m:{w:[f['r2']-b['r2'] for f,b in zip(fits(w,'chemistry_plus_'+m),fits(w,'initial_chemistry'))] for w in windows} for m in attrs}
    extra=[]
    for r in records:
        if r['clock']!='fine':continue
        parent=np.array(r['parents']);pairs=[np.flatnonzero(parent==i) for i in np.unique(parent)]
        for w in windows:
            y=np.array(r['outcomes'][w])
            extra.append(dict(history=r['history'],branch=r['branch'],window=w,
                              opposite_sister_pairs=sum(int(y[i]*y[j]<0 and min(abs(y[i]),abs(y[j]))>.1) for i,j in pairs)))
    maximum_outcome=max(v for x in a['clock_comparisons'] for v in x['outcome_difference'].values())
    summary=dict(accepted_exploratory_analysis=True,independent_histories=3,new_histories=0,new_simulations=0,
                 main_fine_results=[{k:x[k] for k in ['history','window','r2','rank_correlation','role_scores']} for w in windows for x in fits(w,'linear_forecast')],
                 geometry_only_r2_range=[min(geometry_values),max(geometry_values)],
                 geometric_increment_r2=deltas,sister_ratios=sisters,
                 supplementary_posthoc_opposite_sister_counts=extra,
                 max_outcome_clock_difference=maximum_outcome,max_r2_clock_difference=a['max_r2_clock_difference'],
                 extraction_seconds=extraction['seconds'],fit_seconds=a['seconds'],review_seconds=review['seconds'],
                 causal_selection_established=False,biological_identity_established=False,
                 protocol_sha256=digest(ROOT/'protocol.json'),analysis_sha256=digest(ROOT/'analysis.json'),
                 review_sha256=digest(ROOT/'review.json'))
    (HERE/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    (REPO/'docs/cell_role_predictors_assessment.json').write_text(json.dumps(summary,indent=2)+'\n')

    colors=['#2078a8','#df8d2e','#9271ad'];names={'initial_chemistry':'Initial chemistry','degree':'Contact count','log_strength':'Contact strength','log_volume':'Cell volume',
        'unstable_loading':'Growing-mode loading','polarity_magnitude':'Polarity magnitude','radial_alignment':'Polarity alignment',
        'radius':'Radial position','exposure_proxy':'Exposed cortex','log_free_area':'Diffuse free area','linear_forecast':'Chemistry + graph forecast'}
    shown=list(names)
    fig,axes=plt.subplots(1,2,figsize=(12,6.8),sharey=True)
    for ax,w in zip(axes,windows):
        for hi,(h,color) in enumerate(zip(histories,colors)):
            values=[fits(w,m)[hi]['r2'] for m in shown]
            ax.scatter(values,np.arange(len(shown))+(hi-1)*.18,c=color,label=str(h),s=35)
        ax.axvline(0,color='#777777',lw=1);ax.set_yticks(np.arange(len(shown)),[names[m] for m in shown]);ax.invert_yaxis()
        ax.set_xlim(-.07,.51);ax.set_xlabel('Held-out R² (0 = mean-role prediction)');ax.set_title('Formation, t = 54–78' if w=='formation' else 'Maintenance, t = 234–258')
        ax.grid(axis='x',alpha=.2);ax.spines[['top','right']].set_visible(False)
    fig.suptitle('Which measurements at t = 18 predict later chemical roles?',fontsize=15)
    axes[1].legend(title='Held-out history',loc='center right')
    fig.text(.52,.025,'Each dot holds out one entire history; four contexts are nested.\nForecast uses the initial graph and chemistry, with its amplitude fitted on the other two histories.',ha='center',fontsize=10)
    fig.tight_layout(rect=[0,.09,1,.94])
    for extension in ['png','pdf']:fig.savefig(HERE/f'predictors.{extension}',dpi=180)
    plt.close(fig)
    fig,ax=plt.subplots(figsize=(8.5,4.8))
    for row,color in zip(sisters,colors):ax.plot(range(3),[row[k] for k in ['initial',*windows]],'o-',label=f"History {row['history']}",color=color)
    ax.axhline(1,color='#777777',ls='--',label='Equal sister/nonsister difference')
    ax.set_xticks(range(3),['Before formation\nt = 18','Formation\nt = 54–78','Maintenance\nt = 234–258'])
    ax.set_ylabel('Sister / nonsister mean squared difference');ax.set_ylim(.85,2.12)
    ax.set_title('Sisters become more chemically different than unrelated cells')
    ax.legend(loc='lower right');ax.spines[['top','right']].set_visible(False)
    fig.text(.5,.02,'Context-averaged descriptors, not inheritance tests.\nCompensating fluctuations are introduced between daughters at division.',ha='center',fontsize=10)
    fig.tight_layout(rect=[0,.12,1,1])
    for extension in ['png','pdf']:fig.savefig(HERE/f'sisters.{extension}',dpi=180)
    plt.close(fig)
    text=f'''# Early predictors of later chemical roles

**The initial chemical fluctuations, propagated through the full contact
network, are informative about later relative chemical roles. The tested
individual geometry and polarity attributes provide little predictive value
across histories at this parameter point.** Sisters generally develop
contrasting roles rather than matching ones. These are exploratory associations
within three existing histories, not causal selection rules or biological
identities.

[Analysis specification](cell_role_predictors.md),
[configuration](cell_role_predictors_config.json),
[assessment data](cell_role_predictors_assessment.json),
[separate numerical audit](../archive/study-reviews/2026-10-26-cell-role-predictors/review.json).
All simulation data were reused; no GPU job, new history or new integration
was needed. New derived data are in
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/cell-role-predictors`.

## What was predicted

Measure attributes at physical t=18, when log-activator SD is only
0.0019–0.0036 and no declared pattern has formed. Predict each cell's mean log
activator relative to its contemporaneous cell mean during t=54–78. Repeat
with t=234–258 for maintenance. These are continuous relative activities,
not a prescribed high/low identity switch. Cells do not divide during either
outcome window.

Fit on two histories and hold out the third, including all its cells and
mechanical branches. The four contexts are nested; two source clocks are
numerical checks. There are **three independent histories**. All 22 fixed
models are reported below, with no hyperparameter tuning. The known prior
results make this an exploratory reuse of data, not a blinded test set.

## Chemistry and the contact network predict better than scalar geometry

The theory-based predictor advances the uniform-state linearization for a
fixed 12 units on the initial conservative graph, starting from the actual
small activator/inhibitor fluctuations. It uses no future geometry, onset
time or labels. A single amplitude coefficient is fitted on the other two
histories, so this is a **scaled linear forecast**, not a parameter-free
prediction of the later nonlinear concentrations.

| Held-out history | Initial chemistry R² | Scaled graph forecast R² | Forecast rank correlation | Forecast balanced role accuracy |
| --- | ---: | ---: | ---: | ---: |
{chr(10).join(main_rows)}

R² compares squared error with predicting zero relative activity; negative
values mean worse than that baseline. Rank correlation is averaged over four
contexts. Role accuracy averages high/low recalls, then contexts, using a
0.1-log-unit deadband. One history1101 formation cell/context is unresolved;
the other contexts have no exclusions. At deadband0.05 the history1101 forecast
accuracy is90.9%; the other two histories are unchanged. At0.2 the primary
accuracies are unchanged. Accuracy is descriptive, not a binomial population
estimate from independent cells.

The forecast has positive held-out R² in all three histories, while the
initial-chemistry regression transfers poorly to history1103. It does **not**
beat that baseline in amplitude R² for history1101. Adding both chemical
covariates to the forecast also fails to improve every history. This variability
and the modest R² show that much nonlinear outcome amplitude remains unexplained.
The secondary maintenance forecast has R²0.335,0.390,0.364 and balanced accuracy
94.1%,100%,78.1%, respectively.

Across both windows and all held-out histories, the nine individual geometry,
surface, polarity and unsigned spectral-loading models have R² between
{min(geometry_values):.3f} and {max(geometry_values):.3f}. None adds a consistent
improvement to the initial-chemistry baseline across all three histories.
This rules out a useful **simple linear predictor in this screen**, not geometry
as a mechanism or a nonlinear joint relationship. The graph forecast itself
uses geometry through transport. Unsigned growing-subspace loadings describe
where modes have support; they cannot specify the sign of a chemical fluctuation.
All initial graphs support eight or nine growing modes.

![Held-out prediction comparisons](../archive/study-reviews/2026-10-26-cell-role-predictors/predictors.png)

## Sisters often separate into different chemical roles

The ratio below compares mean squared differences within sister pairs against
all nonsister pairs, first within each context and then averaging the four
contexts. One means equal differences; greater than one means sisters are
more dissimilar. Parent IDs are categorical relationships, never ordinal
regression covariates.

| History | Initial ratio | Formation ratio | Maintenance ratio |
| --- | ---: | ---: | ---: |
{chr(10).join(sister_rows)}

An additional descriptive count, calculated after the registered fits, finds
seven of eight sister pairs in opposite resolved roles in every history1101
formation context, and eight of eight in every history1102/1103 formation
context (deadband0.1). During maintenance, history1101 has eight opposite pairs
in feedback-off and tension/adhesion, and seven in polarity/full; the other
two histories retain eight. These nested pairs are not extra histories.

**The preparation already favors daughter differences:** the division rule
adds compensating, amount-preserving fluctuations to the two daughters,
and sister dissimilarity is already elevated at t=18. Nearby sisters also
share a network context. This analysis does not separate partition noise,
contacts and reaction amplification. It is not evidence of inherited cell
identity: there is no further division after the pattern forms. Before an
inheritance claim, compare post-pattern daughters against appropriate
noise-partition and neighborhood controls.

![Sister differences](../archive/study-reviews/2026-10-26-cell-role-predictors/sisters.png)

## Numerical checks and limits

Seven software tests cover conservative mass weighting, permutation behavior,
sign/degenerate-basis invariance, exposure, outcome centering, training-only
scaling and held-out-outcome isolation. All72 consumed files match accepted
source hashes:48 compact histories and24 initial checkpoints. No full-field
checkpoint was copied. Each initial surface stack was extracted once; the
audit reread three selected fine polarity starts, one per history, to check
the surface calculation independently.

The separate NumPy/SciPy audit imports no predictor or simulation module.
It reconstructs all48 outcome windows and24 compact feature sets, checks
264 fitted comparisons using augmented least squares, uses generalized
mass-weighted eigenproblems and an alternative matrix exponential, and
recomputes role scores and sister ratios. The three surface checks use an
independent finite-difference stencil. All audit discrepancies are below
1.1e-14. The diffuse exposed area remains an operational estimate; this
agreement does not qualify it as exact physical surface area.

Both clocks agree on every relative-role classification at all three deadbands.
The largest outcome discrepancy is {maximum_outcome:.6g} log units (<0.01);
the largest held-out R² discrepancy is {a['max_r2_clock_difference']:.6g} (<0.02).
The extraction took {extraction['seconds']:.1f}s, fitting {a['seconds']:.1f}s,
and the separate audit {review['seconds']:.1f}s. These checks validate the
calculation, not population generality. All four mechanical contexts remain
nested within each of the three histories.

## All prespecified regression comparisons

Fine-clock held-out R². Each column excludes its whole indicated history from
training. `chemistry plus` adds only that single attribute to the two initial
chemical covariates. Zero predictions abstain from high/low assignment; their
role score is not used as a chance classifier.

| Model | Formation1101 | Formation1102 | Formation1103 | Maintenance1101 | Maintenance1102 | Maintenance1103 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
{chr(10).join(complete_rows)}

## Decision

Accept this bounded exploratory analysis and stop the predictor grid. The next
planned decision is **transport interpretation**: compare the existing
area/distance conductance with membrane-limited conductance, matching a
reference transport timescale before frozen formation screens and selected
moving checks. Preserve the sister-noise confound as a required control for
future inheritance experiments. No new long simulation is launched here.
'''
    (REPO/'docs/cell_role_predictors_assessment.md').write_text(text)
    target=ROOT/'report';target.mkdir(exist_ok=True)
    for source in [HERE/'summary.json',HERE/'review.py',HERE/'report.py',REPO/'docs/cell_role_predictors_assessment.md',REPO/'docs/cell_role_predictors_assessment.json',*HERE.glob('*.png'),*HERE.glob('*.pdf')]:shutil.copy2(source,target/source.name)
    status=dict(state='completed_reviewed',accepted_exploratory_analysis=True,completed=24,
                independent_histories=3,new_simulations=0,review_sha256=digest(ROOT/'review.json'),
                assessment='docs/cell_role_predictors_assessment.md')
    (ROOT/'status.json').write_text(json.dumps(status,indent=2)+'\n')
    print('Assessment and figures saved; accepted exploratory analysis, three histories.')


if __name__=='__main__':main()
