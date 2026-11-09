"""Recompute a completed early calibration from saved fits; never read late outcomes."""
from pathlib import Path
import json
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import calibrate as c


def review():
    cfg=c.bench.read(c.CONFIG);root=Path(cfg['root']);protocol=c.bench.read(root/'protocol.json')
    if c.bench.read(root/'status.json')['stage']!='complete':raise ValueError('Calibration incomplete')
    for path,digest in protocol['pins'].items():
        if c.bench.digest(path)!=digest:raise ValueError('Changed pinned source: '+path)
    result=c.bench.read(root/'result.json');cells,records,experiments=c.load_inputs(cfg)
    targets=c.target_fractions(cells,records);full=result['full_fit'];x=full['best']['log_parameters']
    groups=c.build_groups(cells,records,experiments,full['bridge'])
    repeated=c.discrepancies(c.simulate(x,groups,full['bridge'],cfg),targets)
    if repeated!=full['comparisons']:raise ValueError('Full fit did not reproduce exactly')
    cv=[];prediction_errors=[];baselines=[]
    for fold in result['folds']:
        excluded=fold['excluded'];saved=c.bench.read(root/('fold_'+excluded+'.json'))
        groups=c.build_groups(cells,records,[excluded],saved['bridge'])
        new=c.discrepancies(c.simulate(fold['best']['log_parameters'],groups,saved['bridge'],cfg),targets)
        if new!=fold['comparison']:raise ValueError('Cross-validation prediction did not reproduce exactly')
        cv.extend(new)
        training=[e for e in experiments if e!=excluded]
        effects=[targets[e]['PD03_1']-targets[e]['Control'] for e in training]
        hours={e:next(r['exposure_hours'] for r in records if r['Experiment']==e) for e in experiments}
        design=np.array([[1.,hours[e]] for e in training])
        coefficients=np.linalg.lstsq(design,effects,rcond=None)[0]
        observed=targets[excluded]['PD03_1']-targets[excluded]['Control']
        baselines.append(dict(experiment=excluded,observed=observed,zero=0.,constant=float(np.mean(effects)),
            duration=float(np.clip(coefficients@[1.,hours[excluded]],-1.,1.))))
    reference_rows=result['full_references']+[r for fold in result['folds'] for r in fold['references']]
    # Check objective traces and replayed training losses, not only endpoints.
    for name in ['full']+['fold_'+e for e in experiments]:
        fitted=c.bench.read(root/(name+'.json'))
        with np.load(root/(name+'_objective.npz')) as data:trace=data['trace']
        if float(trace[:,-1].min())!=fitted['best']['loss']:
            raise ValueError('Selected fit is not the recorded trace minimum')
        gg=c.build_groups(cells,records,fitted['training'],fitted['bridge'])
        loss=c.objective(fitted['best']['log_parameters'],gg,fitted['bridge'],targets,cfg)
        if loss!=fitted['best']['loss']:raise ValueError('Objective did not reproduce')
    reference_rejections={}
    for method in ['Radau','BDF','LSODA_tighter']:
        # Use explicit experiment lookup, independent of any saved row order.
        candidate={r['experiment']:dict(r['predicted']) for r in repeated}
        for e in experiments:
            ids={r['Embryo_ID'] for r in cells if r['Experiment']==e and r['Xpoint']=='sp'}
            for arm in ['Control','PD03_1']:
                candidate[e][arm]=float(np.mean([r['fractions'][method] for r in result['full_references'] if r['embryo'] in ids and r['arm']==arm]))
        training_ref=c.discrepancies(candidate,targets)
        validation_ref=[]
        for fold in result['folds']:
            item=fold['comparison'][0];e=item['experiment'];p=dict(item['predicted'])
            for arm in ['Control','PD03_1']:
                p[arm]=float(np.mean([r['fractions'][method] for r in fold['references'] if r['arm']==arm]))
            validation_ref.extend(c.discrepancies({e:p},targets))
        reference_rejections[method]=dict(training_passed=c.passed(training_ref,cfg),cross_validation_passed=c.passed(validation_ref,cfg),
            training_max_effect_error=max(abs(r['effect_error']) for r in training_ref),
            validation_max_effect_error=max(abs(r['effect_error']) for r in validation_ref))

    def summary(rows):
        return dict(maximum_initial_error=max(abs(r['errors']['initial']) for r in rows),
            maximum_arm_error=max(abs(r['errors'][a]) for r in rows for a in ['Control','PD03_1']),
            maximum_effect_error=max(abs(r['effect_error']) for r in rows),
            mean_absolute_effect_error=float(np.mean([abs(r['effect_error']) for r in rows])),
            mean_absolute_arm_error=float(np.mean([abs(r['errors'][a]) for r in rows for a in ['Control','PD03_1']])))
    output=dict(source_result_sha256=c.bench.digest(root/'result.json'),all_pins_verified=len(protocol['pins']),
        saved_predictions_reproduced_exactly=True,training=summary(repeated),cross_validation=summary(cv),
        full_fit_parameters=dict(zip(cfg['log_parameter_names'],full['best']['parameters'])),
        fractions_reference_maximum=max(r['fraction_error'] for r in reference_rows),
        log_reference_maximum=max(max(r['log_errors'].values()) for r in reference_rows),
        reference_paths=len(reference_rows),reference_failed_paths=sum(not r['passed'] for r in reference_rows),
        rejection_with_reference_endpoint_fractions=reference_rejections,baselines=baselines,
        baseline_effect_MAE={name:float(np.mean([abs(r[name]-r['observed']) for r in baselines])) for name in ['zero','constant','duration']},
        numerical_passed=result['numerical_passed'],training_passed=result['training_passed'],
        cross_validation_passed=result['cross_validation_passed'],weak_constraint_flag=result['weak_constraint_flag'],
        sensitivity_passed=result['sensitivity_passed'],boundary_profiles=result['boundary_profiles'],
        full_comparisons=repeated,cv_comparisons=cv,seconds=result['seconds'],
        heldout_outcomes_opened=False,late_evaluation_allowed=False)
    # Figures are views of saved predictions, not a new fit.
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    stages={'R5':'32–64 cells','R3':'64–90 cells'}
    labels=[e.split('_')[0]+'\n'+stages[next(r['Regime'] for r in records if r['Experiment']==e)] for e in experiments];xx=np.arange(len(labels))
    by_full={r['experiment']:r for r in repeated};by_cv={r['experiment']:r for r in cv}
    fig,axes=plt.subplots(1,3,figsize=(12,4.2))
    for ax,arm,title in zip(axes[:2],['Control','PD03_1'],['Untreated endpoint','MEK-inhibitor endpoint']):
        for offset,key,color,label in [(-.18,'observed','#222222','Measured'),(0,'full','#2878B5','Full-data fit'),(.18,'cv','#D66A24','Litter withheld')]:
            yy=[by_full[e]['observed'][arm] if key=='observed' else (by_full[e] if key=='full' else by_cv[e])['predicted'][arm] for e in experiments]
            ax.scatter(xx+offset,yy,s=45,color=color,label=label,zorder=3)
        ax.set(title=title,ylabel='EPI-marker fraction',ylim=(-.02,1.02));ax.set_xticks(xx,labels,fontsize=8);ax.grid(axis='y',alpha=.25)
    ax=axes[2]
    for offset,lookup,key,color,label in [(-.18,by_full,'effect_observed','#222222','Measured'),(0,by_full,'effect_predicted','#2878B5','Full-data fit'),(.18,by_cv,'effect_predicted','#D66A24','Litter withheld')]:
        ax.scatter(xx+offset,[lookup[e][key] for e in experiments],s=45,color=color,label=label,zorder=3)
    ax.axhline(0,color='gray',lw=.8);ax.set(title='Treated minus control',ylabel='Change in EPI-marker fraction');ax.set_xticks(xx,labels,fontsize=8);ax.grid(axis='y',alpha=.25)
    axes[0].legend(fontsize=8,loc='lower left');fig.suptitle('Unqualified candidate: early calibration only — four litters; no late-stage outcomes used')
    fig.tight_layout();fig.savefig(root/'calibration.png',dpi=160);fig.savefig(root/'calibration.svg');plt.close(fig)
    c.bench.write_new(root/'review.json',output)
    print(json.dumps({k:v for k,v in output.items() if k not in ['baselines','full_comparisons','cv_comparisons','boundary_profiles']},indent=2))


if __name__=='__main__':review()
