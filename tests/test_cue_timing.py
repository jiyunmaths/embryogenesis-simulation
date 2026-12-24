"""Clock matching, exact conditioning handoff and retained ligand accounting."""
import copy
from pathlib import Path
import numpy as np
import pytest
from embryo.formation_assay import VectorReception,plan
from embryo.network_formation import read,case
from benchmarks.stage_response.cue_timing import configurations,prep_key,segment_start,solve_delayed,timing_pairs
from benchmarks.stage_response.formation_gain import analyze


def inputs():return read(Path('docs/cue_timing_protocol.json')),read(Path('docs/random_formation_protocol.json'))


def parent_fixture():
    spec,base=inputs();base['amplitudes']=spec['amplitudes'];base['execution']['prefix_integrations']=base['execution']['suffix_integrations']=100
    return spec,base


def test_same_physics_and_draws_change_only_predeclared_new_accuracy():
    spec,base=parent_fixture();before=copy.deepcopy(base);c=configurations(spec,base)
    assert base==before and c['early']==base
    delayed=copy.deepcopy(c['delayed']);delayed['variants']=base['variants'];assert delayed==base
    assert len(plan(c['delayed'],'prefix'))==100
    assert c['delayed']['variants']=={v:dict(method=v,rtol=1e-13,atol=1e-16) for v in ['BDF','Radau']}


@pytest.mark.parametrize('field,value',[('start_times',dict(early=0.,delayed=50.)),('pulse_duration',20.),('post_pulse_duration',190.),('amplitudes',[.03,.2]),('seeds',[11001]),('workers',4)])
def test_post_outcome_expansion_is_rejected(field,value):
    spec,base=parent_fixture();spec[field]=value
    with pytest.raises(ValueError):configurations(spec,base)


def test_new_tolerances_cannot_silently_weaken_or_copy_into_reused_runs():
    spec,base=parent_fixture();spec['new_variants']['BDF']['rtol']=1e-11
    with pytest.raises(ValueError):configurations(spec,base)


@pytest.mark.parametrize('context',['local','well_mixed'])
def test_exact_conditioned_state_and_cumulative_budgets_survive_the_delayed_fork(tmp_path,context):
    spec,base=parent_fixture();c=configurations(spec,base)['delayed'];c['cells']=4
    raw=np.random.Generator(np.random.PCG64(11001)).standard_normal(4);c['draws']=[dict(seed=11001,raw=raw.tolist(),centered=(raw-raw.mean()).tolist())]
    for name in ['early','delayed']:(tmp_path/name/'cases').mkdir(parents=True)
    task=dict(key='manufactured-prefix',parent='manufactured-prefix',stage='prefix',context=context,variant='BDF',sigma=.03,seed=11001)
    F=.07;P=.716;D=.7;y=np.r_[np.tile([.4,.8,2.,.3],4),np.full(4 if context=='local' else 1,F),P,D]
    np.savez_compressed(tmp_path/'early'/'cases'/(prep_key(task)+'.npz'),state=y[None,:])
    init=segment_start(task,c,tmp_path);assert np.array_equal(init,y);init[0]=999;assert segment_start(task,c,tmp_path)[0]!=999
    solve_delayed(task,c,tmp_path);data=case(tmp_path/'delayed',task['key'])
    assert np.array_equal(data['initial'],y) and np.array_equal(data['internal_state'][0],y)
    assert data['times'][0]==100. and data['times'][-1]==110. and len(data['times'])==41
    z=data['internal_state'];amount=z[:,16:20].sum(1) if context=='local' else 4*z[:,16]
    assert np.max(abs(amount-4*.066-z[:,-2]+z[:,-1]))<1e-12
    assert z[-1,-2]>P and z[-1,-1]>D
    task.update(key='manufactured-suffix',stage='suffix');assert np.array_equal(segment_start(task,c,tmp_path),data['state'][-1])
    with pytest.raises(FileNotFoundError):segment_start(dict(task,parent='missing'),c,tmp_path)


def test_paired_effects_use_preparations_and_actual_early_delayed_population_fractions():
    spec,_=parent_fixture();results={}
    for timing in ['early','delayed']:
        outcomes=[]
        for v in ['BDF','Radau']:
            for a in spec['amplitudes']:
                for context in ['local','well_mixed']:
                    for seed in spec['seeds']:outcomes.append(dict(variant=v,sigma=a,context=context,seed=seed,formed=timing=='early',final_band_counts=[4,0,12,0] if timing=='early' else [0,0,16,0]))
        results[timing]=dict(outcomes=outcomes)
    rows=timing_pairs(results,spec);assert len(rows)==8
    for r in rows:assert len(r['seed_pairs'])==12 and r['early_only']==12 and r['delayed_only']==r['both']==r['neither']==0 and r['mean_formation_difference']==-1. and r['mean_band_fraction_difference']==[-.25,0.,.25,0.]


def test_posthoc_gain_diagnostic_does_not_fit_rules_or_duplicate_cells():
    rows=[dict(context='well_mixed',cells=8,sigma=.03,seed=1,weights=[.97,.98,1.,1.,1.,1.,1.,1.05],final_band_codes=[0,2,2,2,2,2,2,2])]
    r=analyze(rows);shared=next(x for x in r['contexts'] if x['context']=='well_mixed')
    assert shared['errors']==0 and shared['exact_counts']==1 and shared['cell_observations']==8 and shared['rank_violations']==0
    assert r['new_integrations']==0 and not r['thresholds_fitted_here'] and not r['independent_prediction_validated']
