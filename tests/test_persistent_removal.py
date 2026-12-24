"""Matched deletion, conserved pool jumps and independent two-stage readouts."""
import copy
from pathlib import Path
import numpy as np
import pytest
from embryo.network_formation import read,case
from embryo.formation_assay import activity_bands,cue_vector
from embryo.population_intervention import removal_map,resize_shared_state,response_readout
from benchmarks.stage_response.persistent_removal import tasks,fork_data,solve
from benchmarks.stage_response.persistent_removal_audit import expected_fork,measure


def fixture():
    cfg=read(Path('docs/random_formation_protocol.json'));spec=read(Path('docs/persistent_removal_protocol.json'));cfg['variants']=spec['variants'];return cfg,spec


def prepared(r=4):
    B=np.array([2.202,1.856,5.6,1.]);x=np.tile([.45*B[0],.7*B[1],2.,.3],(16,1));x[:r,:2]=[.02*B[0],.95*B[1]]
    return np.r_[x.ravel(),.07,1.064,1.],B


def test_matched_forks_preserve_survivor_attributes_and_exact_pool_jump():
    y,B=prepared();w=np.linspace(.94,1.06,16);mapping=removal_map(y,B,'remove_N');a=resize_shared_state(y,w,mapping,True);b=resize_shared_state(y,w,mapping,False)
    assert a['removed_ids'].tolist()==[0,1,2,3] and a['original_ids'].tolist()==list(range(4,16))
    assert np.array_equal(a['state'],b['state']) and np.array_equal(a['active_weights'],w[4:]) and np.array_equal(b['active_weights'],np.ones(12))
    assert abs(a['active_weights'].mean()-1)>.001  # Do not recenter surviving gains.
    assert a['state'][48]==y[64] and np.array_equal(a['state'][-2:],y[-2:])
    assert a['removed_ligand_amount']==4*y[64]
    assert abs(12*a['state'][48]-16*.066-a['state'][-2]+a['state'][-1]+a['removed_ligand_amount'])<1e-14
    control=removal_map(y,B,'remove_coactive');assert control['removed'].tolist()==[4,5,6,7] and len(control['removed'])==len(mapping['removed'])
    assert removal_map(y,B,'untouched')['removed'].size==0


def test_empty_and_infeasible_maps_are_explicit_not_replaced_with_new_selections():
    y,B=prepared(0);mapping=removal_map(y,B,'remove_N');assert not mapping['eligible'] and mapping['removed'].size==0
    y,B=prepared(10)
    with pytest.raises(ValueError,match='Cannot match'):removal_map(y,B,'remove_N')
    with pytest.raises(ValueError):removal_map(y,B,'unknown')


def response_fixture():
    y,B=prepared(4);mapping=removal_map(y,B,'remove_N');fork=resize_shared_state(y,np.ones(16),mapping,True);times=np.arange(100.,300.25,.25);states=np.tile(fork['state'],(len(times),1));n=len(fork['original_ids']);x=states[:,:4*n].reshape(-1,n,4)
    x[times>=280,:3,:2]=[.02*B[0],.95*B[1]]
    # A fourth cell ends in the N band but was not there for the entire late window.
    x[-1,3,:2]=[.02*B[0],.95*B[1]]
    data=dict(times=times,state=states,original_ids=fork['original_ids'],initial_codes=fork['initial_codes'],original_N_count=np.array(4))
    return B,fork,data


def test_replacement_and_restored_fraction_differ_and_require_the_entire_late_window():
    B,fork,data=response_fixture();out=response_readout(data['times'],data['state'],fork['original_ids'],fork['initial_codes'],4,B)
    assert out['new_N_count']==3 and out['new_N_ids']==[4,5,6] and out['final_band_counts'][0]==4
    assert out['stable_N_count']==3 and out['target_N_count']==3 and out['nearest_count_restored']
    assert out['new_N_count']/4==.75 and out['final_fraction_error']==0.
    assert not out['late_band_stable_cells'][3]
    # The independent implementation must recover the same values without model helpers.
    independent=measure(data,B,'follow');assert independent==out


def test_independent_preparation_readout_has_the_same_regions_but_no_replacement_claim():
    y,B=prepared();times=np.array([0.,80.,100.]);state=np.tile(y,(3,1));data=dict(times=times,state=state,original_ids=np.arange(16),initial_codes=activity_bands(state[0,:64].reshape(16,4)[:,:2]/B[:2]),original_N_count=np.array(0))
    independent=measure(data,B,'prepare');own=response_readout(times,state,data['original_ids'],data['initial_codes'],0,B,late_begin=80.)
    assert all(independent[k]==own[k] for k in independent)
    assert independent['final_band_counts']==[4,0,12,0] and 'replacement_ratio' not in independent


def test_independent_fork_reconstructs_original_ids_gains_and_budgets_for_both_cue_policies(tmp_path):
    cfg,spec=fixture();y,B=prepared();root=tmp_path;(root/'cases').mkdir();np.savez_compressed(root/'cases'/'prep.npz',state=y[None,:]);prep=dict(prep=dict(state=y[None,:]));w,_,centered=cue_vector(cfg,11001,.03)
    for policy in ['retained','withdrawn']:
        task=dict(key='follow',phase='follow',seed=11001,variant='BDF',prep='prep',policy=policy,arm='remove_N');own=fork_data(task,cfg,spec,root);other=expected_fork(task,cfg,spec,prep)
        assert set(own)==set(other) and all(np.array_equal(own[k],other[k]) for k in own)
        assert np.array_equal(other['centered_draw'],centered) and np.array_equal(other['full_weights'],w)


@pytest.mark.parametrize('policy',['retained','withdrawn'])
def test_short_manufactured_followup_preserves_cumulative_budgets_after_removal(tmp_path,policy):
    cfg,spec=fixture();spec=copy.deepcopy(spec);spec['follow_interval']=[100.,100.05];spec['max_step']=.005;y,_=prepared();(tmp_path/'cases').mkdir();np.savez_compressed(tmp_path/'cases'/'prep.npz',state=y[None,:])
    task=dict(key='short-'+policy,phase='follow',seed=11001,variant='BDF',prep='prep',policy=policy,arm='remove_N');solve(task,cfg,spec,tmp_path);data=case(tmp_path,task['key']);z=data['internal_state'];n=len(data['original_ids']);removed=float(data['removed_ligand_amount'])
    assert np.array_equal(data['initial'],z[0]) and np.array_equal(z[0,-2:],y[-2:])
    assert np.max(abs(n*z[:,4*n]-16*.066-z[:,-2]+z[:,-1]+removed))<1e-12
    assert data['times'][0]==100. and data['times'][-1]==100.05
    assert data['active_weights'].shape==(n,) and removed==.28


def test_registered_budget_contains_one_common_preparation_and_six_forks_per_seed():
    _,spec=fixture();plan=tasks(spec);assert [len(plan[k]) for k in ['prepare','follow','source_zero']]==[24,146,2]
    for seed in spec['seeds']:
        for v in spec['variants']:
            group=[t for t in plan['follow'] if (t['seed'],t['variant'])==(seed,v)];assert len(group)==6 and len({t['prep'] for t in group})==1


@pytest.mark.parametrize('field,value',[('sigma',.1),('seeds',[11001]),('follow_interval',[100.,400.]),('context','local'),('policies',['retained']),('workers',4)])
def test_matrix_cannot_expand_after_outcomes(field,value):
    _,spec=fixture();spec[field]=value
    with pytest.raises(ValueError):tasks(spec)


def test_full_independent_audit_on_manufactured_preparation_and_six_fork_fixture(tmp_path):
    """Exercise both stages and all reporting paths; these are not ODE results."""
    import json,shutil
    from embryo.network_formation import digest,write_new
    from benchmarks.stage_response.persistent_removal import summarize,preparation_gate
    from benchmarks.stage_response.persistent_removal_audit import audit
    cfg,spec=fixture();spec=copy.deepcopy(spec);parent=tmp_path/'parent';(parent/'cases').mkdir(parents=True);spec['parent_root']=str(parent)
    base=read(Path('docs/random_formation_protocol.json'));write_new(parent/'registration.json',dict(protocol=base));source_state,B=prepared(0);source_state[64]=.066;source_state[-2:]=[1.,1.]
    for v in spec['variants']:np.savez_compressed(parent/'cases'/f'well_mixed-a0000-szero-{v}-suffix.npz',state=source_state[None,:])
    spec['parent_pins']={str(parent/'registration.json'):digest(parent/'registration.json')};root=tmp_path/'manufactured-audit';(root/'cases').mkdir(parents=True);(root/'source').mkdir();plan=tasks(spec)
    source=Path('embryo/population_intervention.py').resolve();shutil.copyfile(source,root/'source'/'00-population_intervention.py')
    write_new(root/'registration.json',dict(protocol=spec,configuration=cfg,sources_sha256={str(source):digest(source)},tasks=plan));records=[]
    for task in plan['source_zero']+plan['prepare']+plan['follow']:
        fork=fork_data(task,cfg,spec,root);y0=fork.pop('state');n=len(fork['original_ids'])
        if task['phase']=='source_zero':times=np.array([100.]);states=y0[None,:]
        else:
            t0,t1=(0.,100.) if task['phase']=='prepare' else (100.,300.);times=np.arange(t0,t1+.25,.25);target=y0.copy()
            if task['phase']=='prepare':target[:64]=prepared(4)[0][:64]
            elif task['arm']=='remove_N' and task['policy']=='retained':target[:12]=np.tile([.02*B[0],.95*B[1],2.,.3],3)
            fraction=np.minimum((times-t0)/40.,1.)[:,None];states=y0[None,:]+fraction*(target-y0)[None,:];states[:,-2:]=y0[-2:]+(times-t0)[:,None]
        path=root/'cases'/(task['key']+'.npz');np.savez_compressed(path,times=times,state=states,internal_times=times,internal_state=states,initial=y0,**fork)
        record=dict(task,solver=None if task['phase']=='source_zero' else spec['variants'][task['variant']],n_survivors=n,removed_count=len(fork['removed_ids']),success=True,seconds=0.,nfev=0,njev=0,nlu=0,sha256=digest(path));write_new(path.with_suffix('.json'),record);records.append(record)
    checks=preparation_gate(cfg,spec,root,plan);assert all(c['passed'] for c in checks);write_new(root/'preparation_checks.json',dict(passed=True,checks=checks))
    result=summarize(cfg,spec,root,plan,records);result['manufactured_fixture_not_ODE_solution']=True;assert result['numerical_checks_passed'];write_new(root/'result.json',result);write_new(root/'completion.json',dict(result_sha256=digest(root/'result.json'),registration_sha256=digest(root/'registration.json')))
    independent=audit(root);assert independent['passed'] and independent['additional_integrations']==0
    retained=next(v for v in result['group_summary'] if (v['variant'],v['policy'],v['arm'])==('BDF','retained','remove_N'));withdrawn=next(v for v in result['group_summary'] if (v['variant'],v['policy'],v['arm'])==('BDF','withdrawn','remove_N'))
    assert retained['mean_replacement_ratio']==.75 and retained['nearest_count_restored']==12 and withdrawn['mean_new_N']==0
