import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest


MODULE = Path(__file__).resolve().parents[1]/'archive/study-runs/2026-11-06-review-followup/assess.py'
spec = importlib.util.spec_from_file_location('review_followup_audit', MODULE)
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)


def chemical(value=1.):
    return {'times':np.array([0., 1.]), 'concentrations':np.full((2,3,2), value),
            **{f'profile_{i}':np.ones((2,2), int) for i in range(3)}}


def test_exact_zero_comparison_is_defined():
    assert audit.normalized_difference([0., 0.], [0., .001]) == .001


def test_source_clock_category_failure_is_distinct_from_continuous_error():
    first, second = chemical(), chemical(1.001)
    second['profile_1'][1,0] = 0
    result = audit.compare_chemical_clocks(first, second)
    assert not result['robust']
    assert result['normalized_NG_difference'] < .01
    assert result['category_disagreements']['profile_1'] == 1


def test_three_thresholds_are_required():
    first, second = chemical(), chemical()
    del first['profile_2']; del second['profile_2']
    assert not audit.compare_chemical_clocks(first, second)['robust']


def test_nonmatching_times_are_not_interpolated():
    first, second = chemical(), chemical()
    second['times'][1] = 1.01
    assert not audit.compare_chemical_clocks(first, second)['robust']


def test_phase_carry_is_included_in_clock_comparison():
    endpoint = dict(phi=np.zeros((2,2,2,2), np.float32),
                    phase_carry=np.zeros((2,2,2,2)), target=np.ones(2))
    other = {k:v.copy() for k,v in endpoint.items()}
    other['phase_carry'][0,0,0,0] = .02
    row = dict(centers=[[0.,0.,0.],[1.,0.,0.]], volumes=[1.,1.])
    result = audit.compare_mechanical_clocks(row, row, endpoint, other, .1, {})
    assert not result['robust']
    assert result['endpoint_field_max'] == .02


def test_spatial_comparison_has_no_pointwise_field_requirement():
    first = dict(volumes=[1.,1.], centers=[[0.,0.,0.],[1.,0.,0.]])
    second = dict(volumes=[1.,1.], centers=[[0.,0.,0.],[1.01,0.,0.]])
    result = audit.spatial_observables(first, second)
    assert 'field' not in result
    assert result['volumes']['normalized_difference'] == 0.


def test_nonfinite_or_mismatching_arrays_fail():
    with pytest.raises(ValueError):
        audit.normalized_difference([np.nan], [0.])
    with pytest.raises(ValueError):
        audit.normalized_difference([1.], [1., 2.])


def test_small_mechanical_volumes_use_relative_error():
    assert audit.relative_difference([.01], [.011]) > .09
    assert audit.normalized_difference([.01], [.011]) < .002


def test_registered_file_mutation_is_detected(tmp_path):
    path = tmp_path/'artifact.txt'
    path.write_text('original')
    original = audit.digest(path)
    path.write_text('mutated')
    errors = []
    audit._verify_map({'artifact.txt':original}, tmp_path, tmp_path, errors, 'test')
    assert len(errors) == 1
    assert 'hash mismatch' in errors[0]


def test_independent_chemical_stock_and_classification_audit(tmp_path):
    from scipy.optimize import brentq
    x=brentq(lambda x:10/(1+(x*x/(.9**2*(1+x*x)))**2)-x,1e-12,10.)
    y=np.array([[x,x],[x/(1+x*x)]*2,[x,x]])
    scale=np.array([[1.,1.],[1.,1.],[.1,.1]])
    amounts=y*scale
    snapshot=dict(config=dict(alpha=10.,K=.9,eta=.1,theta=.5,length_squared=.453),
        volumes=[1.,1.],conductance=[[0.,1.],[1.,0.]],secretion=[.1,.1],
        uptake=[.05,.05],amounts=amounts.tolist())
    (tmp_path/'snapshots').mkdir()
    (tmp_path/'snapshots/test.json').write_text(json.dumps(snapshot))
    result={'cases':{'native':{'solves':{}}}}
    times=np.array([0.,1.]); concentrations=np.stack([amounts/scale]*2)
    for mode in ('full','quasisteady'):
        result['cases']['native']['solves'][mode]={}
        for variant in ('Radau_original','BDF_original','Radau_tighter','BDF_tighter'):
            path=tmp_path/f'{mode}_{variant}.npz'
            budgets=np.array([[0.,0.,0.],[2*x,x,x]])
            np.savez(path,times=times,concentrations=concentrations,
                internal_concentrations=concentrations,amounts=np.stack([amounts]*2),
                budgets=budgets,internal_amount_states=np.c_[np.stack([amounts.ravel()]*2),budgets],
                **{f'profile_{lo}_{hi}':np.zeros((2,2),int)
                   for lo,hi in ((.15,.85),(.2,.8),(.25,.75))})
            meta=path.with_suffix('.json')
            meta.write_text(json.dumps({'metadata':{'clipping_count':0,'boundaries':[]}}))
            result['cases']['native']['solves'][mode][variant]={'npz':str(path),'json':str(meta)}
    config={'cases':[{'name':'native'}],'phenotype':{'limits':{
        'negative_scaled':1e-10,'budget':1e-8,'qs_algebraic':1e-12,'solver_mixed':1e-6}}}
    check=audit.chemical_saved_checks(tmp_path,'test',result,config)
    assert check['passed'],check['errors']
    assert len(check['solver_pairs']['native']['full'])==6
    path=Path(result['cases']['native']['solves']['full']['Radau_tighter']['npz'])
    with np.load(path) as stored:
        data={key:stored[key].copy() for key in stored.files}
    data['budgets'][1,0]+=.01
    np.savez(path,**data)
    check=audit.chemical_saved_checks(tmp_path,'test',result,config)
    assert not check['passed']
    assert any('ligand budget failed' in error for error in check['errors'])
