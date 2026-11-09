from pathlib import Path
import sys
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'benchmarks/stage_response'))
from division_forecast import fit_predivision,balanced_score,forecast_event


def test_exact_line_and_constant():
    r=fit_predivision([-2,-1,0],[6,8,10],8)
    assert r['linear']=={'intercept':10.,'slope':2.} and r['constant']=={'intercept':8.,'slope':0.}
    assert fit_predivision([-2,-1,0],[5,5,5],5)['linear']=={'intercept':5.,'slope':0.}

@pytest.mark.parametrize('t,y,b',[
    ([-1,1],[1,2],1.5),([-3,0],[1,2],1.5),([-1,-1],[1,2],1.5),
    ([0],[1],1),([-1,0],[1,np.nan],1),([-1,0],[1,2],2),([-1,0],[-1,0],-.5)])
def test_invalid_training_rejected(t,y,b):
    with pytest.raises(ValueError):fit_predivision(t,y,b)

def test_equal_daughter_and_hour_weights():
    r=balanced_score([[np.array([1.,1.,1.]),np.array([3.])],[np.array([0.]),np.array([1.,1.])]])
    assert r['mae']=={'hour1':.5,'hour2':2.,'combined':1.25}

def test_absolute_error_before_averaging():
    r=balanced_score([[np.array([-1.,1.]),np.array([0.])],[np.array([-1.,1.]),np.array([0.])]])
    assert r['mae']['hour1']==1 and r['bias']['hour1']==0

def fixture():
    o={'frame':np.array([1,5,9,13,17,13,17]),'Nanog':np.array([10.,6.,2.,1.,1.,1.,1.])}
    e={'primary_eligible':True,'mother_frame':9,'markers':{'Nanog':{'reasons':[],'baseline':6.,'pre_observation_indices':[0,1,2],
        'daughter_bin_indices':[[[3],[4]],[[5],[6]]]}}}
    return o,e

def test_targets_do_not_change_predictions_and_negatives_retained():
    o,e=fixture();a=forecast_event(o,e,'Nanog');o['Nanog'][3:]=10000;b=forecast_event(o,e,'Nanog')
    assert a['models']['linear']['predictions']==b['models']['linear']['predictions']
    assert a['models']['linear']['nonpositive_predictions']==4
    assert a['models']['linear']['predictions'][0][0]==[-2.]

def test_gain_invariance():
    o,e=fixture();a=forecast_event(o,e,'Nanog');o['Nanog']*=4;e['markers']['Nanog']['baseline']*=4;b=forecast_event(o,e,'Nanog')
    assert a['models']['linear']['scores']==b['models']['linear']['scores']

def test_missing_bin_rejected():
    with pytest.raises(ValueError):balanced_score([[np.array([]),np.array([1.])],[np.array([1.]),np.array([1.])]])
