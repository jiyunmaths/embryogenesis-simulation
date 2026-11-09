from copy import deepcopy
from fractions import Fraction
from pathlib import Path
import sys
import numpy as np
import pytest
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'benchmarks/stage_response'))
from division_adjustment import weighted_median, fit_fold, predict_record


def record(delta=.1, baseline=10):
    return dict(baseline=baseline, observed=[[[baseline*(1+delta)]*3, [baseline*(1+2*delta)]],
                                          [[baseline*(1+delta)], [baseline*(1+2*delta)]*2]])


def dataset():
    return {name: [dict(markers={'Nanog': record()})] for name in ['a','b','c','d']}


def test_known_offsets_and_heldout_leakage():
    data=dataset(); before=fit_fold(data,'a','Nanog')
    assert before['offsets']==pytest.approx([.1,.2])
    data['a']=[{'markers':{'Nanog':record(300)}}]*100
    assert fit_fold(data,'a','Nanog')==before
    assert before['training_embryos']==['b','c','d']


def test_embryos_not_event_counts_set_weights():
    data=dataset();data['b']=[dict(markers={'Nanog':record(10)})]*100
    assert fit_fold(data,'a','Nanog')['offsets']==pytest.approx([.1,.2])


def test_native_sampling_density_does_not_reweight_daughters():
    data=dataset()
    for events in data.values():
        events[0]['markers']['Nanog']['observed']=[[[10]*100,[10]],[[20],[20]*100]]
    assert fit_fold(data,'a','Nanog')['offsets']==[.5,.5]


def test_exact_rational_tie_and_unique_median():
    assert weighted_median([0,2,4],[Fraction(1,3),Fraction(1,6),Fraction(1,2)])==3
    assert weighted_median([0,2,4],[1,3,1])==2
    assert weighted_median([2,2],[1,1])==2


@pytest.mark.parametrize('values,weights', [([],[]),([1],[0]),([1],[-1]),([np.nan],[1]),([1,2],[1])])
def test_invalid_weighted_samples(values,weights):
    with pytest.raises(ValueError):weighted_median(values,weights)


def test_prediction_gain_invariance_and_zero_offset_reference():
    a=record(); b=record(baseline=40)
    pa=predict_record(a,[0,0]); pb=predict_record(b,[0,0])
    assert pa['scores']==pb['scores']
    assert pa['scores']['mae']['combined']==pytest.approx(.15)
    assert predict_record(a,[.1,.2])['scores']['mae']['combined']==0


def test_predictions_use_only_baseline_and_offsets():
    a=record();before=predict_record(a,[.1,.2]);a['observed'][0][0]=[900]*3
    assert predict_record(a,[.1,.2])['predictions']==before['predictions']
    assert predict_record(a,[-2,-2])['nonpositive_predictions']==7


def test_companion_missingness_does_not_change_primary():
    a=dataset();b=deepcopy(a)
    b['b'][0]['markers']['Histone']=record(3)
    assert fit_fold(a,'a','Nanog')==fit_fold(b,'a','Nanog')


def test_invalid_forecast_bins_and_fold():
    a=record();a['observed'][0][0]=[]
    with pytest.raises(ValueError):predict_record(a,[0,0])
    with pytest.raises(ValueError):fit_fold(dataset(),'absent','Nanog')
    with pytest.raises(ValueError):predict_record(record(),[np.nan,0])
