import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'benchmarks/stage_response'))
from raw_division import topology
from nondividing_forecast import uninterrupted,match_marker,control_pair,summarize


def fixture():
    names=np.array([f'{f:03}_1' for f in range(1,18)])
    obs={'Name':names,'frame':np.arange(1,18),'quality':np.zeros(17,bool)}
    obs.update({m:100.+np.arange(17,dtype=float) for m in ['Nanog','Gata6','Histone']})
    edge=np.array([(i,i+1) for i in range(16)]);f,p,c=topology(names,edge)
    src=dict(reasons=[],baseline=104.,pre_observation_indices=[0,4,8],daughter_bin_indices=[[[12],[16]],[[10,12],[14,16]]])
    e=dict(primary_eligible=True,mother_frame=9,markers={m:dict(src) for m in ['Nanog','Gata6','Histone']})
    return obs,e,f,p,c

def test_complete_path_and_censored_edges():
    o,e,f,p,c=fixture();assert uninterrupted(8,f,p,c,o['quality'])==list(range(17))
    assert uninterrupted(7,f,p,c,o['quality']) is None

def test_division_and_quality_rejected():
    o,e,f,p,c=fixture();c[10]=[11,12];assert uninterrupted(8,f,p,c,o['quality']) is None
    o,e,f,p,c=fixture();o['quality'][0]=True;assert uninterrupted(8,f,p,c,o['quality']) is None

def test_division_after_endpoint_allowed():
    o,e,f,p,c=fixture();c[16]=[99,100]
    assert uninterrupted(8,f,p,c,o['quality'])==list(range(17))

def test_exact_native_schedules_and_missingness():
    o,e,f,p,c=fixture();x,why=match_marker(o,e,'Nanog',list(range(17)))
    assert why is None and x['daughter_bin_indices']==e['markers']['Nanog']['daughter_bin_indices']
    assert x['pre_observation_indices']==[0,4,8]  # unused available observations remain unused
    o['Nanog'][10]=np.nan
    assert match_marker(o,e,'Nanog',list(range(17)))[1]=='missing_requested_raw_value'

def test_future_amplitude_does_not_select_or_change_fit():
    o,e,f,p,c=fixture();a,_=control_pair(o,e,list(range(17)),8,['Nanog','Gata6','Histone'])
    o['Nanog'][9:]*=100;b,_=control_pair(o,e,list(range(17)),8,['Nanog','Gata6','Histone'])
    assert a['markers']['Nanog']['models']['linear']['predictions']==b['markers']['Nanog']['models']['linear']['predictions']

def test_histone_unavailability_does_not_remove_primary_pair():
    o,e,f,p,c=fixture();o['Histone'][12]=np.nan
    a,why=control_pair(o,e,list(range(17)),8,['Nanog','Gata6','Histone'])
    assert why is None and set(a['markers'])=={'Nanog','Gata6'}

def fake(loss):
    score={k:{h:loss for h in ['hour1','hour2','combined']} for k in ['mae','bias']}
    return {'markers':{m:{'models':{s:{'scores':score} for s in ['constant','linear']}} for m in ['Nanog','Gata6','Histone']}}

def test_targets_equal_weight_despite_control_pool_size():
    pairs=[dict(target=fake(0),controls=[fake(1)]),dict(target=fake(0),controls=[fake(3)]*10)]
    r=summarize(pairs,['Nanog','Gata6','Histone'])
    assert r['joint']['scores']['control']['constant']['mae']['combined']==2
    assert r['joint']['matched_targets']==2

def test_unmatched_targets_reported_without_zero_loss():
    r=summarize([dict(target=fake(2),controls=[])],['Nanog','Gata6','Histone'])
    assert r['joint']=={'matched_targets':0}
