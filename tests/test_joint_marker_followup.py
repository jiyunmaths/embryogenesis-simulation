import numpy as np
from benchmarks.stage_response.joint_marker_followup import future_paths, profile, window


def test_calls_use_both_markers_and_leave_middle_open():
    assert [profile(v) for v in [[1.4,.7],[.4,.6],[.6,.4],[.5,.9],[.3,.4],[.5,np.nan]]] == [
        'both_high','G','N','intermediate','both_low','?']


def test_censoring_and_observed_interruption():
    assert window({17:'N',18:'N'},'N',17,20) == ('censored',None,None)
    assert window({17:'?',18:'G'},'N',17,20) == ('interrupted',18,'G')
    assert window(dict.fromkeys(range(17,21),'N'),'N',17,20) == ('persistent',None,None)


def test_followup_split_and_early_termination_conserve_weight():
    # One daughter stops after frame 65, the other reaches the reading at 68.
    m={'frame':np.array([64,65,65,66,67,68]),'children':[[1,2],[],[3],[4],[5],[]]}
    assert sorted(future_paths(m,0,0,.5)) == [(1,.25,{}),(5,.25,{17:5})]
