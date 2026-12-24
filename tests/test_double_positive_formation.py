import numpy as np

from benchmarks.stage_response.double_positive_formation import classify, descendants, record, trace


def test_thresholds_are_frozen_and_channels_are_exclusive():
    baseline = np.column_stack([np.arange(8.), np.arange(8.)])
    future = np.array([[4., 4.], [8., 1.], [1., 8.], [3.,3.], [np.nan, 0.]])
    states, cuts = classify(future, baseline, .25)
    assert states.tolist() == ['D', 'N', 'G', 'O', '?']
    assert cuts['high'] == [3.5, 3.5]
    assert cuts['low'] == [1.75, 1.75]


def test_event_must_last_to_last_reading():
    row = record('unit', 1, 'DGGGONNN', 'division')
    assert row['earlier_sustained_lost'] and row['settled']=='N'
    assert row['onset_bracket_h']==[4,5] and row['confirmed_h']==7
    assert record('unit', 1, 'DGGGONN', 'horizon')['settled']=='U'


def test_daughter_persistence_starts_at_division():
    # A mother divides after hour two. Each branch has just two samples by hour four.
    children = [[i+1] for i in range(16)] + [[]]
    children[10] = [11,17]
    children += [[i+1] for i in range(17,22)] + [[]]
    states = np.array(['N']*len(children))
    states[0] = 'D'
    states[17:] = 'G'
    flags = np.zeros(len(children),bool)
    path, stop = trace(0, children, flags, states, 4)
    assert ''.join(path)=='DNN' and stop=='division'
    assert descendants(0, children, flags, states, 4)=={'short':1.}
    flags[17] = True
    assert descendants(0, children, flags, states, 4)=={'short':.5, 'flag':.5}


def test_joint_gap_ends_the_path():
    children = [[i+1] for i in range(12)] + [[]]
    states = np.array(list('DNNNNNNN?NNNN'))
    flags = np.zeros(len(states),bool)
    path, stop = trace(0,children,flags,states,3)
    assert ''.join(path)=='DN' and stop=='missing'
    assert descendants(0,children,flags,states,3)=={'missing':1.}
