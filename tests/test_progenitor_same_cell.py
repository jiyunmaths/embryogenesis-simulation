import numpy as np

from benchmarks.stage_response.progenitor_same_cell import classify_draw


def test_same_and_separate_responders_need_different_ids():
    for pairs,counts,mechanism in [
        (['CGN','CCC'],[1,0,0,1],'same_cell_available'),
        (['CGC','CCN'],[0,1,1,0],'different_cells_only'),
        (['CGN','CGC','CCN'],[0,1,1,1],'same_cell_available')]:
        rows=np.array([list(x) for x in pairs])
        r=classify_draw(rows,np.ones(len(rows),dtype=bool),True)['throughout']
        assert r['cell_counts']==counts and r['mechanism']==mechanism


def test_transient_control_exit_does_not_count_as_continuously_double_positive():
    rows=np.array([list('CGN'),list('OGN')])
    scores=classify_draw(rows,np.array([False,False]),True)
    assert scores['throughout']['mechanism']=='unaccounted_by_stable_cells'
    assert scores['endpoint']['cell_counts']==[0,0,0,1]


def test_same_cell_can_respond_even_when_population_vetoes():
    rows=np.array([list('CGN'),list('CNG')])
    r=classify_draw(rows,np.array([True,True]),False)['throughout']
    assert not r['two_way'] and r['cell_counts']==[1,0,0,1]
