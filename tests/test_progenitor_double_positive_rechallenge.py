import numpy as np

from benchmarks.stage_response import progenitor_double_positive_rechallenge as run


def test_direction_and_sham_retention_are_both_required():
    clock=np.array([0.,5.,10.])
    shape=(len(clock),len(run.STARTS))
    labels={op:np.full(shape,'C') for op in run.OPS}
    labels['G'][1:,:]='G'
    labels['N'][-1,:]='N'
    labels['sham'][1,1]='O'
    scores=run.score(clock,labels)
    assert scores['original']['both'] and scores['original']['first_sustained_sample']=={'G':5.,'N':10.}
    assert scores['post_pulse']['triple']=='CGN' and not scores['post_pulse']['both']


def test_sustained_target_time_handles_reentry_and_initial_high():
    clock=np.array([0.,5.,10.,15.])
    labels={op:np.full((4,5),'C') for op in run.OPS}
    labels['G'][:,0]=['C','G','O','G']
    labels['G'][:,4]='G'
    scores=run.score(clock,labels)
    assert scores['original']['first_sustained_sample']=={'G':15.,'N':None}
    assert scores['unpulsed_late']['first_sustained_sample']['G']==0.
