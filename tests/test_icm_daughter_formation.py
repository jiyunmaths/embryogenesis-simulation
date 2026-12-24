from types import SimpleNamespace

import numpy as np

from benchmarks.stage_response.icm_daughter_formation import channel_classes, families, read_at


def test_separate_thresholds_and_missing_channel():
    x = np.array([[2.,5.],[1.,5.],[2.,4.],[1.,4.],[np.nan,5.]])
    assert list(channel_classes(x,np.array([2.,5.]))) == ['D','G','N','L','?']


def test_sustained_run_requires_four_hours_and_distinguishes_late_division():
    assert read_at('DNNNN',4,'movie_end',.25)['outcome']=='changed'
    score = read_at('DDDDNNNNN',8,'division',.25)
    assert score['outcome']=='N' and score['first_seen_age_h']==4.25 and score['onset_after_age_h']==3.25
    assert read_at('GGGGG',4,'division',.5)['left_censored']
    assert read_at('GGGGG',8,'division',.5)['outcome']=='division'


def test_maternal_samples_never_extend_daughter_persistence():
    # After the hour-1 maternal sample, daughters are born a quarter hour later.
    frames=np.array([0,1,2,3,4,5,5,6,6,7,7,8,8])
    m=SimpleNamespace(entry=0,frames=frames,final_frame=8,names=np.arange(len(frames)).astype(str),
                      flags=np.zeros(len(frames),bool),
                      children=[[1],[2],[3],[4],[5,6],[7],[8],[9],[10],[11],[12],[],[]])
    states=np.array(list('DDDDDDGGGGGGG'))
    daughters=families(m,states,[0])[0]['daughters']
    assert len(daughters)==2
    assert all(d['hourly']=='G' and d['sampling_offset_h']==.75 for d in daughters)
    assert all(d['scores']['4']['outcome']=='movie_end' for d in daughters)
    m.flags[7]=True
    assert families(m,states,[0])[0]['daughters'][0]['stop']=='flag'
