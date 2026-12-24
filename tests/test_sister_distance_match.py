import math

import numpy as np
import pytest

from benchmarks.stage_response.sister_distance_match import aggregate, candidate_geometry, evaluate


def row(focal,other,ratio,success,*,mother='A',real=True):
    return dict(mother=mother,focal=focal,other=other,ratio=ratio,log_gap=abs(math.log(ratio)),
                rms_log_gap=abs(math.log(ratio)),same_frame=True,real=real,real_end=real,
                control=success,control_end=success)


def test_focal_direction_and_synchronous_physical_positions():
    families=[dict(mother='A',first_sample=0,birth_frame=0,root='R1',daughters=['a','b']),
              dict(mother='B',first_sample=4,birth_frame=3,root='R2',daughters=['c','d'])]
    xyz={}
    for name,start,offset in [('a',0,0),('b',0,10),('c',1,12),('d',1,30)]:
        xyz[name]=np.column_stack([1000*(start+np.arange(9))+offset,np.zeros((9,2))])
    ranking=dict(sister={'A':'+++++....','B':'.........'},
                 controls=[dict(a='A',b='B',daughter_a='a',daughter_b='c',signs='+++++++++')])
    a,c = candidate_geometry(families,xyz,ranking,1.)
    assert a['comparison_frame']==c['comparison_frame']==4
    assert a['sister_distance']==10 and c['sister_distance']==18
    assert a['other_distance']==c['other_distance']==12
    assert a['ratio']==pytest.approx(1.2) and not a['same_frame']
    assert a['log_gap']==pytest.approx(a['rms_log_gap'])
    assert evaluate([a,c])['families']==1


def test_time_reference_uses_same_focal_daughters_and_retains_all_their_partners():
    rows=[row('a','x',.8,False),row('a','y',1.25,True),row('a','z',2.,True),
          row('b','v',3.,True),row('c','w',1.,False,mother='C',real=False)]
    r=evaluate(rows)
    assert (r['families'],r['arms'],r['control_pairs'])==(2,2,3)
    assert r['spatial']==.25 and r['time_only']==pytest.approx(1/3)
    assert r['sister']==.5
    assert evaluate(rows,both=True)['families']==0
    assert evaluate(rows,closest=True)['uses']==3  # Two equally close reciprocal endpoints for a.


def test_followup_eligibility_and_empty_units():
    r=row('a','c',1.,True)
    r['rms_log_gap']=None
    assert evaluate([r])['families']==1
    empty=evaluate([r],trajectory=True)
    assert empty['families']==0 and empty['spatial'] is None
    assert aggregate({'empty':empty})['embryos']==0
