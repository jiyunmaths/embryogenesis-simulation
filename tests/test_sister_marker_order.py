import numpy as np
import pytest

from benchmarks.stage_response.sister_marker_order import Family, compare, comparisons, order, succeeded


def test_rank_requires_same_member_for_all_five_readings():
    other=np.zeros((9,2))
    values=np.array([[1.,-1.]]*4+[[-1.,1.]]*4+[[0.,-1.]])
    signs=order(values,other,[0.,0.])
    assert signs=='++++----.'
    assert not succeeded(signs,False)
    assert not succeeded('+++.++...',False)
    assert succeeded('+++++....',False) and not succeeded('+++++....',True)
    assert succeeded('....-----',True)


def test_strict_margin_for_both_markers_and_full_coverage():
    a=np.tile([2.,-1.],(9,1))
    b=np.zeros_like(a)
    assert order(a,b,[1.,1.])=='.'*9
    assert order(a,b,[1.,.9])=='+'*9
    assert order(b,a,[1.,.9])=='-'*9
    a[2,0]=np.nan
    with pytest.raises(ValueError):
        order(a,b,[0,0])


def test_matching_caliper_ancestry_and_anchored_weights():
    def fam(key,root,birth,first,profile):
        values=np.broadcast_to(profile,(2,9,2))
        return Family(key,root,birth,first,False,[key+'1',key+'2'],[],values)
    a=fam('A','root1',1,4,[0.,2.])
    b=fam('B','root2',5,8,[2.,0.])
    c=fam('C','root1',7,8,[2.,0.])
    sister,controls=comparisons([a,b,c],np.zeros(2))
    assert len(controls)==8
    assert {(r['a'],r['b']) for r in controls}=={('A','B'),('B','C')}
    r=compare({'A','B','C'},sister,controls)
    assert r['matched']==3 and r['control_positive']==4
    assert {x['mother']:x['control_fraction'] for x in r['mother_weights']}=={'A':1.,'B':.5,'C':0.}
    assert compare({'A','B','C'},sister,controls,same_frame=True)['unmatched']==['A']
    assert compare({'A','C'},sister,controls)['sister'] is None
