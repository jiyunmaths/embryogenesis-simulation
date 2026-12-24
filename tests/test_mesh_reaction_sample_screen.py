import math
import pytest
from embryo.mesh_reaction_sample_screen import screen_samples

def s(f):
    return screen_samples(0.,1.,f(0.),f(.5),f(1.))

def test_transverse_and_boundary():
    a=s(lambda t: .3-t)
    assert a['sign_change'] and a['negative'] and a['status']=='unresolved'
    b=s(lambda t: 1-t)
    assert b['near_zero'] and b['status']=='unresolved'

def test_grazing_and_hidden_two_roots_are_not_certified():
    hidden=lambda t:(t-.15)*(t-.35)
    grazing=lambda t:(t-.25)**2
    assert hidden(.25)<0 and grazing(.25)==0
    for f in (hidden,grazing):
        result=s(f)
        assert result['sampled_positive'] and result['status']=='unresolved'

def test_three_equal_samples_can_hide_negative():
    f=lambda t: 1.-1000.*(t*(t-.5)*(t-1))**2
    assert f(.25)<0
    assert [f(t) for t in (0,.5,1)]==[1,1,1]
    assert s(f)['status']=='unresolved'

def test_stage_nonmonotone_and_invalid():
    assert screen_samples(0,1,1.,.1,1.)['nonmonotone']
    with pytest.raises(ValueError):screen_samples(0,1,1.,math.nan,1.)
    with pytest.raises(ValueError):screen_samples(1,1,1.,1.,1.)
