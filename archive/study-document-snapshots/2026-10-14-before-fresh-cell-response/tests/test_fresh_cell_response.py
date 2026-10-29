import numpy as np
from embryo.fresh_cell_response import wave_distance,nearer
from embryo.cell_response import pulse

def test_time_weighting_not_sample_count():
    t=np.array([0.,.1,1.,10.]);a=np.ones((4,2));b=np.zeros_like(a)
    assert wave_distance(a,b,t)==1
    assert wave_distance(a,a,t)==0
    assert np.isclose(wave_distance(2*a,b,t),2)

def test_reference_resolution_and_margin():
    assert nearer(.1,.01,.2)=='donor-nearer'
    assert nearer(.01,.1,.2)=='recipient-nearer'
    assert nearer(.1,.01,.001)=='uninformative'
    assert nearer(.1,.1005,.2)=='ambiguous'

def test_fractional_pulse_changes_only_target_and_has_signed_response():
    x=np.array([[1.,2.],[3.,4.]])
    for f in [.9,1.1]:
        y=pulse(x,1,f);assert np.array_equal(y[:,0],x[:,0]);assert y[1,1]==x[1,1]
        assert np.isclose(np.log(y[0,1]/x[0,1])/abs(np.log(f)),np.sign(f-1))
