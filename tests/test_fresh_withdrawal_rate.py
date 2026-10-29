import numpy as np
from embryo.fresh_withdrawal_rate import scale_at,integrate

def test_schedules_and_boundaries():
    assert scale_at(0,0,'ramp')==.01
    assert scale_at(0,10,'ramp')==1
    assert np.isclose(scale_at(5,10,'ramp'),.505)
    assert np.isclose(scale_at(10,10,'ramp'),.01)
    assert scale_at(10,10,'wait')==1

def test_segment_continuity_and_stationary_wait():
    u=np.ones((2,2));d=np.array([[-1.,1.],[1.,-1.]])
    ta,a,tb,b=integrate(u,d,0,2.,.02,.55,np.ones(2),1.,'wait','DOP853')
    assert np.array_equal(a[-1],b[0])
    assert np.allclose(a,1) and np.allclose(b,1)
    assert ta[-1]==1 and tb[0]==0 and tb[-1]==960

def test_zero_ramp_has_no_preintegration():
    u=np.ones((2,2));d=np.zeros((2,2))
    ta,a,tb,b=integrate(u,d,0,2.,.02,.55,np.ones(2),0.,'ramp','Radau')
    assert a.shape==(1,2) and ta.tolist()==[0.]
    assert np.array_equal(a[0],b[0])
