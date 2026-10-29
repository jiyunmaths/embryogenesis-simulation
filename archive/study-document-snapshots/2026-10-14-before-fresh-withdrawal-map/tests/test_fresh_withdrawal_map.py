import numpy as np
from embryo.fresh_withdrawal_map import scale_at,integrate,DURATIONS,STRENGTHS
from embryo.fresh_withdrawal_rate import integrate as old_integrate

def test_grid_and_schedule_endpoints():
    assert len(DURATIONS)*len(STRENGTHS)*6*2==504
    for sf in STRENGTHS:
        assert scale_at(0,0,sf)==sf
        assert scale_at(0,10,sf)==1
        assert np.isclose(scale_at(10,10,sf),sf)
        assert np.isclose(scale_at(5,10,sf),(1+sf)/2)

def test_one_percent_reproduces_previous_integrator():
    u=np.array([[.3,2.],[1.,3.]]);d=np.array([[-2.,2.],[1.,-1.]]);initial=np.array([.3,1.])
    new=integrate(u,d,0,2.,.02,.55,initial,1.,.01,'DOP853')
    old=old_integrate(u,d,0,2.,.02,.55,initial,1.,'ramp','DOP853')
    assert all(np.array_equal(a,b) for a,b in zip(new,old))

def test_no_change_stationary_control():
    u=np.ones((2,2));d=np.array([[-1.,1.],[1.,-1.]])
    _,pre,_,post=integrate(u,d,0,2.,.02,.55,np.ones(2),3.,1.,'Radau')
    assert np.allclose(pre,1) and np.allclose(post,1)
