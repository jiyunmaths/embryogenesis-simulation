import math
import numpy as np
import pytest
from embryo.fresh_moving_neighbors_long import classify,frozen_solve,LEVELS
from embryo.fresh_zygote_mature_clock_fix import elapsed_steps


def test_late_window_distinguishes_separation_convergence_and_unresolved():
    t=np.arange(481)*.15;low=np.ones((481,2,16));high=low.copy();high[:,:,0]=2
    assert classify(t,low,high,0)['classification']=='sustained-late-separation'
    high[t>=48,:,0]=1
    assert classify(t,low,high,0)['classification']=='late-target-convergence'
    high[-1,:,0]=2
    assert classify(t,low,high,0)['classification']=='unresolved'
    with pytest.raises(ValueError):classify(t[:-1],low[:-1],high[:-1],0)


def test_frozen_segment_carries_solution_across_off_observation_ramp_endpoint():
    n=16;g=np.zeros((n,n))
    for i in range(n):g[i,(i+1)%n]=g[(i+1)%n,i]=1
    d=g-np.diag(g.sum(1));u=np.ones((2,n));u[0,0]=1.02;u[1,1]=.99
    times=np.arange(81)*.15 # 12 units; time 10 is absent from observations
    assert not np.any(times==10.)
    a=frozen_solve(u,d,0,10.,.01,times,'DOP853')
    b=frozen_solve(u,d,0,10.,.01,times,'Radau')
    np.testing.assert_array_equal(a[0],u)
    assert a.shape==(81,2,16) and np.isfinite(a).all() and np.all(a>0)
    assert np.max(abs(np.log(a/b)))<1e-7


@pytest.mark.parametrize('level,dt',LEVELS)
def test_registered_output_and_restart_clocks(level,dt):
    for value in [258.,330.,72.,12.,36.,.15]:
        assert abs(elapsed_steps(value,dt)*dt-value)<1e-10
    before=math.floor(10./dt)*dt;after=before+dt
    assert before<=10.<after
