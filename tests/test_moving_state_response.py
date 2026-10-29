import numpy as np
import pytest
from embryo.moving_state_response import pulse_arrays,waveform,rms,FACTORS

def test_control_keeps_corrections():
 u=np.ones((2,16));e=np.full_like(u,1e-17);a,b=pulse_arrays(u,e,3,1.)
 np.testing.assert_array_equal(a,u);np.testing.assert_array_equal(b,e)
@pytest.mark.parametrize('factor',[.9,1.1])
def test_only_target_pulsed(factor):
 u=np.ones((2,16));e=np.full_like(u,1e-17);a,b=pulse_arrays(u,e,3,factor)
 np.testing.assert_array_equal(np.delete(a,3,axis=1),np.delete(u,3,axis=1));assert a[1,3]==u[1,3]
 assert abs((a[0,3]-b[0,3])-(u[0,3]-e[0,3])*factor)<1e-15
 assert (a[0,3]-u[0,3])*(factor-1)>0
@pytest.mark.parametrize('factor',[.9,1.1])
def test_waveform_signed_unit_start(factor):
 c=np.ones((3,2,16));x=c.copy();x[:,0,3]*=factor;w=waveform(x,c,3,factor)
 np.testing.assert_allclose(w[:,0],np.sign(factor-1));np.testing.assert_array_equal(w[:,1],0)
def test_invalid_waveform():
 with pytest.raises(ValueError):waveform(np.ones((3,2,16)),np.ones((3,2,16)),3,1)
def test_time_weighted_rms():
 t=np.array([0.,.1,3.]);assert rms(np.full((3,2),2.),t)==2.
def test_original_backend_only():
 import inspect
 from embryo import moving_state_response as module
 assert 'OptimizedWithdrawalGpu' not in inspect.getsource(module)
 assert FACTORS==(1.,.9,1.1)
