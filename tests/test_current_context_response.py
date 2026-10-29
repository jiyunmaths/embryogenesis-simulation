import numpy as np
from embryo.current_context_response import preparation,start,run_path
from embryo.checkpoint_io import SinglePassOptimizedGpu

def test_transfer_and_pulse_are_separate_and_local():
    u=np.array([[2.,3.,4.],[5.,6.,7.]])
    e=np.full_like(u,1e-17);du=u*2;de=e*3;v=np.array([2.,3.,4.])
    for sign in [-1,0,1]:
        out,cor,tr,actual=preparation(u,e,du,de,1,v,.1,sign)
        np.testing.assert_array_equal(out[:,[0,2]],u[:,[0,2]])
        np.testing.assert_array_equal(cor[:,[0,2]],e[:,[0,2]])
        np.testing.assert_allclose(tr[:,1],[9.,18.])
        expected=np.zeros_like(u);expected[0,1]=sign*.1
        np.testing.assert_allclose(actual,expected,atol=1e-14)

def test_sham_is_exact_and_fast_writer_reaches_all_restores():
    u=np.ones((2,3));e=np.full_like(u,1e-17)
    out,cor,tr,actual=preparation(u,e,u,e,1,np.ones(3),.1,0)
    np.testing.assert_array_equal(out,u);np.testing.assert_array_equal(cor,e)
    assert not tr.any() and not actual.any()
    assert start.__globals__['OptimizedWithdrawalGpu'] is SinglePassOptimizedGpu
    assert run_path.__globals__['OptimizedWithdrawalGpu'] is SinglePassOptimizedGpu
    assert run_path.__globals__['start'] is start
