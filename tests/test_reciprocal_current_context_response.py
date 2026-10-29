import inspect
import numpy as np
from embryo import reciprocal_current_context_response as r
from embryo.checkpoint_io import SinglePassOptimizedGpu

def test_high_sham_and_reciprocal_transfer():
    low=np.array([[1.,2.,3.],[4.,5.,6.]])
    high=low*2;e=np.full_like(low,1e-17);v=np.array([2.,3.,4.])
    out,cor,tr,dose=r.preparation(high,e,high,e,1,v,.1,0)
    np.testing.assert_array_equal(out,high);np.testing.assert_array_equal(cor,e)
    assert not tr.any() and not dose.any()
    for sign in [-1,0,1]:
        out,cor,tr,dose=r.preparation(high,e,low,e,1,v,.1,sign)
        np.testing.assert_array_equal(out[:,[0,2]],high[:,[0,2]])
        np.testing.assert_allclose(tr[:,1],[-6.,-15.])
        expected=np.zeros_like(low);expected[0,1]=sign*.1
        np.testing.assert_allclose(dose,expected,atol=1e-14)

def test_reciprocal_paths_and_writer():
    assert "recipient=base/f'h{seed}_low_high_wait_{level}'" in inspect.getsource(r.prepare)
    assert "prefix=f'h{seed}_high_{state}'" in inspect.getsource(r.wave)
    assert r.run_path.__globals__['OptimizedWithdrawalGpu'] is SinglePassOptimizedGpu
    assert r.start.__globals__['OptimizedWithdrawalGpu'] is SinglePassOptimizedGpu
