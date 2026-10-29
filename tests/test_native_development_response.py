import numpy as np
from embryo.native_development_response import select_ids,transplant,run_path,start
from embryo.checkpoint_io import SinglePassOptimizedGpu

def test_early_selection_ties_and_permutation():
    u=np.array([[2.,1.,4.,4.],[1.,1.,1.,1.]]);ids=np.array([7,8,10,9])
    assert select_ids(u,ids)==dict(low=8,high=9)
    order=[3,1,0,2]
    assert select_ids(u[:,order],ids[order])==dict(low=8,high=9)

def test_native_sham_and_cross_cell_transfer():
    u=np.array([[.1,2.,3.],[.2,4.,5.]]);e=np.full_like(u,1e-17);v=np.array([2.,3.,4.])
    after,ae,tr,actual=transplant(u,e,0,0,v,.01,0)
    np.testing.assert_array_equal(after,u);np.testing.assert_array_equal(ae,e)
    assert not tr.any() and not actual.any()
    for sign in [-1,0,1]:
        after,ae,tr,actual=transplant(u,e,0,1,v,.01,sign)
        np.testing.assert_array_equal(after[:,1:],u[:,1:])
        np.testing.assert_allclose(after[:,0],[2+sign*.01/2,4])
        np.testing.assert_allclose(tr[:,0],[3.8,7.6])
        expected=np.zeros_like(u);expected[0,0]=sign*.01
        np.testing.assert_allclose(actual,expected,atol=1e-14)

def test_runner_uses_explicit_native_start_and_fast_writer():
    assert run_path.__globals__['start'] is start
    assert run_path.__globals__['OptimizedWithdrawalGpu'] is SinglePassOptimizedGpu
