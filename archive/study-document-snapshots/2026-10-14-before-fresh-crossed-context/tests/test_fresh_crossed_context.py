import numpy as np
from embryo.fresh_crossed_context import equilibria,classify
from embryo.fresh_clamped_neighbors import local_system

def test_polynomial_recovers_positive_reaction_equilibrium():
    e=equilibria(np.ones((2,2)),np.zeros((2,2)),0,2.,.02,.55)
    assert len(e['roots'])==1
    assert np.allclose(e['roots'][0]['state'],[1,1])
    assert e['roots'][0]['stable']

def test_polynomial_roots_satisfy_original_forcing():
    state=np.array([[.3,3.],[1.,4.]])
    d=np.array([[-2.,2.],[1.,-1.]])
    for i in range(2):
        e=equilibria(state,d,i,2.,.02,.55);f,_=local_system(state,d,i,2.,.02,.55)
        assert len(e['roots'])>=1
        for r in e['roots']:assert abs(f(0,np.array(r['state']))).max()<1e-8

def test_no_forced_binary_outcome():
    assert classify(.01,True)=='intermediate-separation'
    assert classify(1,False)=='unsettled'
    assert classify(1,True)=='distinct-stable-outcomes'
    assert classify(1e-5,True)=='sampled-convergence'
