import numpy as np
from benchmarks.rim_affine_young_exploratory import theory

def test_analytic_affine_invariance():
    assert abs(theory(1,1))<1e-15
    assert abs(theory(1.05**(1/3),1.05**(1/3)))<1e-15
    assert theory(1,1.05)>0
    assert np.isclose(theory(1,1.05),theory(1/1.05**(1/3),1.05/1.05**(1/3)))
