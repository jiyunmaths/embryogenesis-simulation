import numpy as np
from embryo.fresh_coupling_continuation import discriminant
from embryo.fresh_clamped_neighbors import local_system

def test_discriminant_matches_direct_formula():
    k,p,q,b,da,db=2.,.03,1.4,2.,.02,.55
    r=discriminant(k,p,q,b,da,db)
    for s in [.001,.1,1.]:
        A=1+s*da*k;B=b+s*db*k;a=-A*b;bb=B+s*p*b;c=-A*s*q;d=s*s*p*q
        direct=bb*bb*c*c-4*a*c**3-4*bb**3*d-27*a*a*d*d+18*a*bb*c*d
        assert np.isclose(np.polynomial.polynomial.polyval(s,r['deflated_coefficients'])*s*s,direct,rtol=1e-10)

def test_full_transport_scaling_includes_input_and_loss():
    state=np.array([[.3,2.],[1.,3.]]);d=np.array([[-2.,2.],[1.,-1.]])
    f,_=local_system(state,d,0,2.,.02,.55);zero,_=local_system(state,0*d,0,2.,.02,.55);half,_=local_system(state,.5*d,0,2.,.02,.55);y=np.array([.8,1.2])
    assert np.allclose(half(0,y),.5*(f(0,y)+zero(0,y)))
