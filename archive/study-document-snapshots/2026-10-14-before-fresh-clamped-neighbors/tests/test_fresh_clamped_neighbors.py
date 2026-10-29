import numpy as np
from embryo.fresh_clamped_neighbors import local_system
from embryo.attribute_persistence import rhs
from embryo.feedback_endpoint_bistability import chemical_jacobian

def test_clamp_matches_full_rhs_and_target_jacobian():
    u=np.array([[1.2,.7,2.],[1.,2.,3.]])
    d=np.array([[-2.,1.,1.],[.5,-1.,.5],[1/3,1/3,-2/3]])
    for i in range(3):
        f,j=local_system(u,d,i,2.,.02,.55);full=rhs(d,2.,.02,.55)
        assert np.allclose(f(0,u[:,i]),full(0,u.ravel()).reshape(2,-1)[:,i])
        ix=[i,i+3];jj=chemical_jacobian(u,d,2.,.02,.55)
        assert np.allclose(j(0,u[:,i]),jj[np.ix_(ix,ix)])
        changed=u.copy();changed[:,i]*=1.1
        assert np.allclose(f(0,changed[:,i]),full(0,changed.ravel()).reshape(2,-1)[:,i])

def test_no_contacts_reduces_to_reaction_only():
    u=np.array([[2.,3.],[4.,5.]])
    f,_=local_system(u,np.zeros((2,2)),0,2.,.02,.55)
    assert np.allclose(f(0,u[:,0]),[-1.,0.])
