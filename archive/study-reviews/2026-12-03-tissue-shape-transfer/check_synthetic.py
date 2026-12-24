"""Unit and manufactured tests independent of the archived outcome values."""
import itertools
import numpy as np
from elasticity import Elastic,axis,determinants,mesh
from tissue import maps,solve,read
from scipy.spatial.transform import Rotation
def check():
    rng=np.random.default_rng(23)
    box=np.array(list(itertools.product([-.8,.8],[-1.,1.],[-1.3,1.3])))
    # Rotation-invariant geometric moments and translation/scale invariant axis ratio.
    x,t=mesh(box,1); v=x[t]; ar=axis(v,abs(determinants(v))/6)
    rot=Rotation.from_rotvec([.2,.4,-.7]).as_matrix()
    q=v@rot+np.array([7,2,-4])
    np.testing.assert_allclose(axis(q,abs(determinants(q))/6),1.3/.8,rtol=1e-12)
    assert abs(ar-1.3/.8)<1e-12
    e=Elastic(box,np.array([[0,0,0],[.2,.3,-.1]]),1);e.patch()
    assert abs(e.response(np.zeros(2),1)['axis_change'])<1e-12
    z={'rho':np.tanh(rng.normal(size=8)),'pairs':np.array(list(itertools.combinations(range(8),2)))}
    m,idx=maps(z,1301)
    assert len(set(idx))==8 and np.ptp(m['native'])>.1 and np.ptp(m['mean'])==0
    assert np.allclose(m['native'].mean(),m['shuffled'].mean())
    L=np.array([[1.,-1.],[-1.,1.]]);vi=np.array([1.,1.])
    for solver in ('BDF','LSODA'):
        t,v,b=solve(L,vi,np.ones(2)*2,0.,36,solver);np.testing.assert_allclose(v,np.tile(vi,(len(t),1)))
        assert b<1e-12
    z=dict(positions=np.array([[1.,0,0],[-1.,0,0]]),ids=np.arange(3),pairs=np.array([[0,1],[1,2]]))
    vs=np.ones((181,2));vs[-2:]=[7,1];assert not read(t,vs,36,z)['dominance']
    vs[-3]=[7,1];assert read(t,vs,36,z)['joint']
    vs[-2]=[1,7];assert not read(t,vs,36,z)['joint']
if __name__=='__main__':check(); print('Geometry moments, homogeneous/free-body mechanics, zero load, shuffle, isolated water, and sustained-site scoring passed.')
