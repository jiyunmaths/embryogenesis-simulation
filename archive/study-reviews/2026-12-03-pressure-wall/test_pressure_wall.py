"""Small cases independent of archived embryo or fixture files."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).parent))
import numpy as np
from stokes import solve
from sections import snapshot
from coupled import step_profile,area
from direct import mapping,mesh
def lens(n=8):
    s=np.linspace(-1,1,2*n+1)
    h=np.tile(.44*(1-s*s),(n+1,1));r=np.full((n+1,2),.85)
    return h,r
def test_duct_and_gauge():
    h,r=lens();d=solve([h,r,h*0,r*0],(6,12,4),ellipse=True)
    ex=np.pi*.85**3*.22**3/(4*.02*2*(.85**2+.22**2))
    assert abs(d['static']['flow'][0]/ex-1)<.09
    assert max(abs(np.array(d['equal']['flow'])))<1e-10 and abs(d['equal']['mean_p']-1)<1e-9
def test_stationary_and_expanding_neck():
    h,r=lens();hd=h*.18;rd=r*.02
    d=solve([h,r,hd,rd],(6,12,4))
    a=d['moving'];assert a['flow'][0]>0>a['flow'][2] and a['mean_p']<0
    assert abs(a['balance'])<1e-9 and a['wall_work']>0
    np.testing.assert_allclose(np.array(d['static']['flow'])+a['flow'],d['combined']['flow'],atol=1e-12)
    reduced=snapshot(h,r,hd,rd,0.)
    assert abs(reduced['flow'][0]-reduced['flow'][2]-reduced['volume_rate'])<1e-12
def test_projected_area_jacobian():
    h,r=lens();hp=.01+0*h;hp[:,[0,-1]]=0;rp=.01+0*r;p=np.linspace(-1,1,len(h))
    u,v,a,d=step_profile(h,hp,r,rp,p);eps=1.e-5
    plus=step_profile(h,hp,r,rp,p+eps)[2];minus=step_profile(h,hp,r,rp,p-eps)[2]
    np.testing.assert_allclose((plus-minus)/(2*eps),d,atol=1e-9)
    np.testing.assert_allclose(a,area(u,v),atol=1e-12)
def test_kinematic_map_matches_actual_material_velocity():
    n,m,k=6,12,4;h,r=lens(n);hd=.2*h;rd=r*np.array([.02,-.05])
    x,t,f,nv,w,v=mesh(h,r,hd,rd,n,m,k);N=len(x)
    T,nf,nh,ns=mapping(n,m,k,N,w);y=np.zeros(T.shape[1]);y[nf:nf+ns]=np.r_[hd[:,1:-1].flatten(),rd.flatten()]
    ans=(T@y)[:3*N].reshape(3,N).T
    np.testing.assert_allclose(ans[w],v[w],atol=1e-14)
