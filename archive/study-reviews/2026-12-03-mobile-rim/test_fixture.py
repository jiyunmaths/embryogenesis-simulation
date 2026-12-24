from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).parent))
import numpy as np
from hydraulics import conduct,exchange,MU,ref_stokes
from geometry import measure

def test_straight_and_interrupted():
    n=12;s=np.linspace(-1,1,2*n+1);r=np.full((n+1,2),.8)
    h=np.tile(.2*(1-s*s),(n+1,1));g,res=conduct(h,r)
    assert abs(g/(.2**3*.8*32/35/(24*MU))-1)<.005 and res<1e-10
    h[n//2-1:n//2+2]=0;assert conduct(h,r)[0]==0

def test_signed_exchange_from_storage_and_external_head():
    t=np.linspace(0,14,141);g=np.full(t.shape,.3);storage=np.zeros((len(t),2))
    a=exchange(t,g,storage,'positive')[0];b=exchange(t,g,storage,'negative')[0]
    np.testing.assert_allclose(a,-b,atol=1e-13)
    np.testing.assert_allclose(a[70],(1-np.exp(-.24*.3*6))/.24)
    storage[:,1]=.2;x,q,v,w,d=exchange(t,g,storage,'zero')
    assert x[-1]>0 and d>=0
    np.testing.assert_allclose(v.sum(1)+storage.sum(1),12)

def test_cross_section_oracle():
    theta=np.linspace(-np.pi/2,np.pi/2,81)
    a,b=.9,.12;z=a*np.sin(theta);h=2*b*np.cos(theta);h[[0,-1]]=0
    actual=ref_stokes(z,h,24);exact=np.pi*a**3*b**3/(4*MU*(a*a+b*b))
    assert abs(actual/exact-1)<.012

def test_independent_closed_geometry():
    n=8;h=np.zeros((n+1,2*n+1));r=np.full((n+1,2),.78)
    m=measure(h,r,[6,6],0,8,True)
    assert m['dry'] and m['clearance']>0 and m['cell_error']<.005 and m['water_error']<.005
