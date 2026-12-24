"""Synthetic verification of the transient finite-volume terms and independent interior sections."""
from pathlib import Path
import os
import subprocess
import sys

def test_junction_geometric_sweep_and_3d_flow(tmp_path):
    path=Path(__file__).resolve().parents[1]/'archive/study-reviews/2026-12-03-swept-neck'
    script=r"""
from kernel import *
import runpy; tests=runpy.run_path(str(HERE/'checks.py'))['tests']
a=tests()
rng=np.random.default_rng(104)
x=np.array([-1.,-.86,0.,.86,1.]); s=np.array([-1.,-.86,-.6,0.,.6,.86,1.])
L=Grid(x,s,4);h=.3+rng.random((len(x),len(s)))*.1;h[:,[0,-1]]=0;r=1+rng.random((len(x),2))*.1;W=Wet(L,h);G=Geometry(W,h,r)
dh=rng.uniform(-.02,.03,h.shape);dh[:,[0,-1]]=0;dr=rng.normal(0,.017,r.shape);dt=.08
c=G.correction(np.r_[dh[:,1:-1].ravel(),dr.ravel()],dt)
g1=Geometry(W,h+dt*dh,r+dt*dr);gm=Geometry(W,h+.5*dt*dh,r+.5*dt*dr)
np.testing.assert_allclose(dt*c,2*(G.vol+g1.vol-2*gm.vol),atol=2e-16)
# Cut an affine axial velocity; its integral is section area times its value on that plane.
u=np.zeros(4*W.N);u[:W.N]=1+2*G.x[:,0]
np.testing.assert_allclose(G.cuts(u),np.bincount(G.sl,G.cutarea)*(1+x[:-1]+x[1:]),rtol=2e-14,atol=1e-15)
# Uniform straight duct. Solving with constrained slices still permits the analytical pressure-driven response.
assert max(abs(a['ellipse']['c']/a['ellipse']['G']-1))<.005
"""
    subprocess.run([sys.executable,'-c',script],cwd=path,check=True,
                   env={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1'})

def test_independent_quarter_section_probe():
    path=Path(__file__).resolve().parents[1]/'archive/study-reviews/2026-12-03-swept-neck'
    script=r"""
from frozen import *
s=np.sin(np.linspace(-1,1,13)*np.pi/2);L=Grid(np.linspace(-1,1,7),s,4)
h=np.tile(.44*np.sqrt(np.maximum(0,1-s*s)),(7,1));r=np.full((7,2),.85)
W=Wet(L,h);G=Geometry(W,h,r);p,m,c=held(W,G)
assert np.max(abs(m-p[0]))<1e-10 and np.max(abs(c/p[0]-1))<.02
a=G.cutw
w,b=slice_parts(G,.5)
assert np.max(abs((a-w).toarray()))<1e-15
np.testing.assert_allclose(G.cutarea*G.bavg,b,rtol=1e-14)
"""
    subprocess.run([sys.executable,'-c',script],cwd=path,check=True,
                   env={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1'})
