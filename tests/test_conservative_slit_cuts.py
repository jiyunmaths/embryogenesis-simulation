"""Independent section quadrature and geometry-conserving bisection tests."""
from pathlib import Path
import subprocess,sys,os

def test_affine_plane_integrals_and_conforming_refinement():
    folder=Path(__file__).resolve().parents[1]/'archive/study-reviews/2026-12-04-conservative-slit'
    code="""
from itertools import permutations
from sections import integrate,port
from geometries import refine
import runpy; topo=runpy.run_path('verify.py')['topo']
import numpy as np
v=np.stack(np.meshgrid([0.,1.],[0.,1.],[0.,1.],indexing='ij'),-1).reshape(-1,3)
t=np.array([np.r_[0,np.cumsum(np.array([4,2,1])[list(p)])] for p in permutations(range(3))])
for level in range(3):
    geom=topo(v,t)
    assert geom['path'] and geom['components']==1
    np.testing.assert_allclose(geom['area'],[1.,1.]);np.testing.assert_allclose(geom['volume'],1.)
    pts=v[t];vel=np.zeros_like(pts);vel[:,:,0]=3+pts[:,:,0]+2*pts[:,:,1]-4*pts[:,:,2]
    for x in [.17,.43,.79]:
        np.testing.assert_allclose(integrate(pts,vel,x),[2+x,1.],atol=1e-13)
    for x in [0.,1.]:np.testing.assert_allclose(port(pts,vel,x),[2+x,1.],atol=1e-13)
    if level!=2:v,t=refine(v,t)
"""
    subprocess.run([sys.executable,'-c',code],cwd=folder,check=True,
                   env={**os.environ, 'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1'})
