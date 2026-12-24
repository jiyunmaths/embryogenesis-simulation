import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import splu
from benchmarks.rim_force_metric_diagnostic import prolongation, constrained
from benchmarks.rim_uniform_refinement import uniform_refine
from embryo.vertex_doublet import triangle_areas_gradients, signed_volume_gradient


def test_subdivision_preserves_interface_and_parent_gradient():
    x=np.array([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]])
    cells=[np.array([[0,2,1],[0,1,3],[0,3,2],[1,2,3]])]
    interface=np.array([[0,2,1]])
    y,fc,fi,edges=uniform_refine(x,cells,interface)
    p=prolongation(len(x),len(y),edges)
    assert np.allclose(p@x,y)
    a,ga=triangle_areas_gradients(x,interface); b,gb=triangle_areas_gradients(y,fi)
    assert np.allclose(a.sum(),b.sum())
    assert np.allclose(ga,p.T@gb)
    va,gva=signed_volume_gradient(x,cells[0]);vb,gvb=signed_volume_gradient(y,fc[0])
    assert np.allclose(va,vb)
    assert np.allclose(gva,p.T@gvb)


def test_restricted_projection_satisfies_volume_tangency():
    g=np.array([[1.,2.,-1.],[-1.,1.,0.],[0.,-1.,1.]])
    b=np.array([[[1.,0.,0.],[1.,0.,0.],[1.,0.,0.]]])
    mass=diags([1.,2.,3.]).tocsc();solve=splu(mass).solve
    r=constrained(g,b,solve)
    assert np.max(np.abs(np.einsum('kij,ij->k',b,r['velocity'])))<1e-14
    assert r['rate']>=0
    assert np.isclose(r['rate'],np.sum(r['velocity']*(mass@r['velocity']))/.05)
