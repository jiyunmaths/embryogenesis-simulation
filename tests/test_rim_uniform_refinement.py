import numpy as np
from benchmarks.rim_uniform_refinement import uniform_refine


def test_midpoints_are_global_orientation_and_parent_surface_preserved():
    x=np.array([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[0.,0.,1.],[0.,0.,-1.]])
    cells=[np.array([[0,2,1],[0,1,3],[1,2,3],[2,0,3]]),np.array([[0,1,2],[1,0,4],[2,1,4],[0,2,4]])]
    interface=np.array([[0,2,1]])
    y,refined,shared,edges=uniform_refine(x,cells,interface)
    assert np.array_equal(y[:len(x)],x)
    assert len(y)==len(x)+len(edges)
    for (a,b),idx in edges.items():np.testing.assert_array_equal(y[idx],(x[a]+x[b])/2)
    for original,children in zip(cells,refined):
        assert len(children)==4*len(original)
        for face,group in zip(original,children.reshape(-1,4,3)):
            p=x[face]; parent=np.cross(p[1]-p[0],p[2]-p[0]); q=y[group]
            cross=np.cross(q[:,1]-q[:,0],q[:,2]-q[:,0])
            np.testing.assert_allclose(cross,np.tile(parent/4,(4,1)),atol=1e-15)
    assert {tuple(sorted(f)) for f in shared} <= {tuple(sorted(f)) for f in refined[0]}
    assert {tuple(sorted(f)) for f in shared} <= {tuple(sorted(f)) for f in refined[1]}
