import numpy as np
from benchmarks.rim_moving_balanced_cap import fixture
from benchmarks.rim_localization import boundary, distances, bands, calculate, difference, fd
from embryo.vertex_doublet import VertexDoublet, triangle_areas_gradients


def test_localization_components_and_perturbations():
    x,cells,ii=fixture(16,8)
    edge=boundary(ii)
    mask=bands(distances(x,edge))
    models=[]
    for scale in (np.ones(3),np.array([1/1.05**(1/3),1/1.05**(1/3),1.05**(2/3)])):
        y=x*scale
        model=VertexDoublet(y,cells,ii,gamma_medium=1.,gamma_contact=1.2,mobility=.05)
        area=triangle_areas_gradients(y,ii)[0].sum()
        f=calculate(y,model,area,edge,mask)
        assert f['check']<1e-11
        assert fd(y,model,20261115)<1e-8
        models.append(f)
    compare=difference(*models,mask)
    assert compare['identity_error']<1e-11
    assert np.isclose(sum(compare['total']), sum(compare['area_gradient'])+sum(compare['velocity']))
    assert np.isclose(sum(compare['velocity']), np.sum(compare['velocity_components']))


def test_segment_distances_are_not_vertex_distances():
    x=np.array([[0.,0.,0.],[2.,0.,0.],[1.,1.,0.]])
    assert np.allclose(distances(x,np.array([[0,1]])),[0.,0.,1.])
