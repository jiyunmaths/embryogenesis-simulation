import numpy as np
from benchmarks.rim_line_load_counterfactual import partition,case
from benchmarks.rim_moving_balanced_cap import fixture
from embryo.vertex_doublet import VertexDoublet,triangle_areas_gradients

def test_triangle_assembly_and_projection():
    x,cells,ii=fixture(8,4)
    model=VertexDoublet(x,cells,ii)
    for face in model.free_faces+[model.interface_faces]:
        b,i,e=partition(x,face)
        assert len(e)==8
        assert np.allclose(b+i,triangle_areas_gradients(x,face)[1],rtol=0,atol=1e-14)
    result,arr=case(x,model)
    assert all(result['gates'].values())
    assert np.max(abs(np.einsum('kij,ij->k',arr['vg'],arr['counter_velocity'])))<1e-12
    assert np.max(abs(arr['counter_velocity']-arr['velocity']))>0

def test_triangle_edge_is_half_outward_conormal_load():
    x=np.array([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.]])
    faces=np.array([[0,1,2]])
    boundary,interior,_=partition(x,faces)
    assert np.allclose(interior,0)
    assert np.allclose(boundary,triangle_areas_gradients(x,faces)[1])
