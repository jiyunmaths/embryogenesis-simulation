import numpy as np
import pytest
from benchmarks.rim_young_force_diagnostic import caps,assess,closed

@pytest.mark.parametrize('c,gamma,expected',[(.6,1.2,0.),(.6,2.4,1.2),(.3,1.2,.6)])
def test_cap_topology_and_analytic_rim(c,gamma,expected):
    x,cells,interface=caps(c,16,8)
    assert closed(cells)
    assert np.max(abs(x[np.unique(interface),2]))==0
    assert abs(gamma-2*c)==pytest.approx(expected)
    s,edges,lengths,vec,_=assess(x,cells,interface,gamma)
    assert len(edges)==16
    assert np.all(lengths>0) and np.all(np.isfinite(vec))
    assert s['midpoint_load_relative_error']<1e-10
    assert s['refine_energy_error']<1e-11
    assert s['refine_volume_error']<1e-11
    assert s['max_volume_rate']<1e-10
    assert min(s['volumes'])>0 and s['dissipation']>=0

@pytest.mark.parametrize('c,gamma',[(.6,1.2),(.6,2.4),(.3,1.2)])
def test_recorded_rate_matches_existing_vertex_mechanics(c,gamma):
    from embryo.vertex_doublet import VertexDoublet
    x,cells,interface=caps(c,16,8)
    recorded,*_=assess(x,cells,interface,gamma)
    model=VertexDoublet(x,cells,interface,gamma_medium=1.,gamma_contact=gamma,
                       mobility=.05,minimum_triangle_quality=1e-8,
                       minimum_area_scaled=1e-16,minimum_edge_scaled=1e-12)
    _, actual=model.velocity(x)
    assert actual['dissipation_rate']==pytest.approx(recorded['dissipation'],rel=1e-12,abs=1e-15)
    assert actual['maximum_speed']==pytest.approx(recorded['max_speed'],rel=1e-12,abs=1e-15)
