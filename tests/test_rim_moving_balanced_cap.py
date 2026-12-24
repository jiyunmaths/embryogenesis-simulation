import numpy as np
import pytest
from benchmarks.rim_moving_balanced_cap import fixture
from benchmarks.rim_young_force_diagnostic import closed
from benchmarks.rim_graded_subdivision import quality
from embryo.rim_force_balance import topology,rim_edges,boundary_edges,volume_gradient

@pytest.mark.parametrize('n,k',[(16,8),(32,16)])
def test_fixture_has_a_matched_regular_shared_disk(n,k):
    x,cells,ii=fixture(n,k)
    assert closed(cells)
    assert set(rim_edges(topology(cells)))==set(boundary_edges(ii))
    assert len(rim_edges(topology(cells)))==n
    assert np.min(quality(x,ii))>=.5
    assert min(np.min(quality(x,f)) for f in cells)>=.15
    assert np.all(x[np.unique(ii),2]==0)
    stretched,scells,si=fixture(n,k,1.05)
    assert np.array_equal(ii,si)
    assert all(np.array_equal(a,b) for a,b in zip(cells,scells))
    for a,b in zip(cells,scells):
        assert volume_gradient(stretched,b)[0]==pytest.approx(1.05*volume_gradient(x,a)[0],rel=1e-13)
