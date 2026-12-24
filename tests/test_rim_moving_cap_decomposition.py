import numpy as np
import pytest
from benchmarks.rim_moving_cap_decomposition import factors, rel_pair
from benchmarks.rim_moving_balanced_cap import fixture
from benchmarks.rim_graded_subdivision import quality
from benchmarks.rim_young_force_diagnostic import closed
from embryo.rim_force_balance import volume_gradient

@pytest.mark.parametrize('n',[16,32,64])
def test_factorial_uses_same_vertices_topology_and_declared_cell_volumes(n):
    x,cells,ii=fixture(n,n//2)
    again,faces,jj=fixture(n,n//2)
    assert np.array_equal(x,again)
    assert all(np.array_equal(a,b) for a,b in zip(cells,faces))
    assert np.array_equal(ii,jj) and closed(cells)
    assert np.min(quality(x,ii))>=.5
    assert min(np.min(quality(x,f)) for f in cells)>=.15
    base=np.array([volume_gradient(x,f)[0] for f in cells])
    assert np.all(base>0)
    assert factors('shape')*factors('volume')==pytest.approx(factors('combined'),rel=1e-15)
    for name in ('control','shape','volume','combined'):
        y=x*factors(name)
        measured=np.array([volume_gradient(y,f)[0] for f in cells])/base
        determinant=np.prod(factors(name))
        assert measured==pytest.approx([determinant,determinant],rel=1e-12)
        assert np.min(quality(y,ii))>=.5
        assert min(np.min(quality(y,f)) for f in cells)>=.15

def test_small_sign_reversed_and_relative_gates():
    assert not rel_pair(1e-7,2e-7)['passed']
    assert not rel_pair(2e-5,-2e-5)['passed']
    assert not rel_pair(1e-5,2e-5)['passed']
    assert rel_pair(-2e-5,-2.5e-5)['passed']
