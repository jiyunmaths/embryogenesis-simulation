import numpy as np
from embryo.model import occupancy
from benchmarks.stage_response.zygote_granddaughter_grid import remap


def test_refinement_conserves_an_offcenter_core_volume_and_position():
    n, m = 20, 24
    new_dx = 1/m
    xyz = np.indices((n,n,n), dtype=float)
    center = np.array([.27, .61, .43])
    r = np.linalg.norm((xyz+.5)/n-center[:,None,None,None], axis=0)
    field = .85*np.exp(-(r/.14)**2)
    v = occupancy(field).sum()/n**3
    refined, audit = remap(field, m, new_dx, v)
    assert refined.shape==(m,m,m) and audit['relative_error']<1e-12
    assert np.all((0<=refined)&(refined<=1))
    new_center = ((np.indices(refined.shape)+.5)*occupancy(refined)).sum(axis=(1,2,3))/(m*occupancy(refined).sum())
    np.testing.assert_allclose(new_center, center, atol=.001,rtol=0)
    assert abs(refined.max()-field.max())<.025


def test_constant_phase_stays_constant_on_finer_voxels():
    f = np.full((6,6,6),.23456789123456)
    result,_ = remap(f,9,1/9,occupancy(f).mean())
    np.testing.assert_allclose(result, f[0,0,0],rtol=0,atol=1e-14)
