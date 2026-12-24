import numpy as np

from benchmarks.rim_moving_balanced_cap import fixture
from embryo.deformable_loaded_contact import exchange, flow, load, load_shape
from embryo.rim_consistent_metric import ConsistentMetricDoublet


def test_force_is_gradient_and_projected_before_volume_constraint():
    x, cells, patch = fixture(12, 4)
    model = ConsistentMetricDoublet(x, cells, patch, friction_length=.2,
                                    minimum_triangle_quality=.15)
    b = load_shape(cells, len(x))
    rng = np.random.default_rng(32)
    direction = rng.normal(size=x.shape)
    h = 1e-6
    q = lambda y: float(np.sum(b*y))
    np.testing.assert_allclose((q(x+h*direction)-q(x-h*direction))/(2*h),
                               np.sum(b*direction), rtol=1e-9, atol=1e-9)
    np.testing.assert_allclose(b.sum(axis=0), 0, atol=1e-14)
    a = flow(model,x,b,0.)
    v, old = model.velocity(x)
    np.testing.assert_allclose(a['velocity'],v,atol=1e-12)
    forced = flow(model,x,b,1.)
    assert forced['kkt'] < 1e-11 and forced['tangent'] < 1e-11
    assert np.linalg.norm(forced['velocity']-v) > 1e-6
    work_rate=np.sum((forced['gradient']-b)*forced['velocity'])
    np.testing.assert_allclose(work_rate,-forced['dissipation'], atol=1e-12)


def test_load_and_exchange_controls():
    assert [load(t,1.,True) for t in (0.,.5,1.)] == [0.,2.,0.]
    assert load(.5,1.,False) == 0
    v=np.array([2.,3.,4.])
    uniform=.4*v
    np.testing.assert_allclose(exchange(uniform,v,2.),uniform,atol=1e-15)
    initial=np.array([2.,.6,1.2]); end=exchange(initial,v,2.)
    assert np.isclose(sum(initial),sum(end)) and end[2] == initial[2]
    expected=(initial[0]/v[0]-initial[1]/v[1])*np.exp(-.2*2*(1/v[0]+1/v[1]))
    np.testing.assert_allclose(end[0]/v[0]-end[1]/v[1],expected,atol=1e-15)
