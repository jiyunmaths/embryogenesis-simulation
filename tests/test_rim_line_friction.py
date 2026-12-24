import numpy as np
import pytest

from benchmarks.rim_moving_balanced_cap import fixture
from embryo.rim_line_friction import LineFrictionDoublet
from embryo.vertex_mechanics_budgeted import VertexDoublet


def models(ell):
    x,cells,ii=fixture(16,8)
    kwargs=dict(gamma_medium=1.,gamma_contact=1.2,mobility=.05,minimum_triangle_quality=.15)
    return x,VertexDoublet(x,cells,ii,**kwargs),LineFrictionDoublet(x,cells,ii,friction_length=ell,**kwargs)


def test_zero_metric_and_full_step_reproduce_original():
    x,old,new=models(0.)
    assert np.array_equal(old.metric_weights(x),new.metric_weights(x))
    assert np.array_equal(old.velocity(x)[0],new.velocity(x)[0])
    assert np.array_equal(old.step(x,1/1024)[0],new.step(x,1/1024)[0])


def test_line_mass_conserves_perimeter_and_full_force_identity():
    x,old,new=models(.2)
    edges=new._edge_faces[0];line=new.line_weights(x); mass=new.metric_weights(x)
    assert np.sum(line)==pytest.approx(np.linalg.norm(x[edges[:,0]]-x[edges[:,1]],axis=1).sum(),rel=1e-14)
    nonrim=np.setdiff1d(np.arange(len(x)),np.unique(edges))
    assert np.all(line[nonrim]==0)
    assert np.allclose(mass,old.metric_weights(x)+.2*line,atol=0,rtol=0)
    e,g=new.energy_gradient(x);e0,g0=old.energy_gradient(x)
    assert e==e0 and np.array_equal(g,g0)
    v,meta=new.velocity(x);vg=new.volumes_and_gradients(x)[1]
    assert np.max(np.abs(np.einsum('kij,ij->k',vg,v)))<1e-12
    assert abs(np.sum(g*v)+meta['dissipation_rate'])<1e-12
    assert meta['kkt_residual']<1e-12


@pytest.mark.parametrize('ell',[-1.,float('nan'),float('inf'),True])
def test_invalid_line_length_is_rejected(ell):
    with pytest.raises(ValueError):models(ell)
