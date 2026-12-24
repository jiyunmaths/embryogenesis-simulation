"""Cartesian variational consistency, geometry, and perturbation definitions."""
from dataclasses import replace
import numpy as np
import pytest
from embryo import surface_contact_3d as model
from embryo.surface_contact_screen import Settings, _project3


def tiny():
    return Settings(dx=.042,radial_extent=.126,axial_half_extent=.168,radius=.06,epsilon=.014)


@pytest.mark.parametrize('gain',[1.,2.])
def test_cartesian_energy_gradient_by_directional_difference(gain):
    c=replace(tiny(),free_gain=gain);rng=np.random.default_rng(122)
    shape=(3,*map(len,model.coordinates(c)))
    p=rng.uniform(.1,.8,size=shape);d=rng.normal(size=shape)
    delta=1e-6
    difference=(model.energy(p+delta*d,c)-model.energy(p-delta*d,c))/(2*delta)
    np.testing.assert_allclose(difference,np.sum(model.gradient(p,c)*d)*c.dx**3,rtol=1e-7,atol=1e-7)


def test_numpy_projection_matches_scalar_active_set():
    p=np.random.default_rng(12).normal(size=(3,3,4,5))
    expected=np.empty_like(p)
    for index in np.ndindex(p.shape[1:]): expected[(slice(None),*index)]=_project3(*p[(slice(None),*index)])
    np.testing.assert_allclose(model.project(p),expected,atol=5e-16)


@pytest.mark.parametrize('stretch',[1.,1.08])
def test_actual_grid_preparations_match_volume_and_conserve_simplex(stretch):
    c=Settings();p=model.initialize(c,stretch)
    assert p.shape==(3,90,90,120)
    np.testing.assert_allclose(model.volumes(p,c),c.target,rtol=1e-10)
    np.testing.assert_allclose(p.sum(axis=0),1,atol=3e-16)
    o=model.observe(p,c,0)
    assert o['core_components']==[1,1]
    if stretch==1:
        assert max(o['ellipticity'])<1e-12
    else:
        # Exact area-preserving ellipse has this normalized second moment.
        expected=(stretch**2-stretch**-2)/(stretch**2+stretch**-2)
        np.testing.assert_allclose(o['ellipticity'],expected,atol=1e-5)
        assert min(o['ellipticity'])>.05


def test_spherical_cap_geometry_is_independent_of_material_input():
    c=Settings();p=model.initialize(c)
    a=model.meridians(p,c);b=model.meridians(p,replace(c,free_gain=2))
    assert a==b and a['resolved']
    assert abs(a['angle_degrees']-2*np.degrees(np.arccos(.75)))<2


def test_cartesian_step_reduces_energy_and_keeps_phases_admissible():
    c=tiny();p=model.initialize(c)
    for _ in range(4):
        q=model.step(p,c,.0001)
        assert model.energy(q,c)<=model.energy(p,c)+1e-12
        assert q.min()>=0
        np.testing.assert_allclose(q.sum(axis=0),1,atol=5e-16)
        p=q


def test_constant_fields_have_no_artificial_boundary_laplacian():
    c=replace(tiny(),volume_stiffness=1e-100)
    p=np.zeros((3,*map(len,model.coordinates(c))));p[2]=1
    np.testing.assert_array_equal(model.gradient(p,c),0.)
    np.testing.assert_array_equal(model.step(p,c,.001),p)


def test_bad_perturbations_and_steps_rejected():
    for x in [0.,.9,np.nan]:
        with pytest.raises(ValueError):model.initialize(tiny(),x)
    for dt in [-1.,0.,np.nan]:
        with pytest.raises(ValueError):model.step(np.zeros((3,1,1,1)),tiny(),dt)
