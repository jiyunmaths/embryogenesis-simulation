import numpy as np
import pytest
from scipy.spatial.transform import Rotation
from embryo import interface_contact_reference as m


def test_matrix_can_express_nonadditive_tensions_and_rejects_invalid_material():
    s=m.panel_tensions();assert m.additive_fit(s)[1]>.1
    for bad in [s+np.eye(4),s+np.triu(np.ones_like(s),1),np.zeros((3,3))]:
        with pytest.raises(ValueError):m.validate_tensions(bad)
    bad=s.copy();bad[0,1]=bad[1,0]=10
    with pytest.raises(ValueError,match='triangle'):m.validate_tensions(bad)


@pytest.mark.parametrize('shape',[(4,17),(4,7,9)])
def test_discrete_force_matches_directional_energy_derivative(shape):
    rng=np.random.default_rng(813);u=rng.uniform(.2,1,size=shape);u/=u.sum(0)
    v=rng.normal(size=shape);v-=v.mean(0);s=m.panel_tensions();dx=.02
    energy,force=m.energy_force(u,s,dx,.03)
    step=1e-6
    numerical=(m.energy_force(u+step*v,s,dx,.03)[0]-m.energy_force(u-step*v,s,dx,.03)[0])/(2*step)
    assert numerical==pytest.approx(float(np.sum(force*v)*dx**(len(shape)-1)),rel=1e-7,abs=1e-9)
    velocity=m.rate(u,force)
    assert np.max(abs(velocity.sum(0)))<1e-10
    assert np.sum(velocity*force)<=0


def test_binary_energy_is_prescribed_tension_and_absent_phases_do_not_change_it():
    s=m.panel_tensions();u=m.planar(s,(0,2),.005)
    e,f=m.energy_force(u,s,.005,.03)
    assert e==pytest.approx(s[0,2],rel=.002)
    reduced=s[np.ix_([0,2],[0,2])]
    ee,ff=m.energy_force(u[[0,2]],reduced,.005,.03)
    assert abs(e-ee)<1e-12
    np.testing.assert_allclose(f[[0,2]],ff,atol=1e-10)
    assert np.max(abs(m.rate(u,f)[[1,3]]))==0


def test_phase_permutation_invariance():
    s=m.panel_tensions();u=m.planar(s,(0,2),.01,seed=.001);p=np.array([2,0,3,1])
    e,f=m.energy_force(u,s,.01,.03);ee,ff=m.energy_force(u[p],s[np.ix_(p,p)],.01,.03)
    assert abs(e-ee)<1e-12
    np.testing.assert_allclose(ff,f[p],atol=1e-10)


def test_evolution_preserves_simplex_boundaries_and_dissipates():
    s=m.panel_tensions();u=m.planar(s,(0,2),.01,seed=.001)
    end,r=m.evolve(u,s,.01,.03,.00005,.001)
    assert end.min()>=0 and r['simplex_error']<1e-12
    assert r['final_energy']<=r['initial_energy'] and r['boundary_change']==0
    assert r['time']==pytest.approx(.001)


@pytest.mark.parametrize('tensions',[[1,1,1],[1,1.3,1.6]])
def test_sharp_junction_matches_independent_force_triangle(tensions):
    a=m.sharp_junction(tensions,[.2,-.15]);b=m.sharp_junction(tensions,[-.12,.2])
    assert a['force_residual']<1e-7 and a['angle_error']<1e-4
    np.testing.assert_allclose(a['location'],b['location'],atol=1e-7)


@pytest.mark.parametrize('rotate',[False,True])
def test_direct_face_contact_area_and_positive_gap(rotate):
    rotation=Rotation.from_rotvec([.3,.7,.2]).as_matrix() if rotate else np.eye(3)
    n=rotation[:,2];a=m.disk_face(.2,64,rotation)
    assert m.shared_face_area(a,a,n,-n)==pytest.approx(32*.2**2*np.sin(2*np.pi/64),rel=1e-12)
    for gap in [.25*.0425,.0425,4*.0425]:
        b=m.disk_face(.2,64,rotation,z=gap)
        assert m.shared_face_area(a,b,n,-n)==0


def test_polygon_overlap_edge_touch_and_unequal_faces():
    a=np.array([[0,0,0],[1,0,0],[1,1,0],[0,1,0.]])
    assert m.shared_face_area(a,a+[.5,0,0],[0,0,1],[0,0,-1])==pytest.approx(.5)
    assert m.shared_face_area(a,a+[1,0,0],[0,0,1],[0,0,-1])==0
    assert m.shared_face_area(a,a+[1,1,0],[0,0,1],[0,0,-1])==0
    assert m.shared_face_area(a,a*.5,[0,0,1],[0,0,-1])==pytest.approx(.25)
    with pytest.raises(ValueError,match='Interpenetrating'):m.shared_face_area(a,a-[0,0,.01],[0,0,1],[0,0,-1])
    with pytest.raises(ValueError,match='Unresolved'):m.shared_face_area(a,a+[0,0,2e-15],[0,0,1],[0,0,-1])
