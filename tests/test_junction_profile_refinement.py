import importlib.util
from pathlib import Path
import numpy as np
import pytest
from embryo import junction_profile_refinement as p
from embryo import moving_ternary_stable as moving
from embryo import interface_contact_reference as base
from embryo import junction_ternary_stable as stable
from embryo import junction_ternary as ternary


def test_cubic_basis_preserves_constant_and_gradient_partition():
    centers=np.arange(-5,6)
    x=np.linspace(-2,2,31)
    w,dw=p.basis(x[:,None]-centers)
    assert np.min(w)>=0
    np.testing.assert_allclose(w.sum(1),1,atol=1e-14)
    np.testing.assert_allclose(dw.sum(1),0,atol=1e-14)
    eps=1e-6
    np.testing.assert_allclose((p.basis(x[:,None]-centers+eps)[0]-p.basis(x[:,None]-centers-eps)[0])/(2*eps),dw,atol=1e-9)


def test_reconstruction_positive_partition_and_analytic_gradient():
    rng=np.random.default_rng(19);u=rng.uniform(.01,1,(4,100,100));u/=u.sum(0)
    a=np.array([-.03,0,.03]);origin=[-.105,-.145]
    v,g=p.profile(a,.03,u,origin)
    assert v.min()>=0
    np.testing.assert_allclose(v.sum(0),1,atol=1e-13)
    eps=1e-7
    for axis in range(2):
        plus=origin.copy();minus=origin.copy();plus[axis]+=eps;minus[axis]-=eps
        fd=(p.profile(a,.03,u,plus)[0]-p.profile(a,.03,u,minus)[0])/(2*eps)
        np.testing.assert_allclose(fd,g[axis],rtol=1e-7,atol=1e-8)
    with pytest.raises(ValueError):p.profile(a,.03,u,[.49,0])


def test_bump_support_and_analytic_gradient():
    x,y=np.meshgrid(np.linspace(-.08,.08,25),np.linspace(-.08,.08,25),indexing='ij')
    b,g=p.bump(x,y,.06);assert np.all(b[x*x+y*y>=.06**2]==0)
    eps=1e-7
    np.testing.assert_allclose((p.bump(x+eps,y,.06)[0]-p.bump(x-eps,y,.06)[0])/(2*eps),g[0],rtol=1e-6,atol=1e-7)
    assert b.max()==1


def test_continuous_weak_slope_matches_finite_energy_variation():
    dx=.005;a,(x,y)=p.coordinates(dx);u,g=p.profile(a,.03);b,gb=p.bump(x,y,.06);v,gv=p.direction(u,g,b,gb);s=moving.tensions()
    result=p.continuous(u,g,b,gb,s,.03,dx)
    def energy(u,g):
        c,_=base.coefficient(u,s);potential,_=stable.potential(u)
        e=(3/.03*c*potential+1.5*.03*c*np.sum(g*g,axis=(0,1))).sum()*dx*dx
        correction,_=ternary.correction(u,s,dx,.03,1.)
        return e+correction
    eps=1e-6
    derivative=(energy(u+eps*v,g+eps*gv)-energy(u-eps*v,g-eps*gv))/(2*eps)
    assert np.isclose(derivative,result['integrated_slope'],rtol=1e-6,atol=1e-9)


def test_planar_pointwise_continuum_identity_and_refinement():
    sigma=moving.tensions()[0,2];mean=moving.tensions()[np.triu_indices(4,1)].mean();delta=.03
    a=np.linspace(-.09,.09,70);u,g=p.profile(a,delta);q=u[0];r=u[2]
    lap=q*r*(1-2*q)/delta**2
    mu0=3*sigma/delta*q*r*(r-q)-3*delta*sigma*lap
    mu2=-mu0;mu3=3*mean/delta*q*r
    np.testing.assert_allclose(mu3-q*mu0-r*mu2,3*mean/delta*q*r,atol=1e-10)
    np.testing.assert_allclose(q/r*(mu0-mu3)+r/q*(mu2-mu3),-3*mean/delta*(q*q+r*r),atol=1e-10)
    errors=[]
    for dx in [.01,.005,.0025]:
        a,(x,y)=p.coordinates(dx);u,g=p.profile(a,delta);b,gb=p.bump(x,y,.06)
        d=p.discrete(u,b,moving.tensions(),delta,dx)
        exact=float((b*3*mean/delta*u[0]*u[2]).sum()/b.sum())
        errors.append(abs(d['mean_slope']-exact))
    assert errors[2]<errors[1]<errors[0]


def test_singular_growth_is_unresolved_not_clipped():
    a,(x,y)=p.coordinates(.02);u=np.zeros((4,len(a),len(a)));u[0]=1;b,_=p.bump(x,y,.06)
    d=p.discrete(u,b,moving.tensions(),.03,.02)
    assert not d['growth_resolved'] and d['mean_growth'] is None


def test_registered_panel_and_sign_floor():
    assert p.sign(-1e-8)=='unresolved' and p.sign(-1e-4)=='negative'
    assert not p.agreement(-1,1)
    path=Path(__file__).resolve().parents[1]/'archive/study-runs/2026-11-08-junction-profile-refinement/run.py'
    spec=importlib.util.spec_from_file_location('profile_runner',path);w=importlib.util.module_from_spec(spec);spec.loader.exec_module(w)
    c=w.read(w.CONFIG);assert len(c['profiles'])*len(c['spacings'])*len(c['radii'])==24
    with pytest.raises(ValueError):w.decide([],[],c)
