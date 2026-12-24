from itertools import combinations, permutations
import importlib.util
from pathlib import Path
import numpy as np
import pytest
from embryo import junction_ternary as b
from embryo import junction_barrier as quartic
from embryo import junction_diagnostics as d
from embryo import interface_contact_reference as ref
from embryo import moving_junction as m


def mixed():
    rng=np.random.default_rng(8217)
    u=rng.uniform(.1,.9,(4,7,8))
    return u/u.sum(0)


def test_energy_derivatives_unconstrained_and_on_simplex():
    u=mixed();rng=np.random.default_rng(719)
    for tangent in [False,True]:
        v=rng.normal(size=u.shape)
        if tangent:v-=v.mean(0)
        _,force=b.energy_force(u,m.tensions(),.02,.03,3)
        eps=1e-6
        numeric=(b.energy_force(u+eps*v,m.tensions(),.02,.03,3)[0]-
                 b.energy_force(u-eps*v,m.tensions(),.02,.03,3)[0])/(2*eps)
        assert numeric==pytest.approx(np.sum(v*force)*.02**2,abs=2e-8,rel=2e-8)


def test_all_label_permutations():
    u=mixed();s=m.tensions();energy,force=b.energy_force(u,s,.02,.03,3)
    for perm in permutations(range(4)):
        p=list(perm)
        ep,fp=b.energy_force(u[p],s[np.ix_(p,p)],.02,.03,3)
        assert ep==pytest.approx(energy,abs=2e-13)
        np.testing.assert_allclose(fp,force[p],atol=2e-12,rtol=1e-13)


def test_binary_energy_and_active_motion_preserved_but_absent_force_changes():
    for pair in combinations(range(4),2):
        for dx in [.02,.01]:
            u=ref.planar(m.tensions(),pair,dx)
            e0,f0=ref.energy_force(u,m.tensions(),dx,.03)
            for strength in [0,.03,.1,.3,1,3,10]:
                e,f=b.energy_force(u,m.tensions(),dx,.03,strength)
                assert e==e0
                np.testing.assert_array_equal(f[list(pair)],f0[list(pair)])
                np.testing.assert_array_equal(ref.rate(u,f),ref.rate(u,f0))
                absent=[k for k in range(4) if k not in pair]
                expected=b.prefactor(m.tensions(),.03,strength)*u[pair[0]]*u[pair[1]]
                np.testing.assert_allclose(f[absent]-f0[absent],np.stack([expected]*2),atol=1e-14)
                if strength:assert np.max(f[absent]-f0[absent])>0


def test_ternary_active_motion_really_changes():
    u=mixed();u[3]=0;u[:3]/=u[:3].sum(0)
    e0,f0=ref.energy_force(u,m.tensions(),.02,.03)
    e,f=b.energy_force(u,m.tensions(),.02,.03,1)
    assert e>e0
    assert np.max(abs(ref.rate(u,f)[:3]-ref.rate(u,f0)[:3]))>1
    np.testing.assert_array_equal(ref.rate(u,f)[3],np.zeros(u.shape[1:]))


def test_insertion_polynomial_slope_and_mobility_limit():
    u=mixed();u[3]=0;u[:3]/=u[:3].sum(0)
    q=np.linspace(.1,.8,56).reshape(7,8)
    _,added_force=b.correction(u,m.tensions(),.02,.03,1)
    analytical=b.added_slope_density(u,m.tensions(),.03,1)
    np.testing.assert_allclose(added_force[3]-np.sum(u[:3]*added_force[:3],axis=0),analytical,atol=2e-14)
    e0,f0=b.energy_force(u,m.tensions(),.02,.03,1)
    slope,growth=b.local_response(u,f0)
    for eta in [1e-6,1e-5,1e-4,1e-3]:
        v=d.insertion(u,q,eta)
        added=b.correction(v,m.tensions(),.02,.03,1)[0]
        poly=b.insertion_polynomial(u,q,eta,m.tensions(),.02,.03,1)
        assert added==pytest.approx(poly,rel=2e-15)
    eta=1e-6;v=d.insertion(u,q,eta)
    e,f=b.energy_force(v,m.tensions(),.02,.03,1)
    e2=b.energy_force(d.insertion(u,q,2*eta),m.tensions(),.02,.03,1)[0]
    assert (-3*e0+4*e-e2)/(2*eta)==pytest.approx(np.sum(q*slope)*.02**2,abs=2e-8)
    np.testing.assert_allclose(ref.rate(v,f)[3]/eta,q*growth,atol=.01,rtol=1e-4)


def test_dilute_penalty_scales_linearly_instead_of_quadratically():
    cubic=[];fourth=[]
    for eps in [1e-3,1e-4]:
        u=np.array([[1-3*eps],[eps],[2*eps],[0.]])
        cubic.append(float(b.added_slope_density(u,m.tensions(),.03,1)[0]))
        _,f=quartic.correction(u,m.tensions(),.01,.03,1)
        fourth.append(float(f[3,0]))
    assert cubic[1]/cubic[0]==pytest.approx(.1,rel=.005)
    assert fourth[1]/fourth[0]==pytest.approx(.01,rel=.005)


def test_mobility_conservation_and_dissipation():
    u=mixed();_,f=b.energy_force(u,m.tensions(),.02,.03,1);v=ref.rate(u,f)
    np.testing.assert_allclose(v.sum(0),0,atol=2e-13)
    expected=-sum(np.sum(u[i]*u[j]/((1-u[i])*(1-u[j]))*(f[i]-f[j])**2)
                  for i,j in combinations(range(4),2))*.02**2
    assert expected<0
    assert np.sum(f*v)*.02**2==pytest.approx(expected,rel=1e-14)


def test_uniform_bound_and_invalid_parameters():
    u=np.full((4,3),.25)
    e,_=b.correction(u,m.tensions(),.02,.03,1)
    assert e==pytest.approx(b.prefactor(m.tensions(),.03,1)*3*.02/16)
    for strength in [-1,np.inf,np.nan]:
        with pytest.raises(ValueError):b.correction(u,m.tensions(),.02,.03,strength)
    with pytest.raises(ValueError):b.correction(u,m.tensions(),0,.03,1)


def test_selection_requires_all_local_and_planar_controls():
    path=Path(__file__).resolve().parents[1]/'archive/study-runs/2026-11-08-junction-ternary/run.py'
    spec=importlib.util.spec_from_file_location('ternary_screen',path)
    runner=importlib.util.module_from_spec(spec);spec.loader.exec_module(runner)
    broad=[dict(broad_pass=True) for _ in range(24)]
    removal=[dict(energy_change=-1e-4) for _ in range(4)]
    controls=[dict(exact_energy=True,exact_active_force=True,exact_rate=True) for _ in range(12)]
    local=[dict(probe=dict(derivative_verified=True,polynomial_verified=True),
                minimum_slope_density=1.,localized_failure=False,maximum_growth_coefficient=-1.) for _ in range(12)]
    planar=[dict(broad_pass=True) for _ in range(2)]
    assert runner.decision(broad,removal,controls,local,planar)['eligible_for_moving_registration']
    local[0]['maximum_growth_coefficient']=.1
    result=runner.decision(broad,removal,controls,local,planar)
    assert result['local_energy_pass'] and not result['eligible_for_moving_registration']
    local[0]['maximum_growth_coefficient']=-1.
    local[0]['minimum_slope_density']=-.1
    assert not runner.decision(broad,removal,controls,local,planar)['eligible_for_moving_registration']
    local[0]['minimum_slope_density']=1.
    planar[0]['broad_pass']=False
    assert not runner.decision(broad,removal,controls,local,planar)['eligible_for_moving_registration']
    planar[0]['broad_pass']=True
    for args in [(broad[:-1],removal,controls,local,planar),
                 (broad,removal[:-1],controls,local,planar),
                 (broad,removal,controls[:-1],local,planar),
                 (broad,removal,controls,local[:-1],planar),
                 (broad,removal,controls,local,planar[:-1])]:
        assert not runner.decision(*args)['eligible_for_moving_registration']
