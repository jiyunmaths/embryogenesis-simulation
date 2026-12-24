import numpy as np
from embryo import moving_ternary_stable as m
from embryo import junction_ternary_stable as ref
from embryo import interface_contact_reference as original


def test_compiled_energy_force_and_trajectory_match_numpy():
    rng=np.random.default_rng(117)
    u=rng.uniform(.2,1,(4,7,9));u/=u.sum(0)
    e,f=m.energy_force(u,m.tensions(),.02,.03)
    er,fr=ref.energy_force(u,m.tensions(),.02,.03,1.)
    np.testing.assert_allclose(e,er,rtol=1e-13)
    np.testing.assert_allclose(f,fr,atol=3e-12)
    u,fixed,_=m.initialize(.02,seed=.001)
    evolved,stats=m.advance(u,m.tensions(),.02,.03,.00005,8,fixed)
    expected=u.copy()
    for _ in range(8):
        _,force=ref.energy_force(expected,m.tensions(),.02,.03,1.)
        rate=original.rate(expected,force);rate[:,fixed]=0
        expected+=.00005*rate
    np.testing.assert_allclose(evolved,expected,atol=1e-12,rtol=0)
    np.testing.assert_array_equal(evolved[:,fixed],u[:,fixed])
    assert stats[1]<=1e-12 and stats[2]<1e-12 and stats[3]>=0
    assert stats[0]<=m.energy_force(u,m.tensions(),.02,.03)[0]


def test_split_step_exact_and_absent_phase_invariant():
    u,fixed,_=m.initialize(.02)
    whole,_=m.advance(u,m.tensions(),.02,.03,.00005,8,fixed)
    half,_=m.advance(u,m.tensions(),.02,.03,.00005,4,fixed)
    rest,_=m.advance(half.copy(),m.tensions(),.02,.03,.00005,4,fixed)
    np.testing.assert_array_equal(whole,rest)
    assert whole[3].max()==0


def test_observer_uses_candidate_rate_and_retains_tangent_bands():
    u,_,_=m.initialize(.02,seed=.001)
    r=m.observe(u,.02)
    _,force=ref.energy_force(u,m.tensions(),.02,.03,1.)
    x,y=m.coordinates(.02)
    v=original.rate(u,force);v[:,x*x+y*y>=.45**2]=0
    np.testing.assert_allclose(r['phase_rate'],np.max(abs(v)),atol=1e-12)
    assert len(r['tangents'])==3
    assert not r['local']['applicable']
    np.testing.assert_allclose(r['extra_phase_integral'],np.sum(u[3])*.02**2,rtol=1e-15,atol=0)


def test_local_growth_does_not_silently_skip_saturated_voxel():
    u,_,_=m.initialize(.02)
    u[:,25,25]=[1,0,0,0]
    _,force=m.energy_force(u,m.tensions(),.02,.03)
    r=m.local_readout(u,force,.02)
    assert r['applicable'] and not r['growth_resolved']
    assert r['singular_voxels']==1 and r['maximum_growth_coefficient'] is None


def test_stable_potential_identity_off_simplex_and_near_pure_vertices():
    import mpmath
    mp=mpmath.mp.clone();mp.dps=80
    cases=[np.array([.2,.3,.4,.2]),np.array([1.001,.01,.002,.0001])]
    cases += [np.array([1-3*eps,eps,2*eps,0.]) for eps in [1e-4,1e-8,1e-12,1e-16]]
    for values in cases:
        g,dg=ref.potential(values[:,None])
        q=[mp.mpf(float(v)) for v in values];s2=sum(v*v for v in q)
        exact=mp.mpf(1)/12+s2*s2/4-sum(v**3 for v in q)/3
        assert abs((mp.mpf(float(g[0]))-exact)/exact)<mp.mpf('1e-12')
        for i in range(4):
            truth=q[i]*(s2-q[i])
            if truth:assert abs((mp.mpf(float(dg[i,0]))-truth)/truth)<mp.mpf('1e-12')
            else:assert dg[i,0]==0


def test_actual_grid_forces_match_without_omitting_fixed_voxels():
    for dx in [.02,.01]:
        u,_,_=m.initialize(dx)
        e,f=m.energy_force(u,m.tensions(),dx,.03)
        er,fr=ref.energy_force(u,m.tensions(),dx,.03,1.)
        assert abs(e-er)<1e-10
        assert np.max(abs(f-fr))<1e-10


def test_concentrated_field_force_matches_independent_high_precision_energy():
    import importlib.util
    from pathlib import Path
    path=Path(__file__).resolve().parents[1]/'archive/study-reviews/2026-11-08-junction-ternary/precision_audit.py'
    spec=importlib.util.spec_from_file_location('stable_precision_test',path)
    audit=importlib.util.module_from_spec(spec);spec.loader.exec_module(audit)
    for eps in [1e-8,1e-12,1e-16]:
        u=np.broadcast_to(np.array([1-3*eps,eps,2*eps,0.])[:,None,None],(4,3,3)).copy()
        _,force=ref.energy_force(u,m.tensions(),.02,.03,1.)
        analytic=(force[3,1,1]-np.sum(u[:3,1,1]*force[:3,1,1]))*.02**2
        mp,energy=audit.local_energy(u,(1,1),m.tensions(),.02,.03,1.)
        exact=mp.diff(energy,mp.mpf(0))
        assert abs((mp.mpf(float(analytic))-exact)/exact)<mp.mpf('1e-10')
