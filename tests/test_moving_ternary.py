import numpy as np
from embryo import moving_ternary as m
from embryo import junction_ternary as ref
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
