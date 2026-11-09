from pathlib import Path
import sys
import numpy as np
from numpy.testing import assert_allclose
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'benchmarks/stage_response'))
import transient_diagnostic as d


def test_shared_clock_conflict_is_relaxed_but_not_counted_as_global_pass():
    ok=np.zeros((1,2,2,1),bool);ok[0,0,0,0]=True;ok[0,1,1,0]=True
    assert d.hierarchy(ok)==dict(shared_all=False,independent_clocks=True,independent_clocks_receptions=True,independent_all=True)


def test_within_litter_failure_survives_independent_parameters():
    ok=np.ones((2,3,4,5),bool);ok[:,1]=False
    assert not any(d.hierarchy(ok).values())


def test_shared_reception_and_mapping_are_separate_constraints():
    ok=np.zeros((1,2,1,2),bool);ok[0,0,0,0]=True;ok[0,1,0,1]=True
    h=d.hierarchy(ok);assert not h['independent_clocks'] and h['independent_clocks_receptions']
    ok=np.zeros((2,2,1,1),bool);ok[0,0]=True;ok[1,1]=True
    h=d.hierarchy(ok);assert not h['independent_clocks_receptions'] and h['independent_all']


def test_instantaneous_equilibrium_and_frozen_target_relaxation():
    N=np.linspace(.1,9,8);F=3.;r=.4;q=r*F/(1+N*N)
    m=d.metrics(np.r_[N,q,F],r)
    assert m['residual_max_scaled']==0 and abs(m['q_rho']+1)<1e-12
    delta=np.linspace(.1,.8,8)
    a=d.metrics(np.r_[N,q+delta,F],r);b=d.metrics(np.r_[N,q+delta*np.exp(-2),F],r)
    assert_allclose(b['residual_rms_scaled']/a['residual_rms_scaled'],np.exp(-2))


def test_sample_brackets_do_not_invent_crossing_time():
    assert d.sampled_intervals([False,False],[0,1]) is None
    assert d.sampled_intervals([False,True],[0,1])==dict(first_index=1,previous_time=0.,sample_time=1.)
    assert d.sampled_intervals([True,False],[0,1])['previous_time'] is None


def test_rank_ineligible_profiles_cannot_pass_joint_constraints():
    p=np.zeros((1,2,2,2,3));p[...,0]=.5;p[...,1]=-.6;p[...,2]=0
    rows=[dict(initial_error=0,arms={a:dict(observed_fraction=.5,observed_rho=-.6) for a in ['Control','PD03_1']})]
    f,r,v=d.local_constraints(p,np.array([.5]),rows)
    assert np.all(f==0) and np.all(r==0) and not v.any()
