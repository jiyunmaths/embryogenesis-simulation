import numpy as np
import pytest
from scipy.linalg import expm
from scipy.optimize._numdiff import approx_derivative

from embryo.extracellular import ExtracellularNetwork
from embryo.regulation import RegulatoryNetwork
from embryo.regulatory_assays import change_population, solve


def network(length=2., **kwargs):
    return ExtracellularNetwork(np.array([[0.,2,0],[2,0,1],[0,1,0]]),
                                np.array([.1,.2,.4]), length, **kwargs)


def test_exchange_preserves_amount_and_reaches_capacity_weighted_mean():
    m=network();F=np.array([1.,4.,9.]);E=m.capacities
    np.testing.assert_allclose(m.delta@np.ones(3),0,atol=1e-14)
    np.testing.assert_allclose(E@m.delta,0,atol=1e-14)
    path=np.array([expm(t*m.delta)@F for t in [0,.1,1,20]])
    np.testing.assert_allclose(path@E,E@F,atol=1e-12)
    assert np.all(path>0)
    np.testing.assert_allclose(path[-1],np.full(3,E@F/E.sum()),atol=1e-12)
    assert abs(path[-1,0]-F.mean())>.5


@pytest.mark.parametrize('length',[0.,2.,20.])
def test_full_analytic_jacobian_and_amount_balance(length):
    m=network(length);y=np.array([2.,7.,1.,.8,.1,2.,3.,8.,2.])
    np.testing.assert_allclose(m.jacobian(y),approx_derivative(m.rhs,y),atol=3e-8,rtol=3e-7)
    N,G,F=y.reshape(3,3)
    np.testing.assert_allclose(m.capacities@m.rhs(y)[6:],m.capacities@(N-F)/m.tau_f,atol=1e-12)


def test_modal_growth_matches_full_jacobian_for_unequal_capacities():
    m=network();s=m.linear_stability()
    np.testing.assert_allclose(m.rhs(m.uniform()),0,atol=2e-12)
    np.testing.assert_allclose(s['max_growth'],np.linalg.eigvals(m.jacobian(m.uniform())).real.max(),atol=1e-12)
    assert len(s['modal_growth'])==3
    assert s['laplacian_eigenvalues'][1]>0


def test_timescale_changes_do_not_change_equilibrium_transport_kernel():
    fast=network();slow=network(tau_g=1.,tau_f=1.)
    N=np.array([.1,3.,9.]);F=fast.equilibrium_signal(N);G=F/(1+N*N)
    y=np.r_[N,G,F]
    for m in [fast,slow]:
        np.testing.assert_allclose(m.rhs(y)[3:],0,atol=1e-12)
        np.testing.assert_allclose(m.rhs(y)[:3],m.reduced_rhs(N),atol=1e-12)
    np.testing.assert_allclose(fast.reduced_rhs(N),slow.reduced_rhs(N),atol=1e-14)
    assert not np.allclose(fast.jacobian(y),slow.jacobian(y))


def test_zero_exchange_recovers_autocrine_and_strong_exchange_uses_volume_weights():
    N=np.array([.1,3.,9.]);y=np.r_[N,N/(1+N*N),N]
    np.testing.assert_allclose(network(0).rhs(y),RegulatoryNetwork(np.eye(3)).rhs(y))
    m=network(1e6);F=m.equilibrium_signal(N)
    np.testing.assert_allclose(F,np.full(3,m.capacities@N/m.capacities.sum()),atol=2e-6)


@pytest.mark.parametrize('operation',['remove','add','sham'])
def test_interventions_account_for_separate_extracellular_amount(operation):
    m=network();v=m.capacities/.1;g=dict(delta=m.delta*.1,volumes=v,ids=[10,20,30])
    y=np.array([[2.,7.,1.],[.8,.1,2.],[3.,8.,2.]])
    selected=[] if operation=='sham' else [10,30]
    out=change_population(g,y.ravel(),selected,operation,extracellular_fraction=.1)
    expected=np.zeros(3) if operation=='sham' else (1 if operation=='add' else -1)*(y[:,[0,2]]@v[[0,2]])*np.array([1,1,.1])
    np.testing.assert_allclose(out['amount_change'],expected,atol=1e-13)
    np.testing.assert_allclose(out['extracellular_volumes'],out['volumes']*.1)


def test_dual_solvers_on_dynamic_extracellular_system():
    m=network();g=dict(delta=m.delta*.1,volumes=m.capacities/.1,ids=[10,20,30])
    y=m.uniform();y[0]*=1.01;g=change_population(g,y,extracellular_fraction=.1)
    config=dict(model='extracellular',extracellular_volume_fraction=.1,
                length_squared_by_mode=dict(local=2.),alpha=10.,K=.9,tau_g=.1,tau_f=.1,rtol=1e-10,atol=1e-12)
    result=solve(g,'local',config,10.,.1)
    assert result['solver_log']<1e-5
    assert np.max(abs(result['paths']['Radau'][-1]-y))>.01


def test_invalid_geometry_rejected():
    with pytest.raises(ValueError):ExtracellularNetwork([[0,1],[2,0]],[1,1],1)
    with pytest.raises(ValueError):ExtracellularNetwork([[0,1],[1,0]],[1,0],1)
    with pytest.raises(ValueError):network(-1)
