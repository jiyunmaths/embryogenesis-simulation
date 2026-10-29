import numpy as np
import pytest
from scipy.optimize._numdiff import approx_derivative
from embryo.extracellular import VacantExtracellularNetwork, eliminate_vacant_sites, kron_conductance
from embryo.regulatory_assays import removal_arm, make_model
from test_retained_space import graph, config


def test_decay_control_changes_only_vacant_sink_and_preserves_amount_balance():
    a=graph();state=np.array([2.,7.,1.,.8,.1,2.,3.,8.,2.]);c=config()
    r=removal_arm(a,state,[20],c,'retained');z=removal_arm(a,state,[20],c,'no_vacant_decay')
    for k in r:np.testing.assert_array_equal(r[k],z[k])
    mr=make_model(r,'local',c);mz=make_model(z,'local',c);y=z['initial']
    expected=np.zeros(len(y));expected[5]=y[5]/c['tau_f']
    np.testing.assert_allclose(mz.rhs(y)-mr.rhs(y),expected,atol=1e-12)
    np.testing.assert_allclose(mz.jacobian(y),approx_derivative(mz.rhs,y),rtol=3e-7,atol=3e-8)
    E=mz.capacities;F=y[4:]
    np.testing.assert_allclose(E@mz.rhs(y)[4:],(E[mz.sites]@y[:2]-(E*mz.decay)@F)/mz.tau_f,atol=1e-12)


def test_eliminating_bridge_creates_series_conductance_not_sink():
    a=graph();g=a['delta']*a['volumes'][:,None];np.fill_diagonal(g,0)
    k=kron_conductance(g,[0,2]);np.testing.assert_allclose(k,[[0,2/3],[2/3,0]],atol=1e-14)
    d=eliminate_vacant_sites(g,[.1,.2,.4],.4,np.array([0,2]),0.)
    np.testing.assert_allclose(d['excess_sink'],0,atol=1e-14)
    np.testing.assert_allclose(d['response']@np.ones(2),1,atol=1e-14)


def test_general_schur_signal_comparison_and_route_ordering():
    rng=np.random.default_rng(104);g=rng.uniform(.1,1,(7,7));g=(g+g.T)/2;np.fill_diagonal(g,0)
    E=rng.uniform(.1,3,7);s=np.array([5,1,3,0]);N=rng.uniform(.1,10,4)
    S=[];responses=[]
    for decay in [0.,1.]:
        r=eliminate_vacant_sites(g,E,.37,s,decay);d=np.full(7,decay);d[s]=1
        m=VacantExtracellularNetwork(g,E,.37,s,decay=d)
        np.testing.assert_allclose(r['response']@N,m.equilibrium_signal(N)[s],atol=1e-12)
        S.append(r['operator']);responses.append(r['response'])
    assert np.min(responses[0]-responses[1])>=-1e-12
    assert np.linalg.eigvalsh(S[1]-S[0]).min()>-1e-12
    deleted=g[np.ix_(s,s)];kd=np.diag(deleted.sum(1))-deleted
    assert np.linalg.eigvalsh(S[0]-np.diag(E[s])-.37*kd).min()>-1e-12
    assert np.max(abs((S[1]-S[0])-np.diag(np.diag(S[1]-S[0]))))>1e-4


def test_kron_dynamic_arm_shares_stationary_occupied_equations():
    a=graph();state=np.array([2.,7.,1.,.8,.1,2.,3.,8.,2.]);c=config()
    z=removal_arm(a,state,[20],c,'no_vacant_decay');k=removal_arm(a,state,[20],c,'kron_routes')
    mz=make_model(z,'local',c);mk=make_model(k,'local',c);N=np.array([2.,1.])
    np.testing.assert_allclose(mz.equilibrium_signal(N)[mz.sites],mk.equilibrium_signal(N),atol=1e-12)
    np.testing.assert_allclose(mz.reduced_rhs(N),mk.reduced_rhs(N),atol=1e-12)
    np.testing.assert_array_equal(k['initial'],state[[0,2,3,5,6,8]])
    np.testing.assert_allclose(k['expected_amount_change'],[-14,-.2,-1.6],atol=1e-12)


@pytest.mark.parametrize('decay',[[-1,1,1],[1,np.nan,1],[1,1]])
def test_invalid_decay_rejected(decay):
    with pytest.raises(ValueError):VacantExtracellularNetwork(np.zeros((3,3)),np.ones(3),1,np.array([0,2]),decay=decay)


def test_disconnected_zero_sink_vacancy_rejects_stationary_elimination():
    with pytest.raises(np.linalg.LinAlgError):eliminate_vacant_sites(np.zeros((2,2)),np.ones(2),1,np.array([0]),0)
