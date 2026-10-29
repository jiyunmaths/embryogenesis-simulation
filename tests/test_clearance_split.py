import numpy as np
import pytest
from scipy.optimize._numdiff import approx_derivative
from embryo.extracellular import clearance_rates, VacantExtracellularNetwork, ExtracellularNetwork
from embryo.regulatory_assays import removal_arm, make_model, solve, log_error
from test_retained_space import graph, config


def setup_model():
    a=graph();g=a['delta']*a['volumes'][:,None];np.fill_diagonal(g,0)
    return a,g,.1*a['volumes'],np.array([0,2])


def test_uptake_is_an_amount_clearance_capacity_not_a_bulk_decay_rate():
    E=np.array([.1,.2,.4]);s=np.array([0,2]);U=np.array([.08,.32])
    np.testing.assert_allclose(clearance_rates(E,s,.2,U),[1,.2,1])
    np.testing.assert_allclose(clearance_rates(2*E,s,.2,U),[.6,.2,.6])
    np.testing.assert_allclose(E*(clearance_rates(E,s,.2,U)-.2),[.08,0,.32])


@pytest.mark.parametrize('theta',[0.,.25,.5,.75,1.])
def test_intact_equations_cannot_identify_clearance_split(theta):
    a,g,E,s=setup_model();s=np.arange(3);U=(1-theta)*E
    m=VacantExtracellularNetwork(g,E,.4,s,bulk_decay=theta,cell_uptake=U)
    old=ExtracellularNetwork(g,E,.4);y=np.array([2.,7.,1.,.8,.1,2.,3.,8.,2.])
    np.testing.assert_allclose(m.rhs(y),old.rhs(y),rtol=1e-14,atol=1e-12)
    np.testing.assert_allclose(m.jacobian(y),old.jacobian(y),rtol=1e-14,atol=1e-12)
    np.testing.assert_allclose(m.equilibrium_signal(y[:3]),old.equilibrium_signal(y[:3]),atol=1e-13)


def test_split_jacobian_and_separate_amount_losses():
    a,g,E,s=setup_model();U=.7*E[s]
    m=VacantExtracellularNetwork(g,E,.4,s,bulk_decay=.3,cell_uptake=U)
    y=np.array([2.,7.,.8,.1,3.,8.,2.]);F=y[4:]
    np.testing.assert_allclose(m.jacobian(y),approx_derivative(m.rhs,y),rtol=3e-7,atol=3e-8)
    expected=(E[s]@y[:2]-.3*(E@F)-U@F[s])/m.tau_f
    np.testing.assert_allclose(E@m.rhs(y)[4:],expected,atol=1e-12)


@pytest.mark.parametrize('theta,reference',[(0.,'no_vacant_decay'),(1.,'retained')])
def test_endpoint_splits_reproduce_existing_full_paths(theta,reference):
    a,g,E,s=setup_model();c=dict(config(),clearance_fractions={'split':theta})
    y=np.array([2.,7.,1.,.8,.1,2.,3.,8.,2.])
    new=removal_arm(a,y,[20],c,'split');old=removal_arm(a,y,[20],c,reference)
    np.testing.assert_array_equal(new['initial'],old['initial'])
    np.testing.assert_array_equal(new['extracellular_conductance'],old['extracellular_conductance'])
    assert len(new['cell_uptake_capacity'])==2
    x=solve(new,'local',c,3,.1);z=solve(old,'local',c,3,.1)
    assert all(log_error(x['paths'][method],z['paths'][method])<1e-8 for method in ['Radau','BDF'])


def test_removal_removes_uptake_without_removing_extracellular_capacity():
    a,g,E,s=setup_model();theta=.25;c=dict(config(),clearance_fractions={'split':theta})
    y=np.array([2.,7.,1.,.8,.1,2.,3.,8.,2.]);out=removal_arm(a,y,[20],c,'split')
    np.testing.assert_array_equal(out['extracellular_volumes'],E)
    np.testing.assert_allclose(out['cell_uptake_capacity'],.75*E[s])
    np.testing.assert_allclose(make_model(out,'local',c).decay,[1,.25,1])
    assert out['expected_amount_change'][-1]==0


@pytest.mark.parametrize('kwargs',[{'decay':[1,1,1],'bulk_decay':.5,'cell_uptake':[.1,.2]},
    {'bulk_decay':.5},{'cell_uptake':[.1,.2]},{'bulk_decay':-1,'cell_uptake':[.1,.2]},
    {'bulk_decay':.5,'cell_uptake':[-1,.2]},{'bulk_decay':.5,'cell_uptake':[.1]}])
def test_ambiguous_or_invalid_loss_parameters_rejected(kwargs):
    a,g,E,s=setup_model()
    with pytest.raises(ValueError):VacantExtracellularNetwork(g,E,.4,s,**kwargs)
