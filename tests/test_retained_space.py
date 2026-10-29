import numpy as np
import pytest
from scipy.optimize import linprog
from scipy.optimize._numdiff import approx_derivative
from scipy.spatial.distance import cdist

from embryo.extracellular import ExtracellularNetwork,VacantExtracellularNetwork
from embryo.expression import profiles,profile_distance,expression_response,continuous_decision
from embryo.regulatory_assays import retain_space,solve,log_error


def graph():
    g=np.array([[0.,2,0],[2,0,1],[0,1,0]]);v=np.array([1.,2.,4.])
    return dict(ids=[10,20,30],volumes=v,delta=(g-np.diag(g.sum(1)))/v[:,None])


def config():
    return dict(model='extracellular',alpha=10.,K=.9,tau_g=.1,tau_f=.1,extracellular_volume_fraction=.1,
                length_squared_by_mode=dict(local=.4),rtol=1e-10,atol=1e-12,late_window=1.,
                limits=dict(residual=1e-6,growth=-1e-8),continuous_limits=dict(late_drift=1e-3,effect_guard=1e-4))


def model(sites=(0,2)):
    g=graph();v=g['volumes'];edges=v[:,None]*g['delta'];np.fill_diagonal(edges,0)
    return VacantExtracellularNetwork(edges,.1*v,.4,np.array(sites))


def test_occupied_limit_exactly_recovers_existing_model():
    m=model((0,1,2));old=ExtracellularNetwork(m.conductance,m.capacities,m.length_squared)
    y=np.array([2.,7.,1.,.8,.1,2.,3.,8.,2.])
    np.testing.assert_allclose(m.rhs(y),old.rhs(y),rtol=1e-14,atol=1e-12)
    np.testing.assert_allclose(m.jacobian(y),old.jacobian(y),rtol=1e-14,atol=1e-12)
    np.testing.assert_array_equal(m.classify(y),old.classify(y))


def test_vacancy_jacobian_and_secretion_amount_balance():
    m=model();y=np.array([2.,7.,.8,.1,3.,8.,2.])
    np.testing.assert_allclose(m.jacobian(y),approx_derivative(m.rhs,y),rtol=3e-7,atol=3e-8)
    np.testing.assert_allclose(m.capacities@m.rhs(y)[4:],
        (m.capacities[m.sites]@y[:2]-m.capacities@y[4:])/m.tau_f,atol=1e-12)
    np.testing.assert_allclose(m.capacities@m.delta,0,atol=1e-13)
    assert m.jacobian(y)[5,0]==0 and m.jacobian(y)[5,1]==0  # Vacant site cannot secrete.


def test_vacant_site_equilibrium_includes_ligand_loss_without_production():
    m=model();N=np.array([2.,7.]);F=m.equilibrium_signal(N);G=F[m.sites]/(1+N*N)
    y=np.r_[N,G,F]
    np.testing.assert_allclose(m.rhs(y)[2:],0,atol=1e-12)
    np.testing.assert_allclose(m.rhs(y)[:2],m.reduced_rhs(N),atol=1e-12)
    # Uniform local reference is intentionally not a tissue equilibrium after ablation.
    assert np.max(abs(m.rhs(m.uniform())))>1


@pytest.mark.parametrize('clear',[False,True])
def test_removal_retains_geometry_and_accounts_for_ligand(clear):
    g=graph();y=np.array([[2.,7.,1.],[.8,.1,2.],[3.,8.,2.]])
    out=retain_space(g,y.ravel(),[20],config(),clear)
    np.testing.assert_array_equal(out['ids'],[10,30]);np.testing.assert_array_equal(out['cell_sites'],[0,2])
    np.testing.assert_array_equal(out['extracellular_ids'],[10,20,30])
    np.testing.assert_allclose(out['extracellular_volumes'],[.1,.2,.4])
    np.testing.assert_array_equal(out['initial'],[2,1,.8,2,3,0 if clear else 8,2])
    np.testing.assert_allclose(out['amount_change'],[-14,-.2,-1.6 if clear else 0],atol=1e-13)
    assert out['extracellular_conductance'][0,1]==2 and out['extracellular_conductance'][1,2]==1


def test_cleared_compartment_fills_without_numerical_floor():
    g=graph();y=np.array([[2.,7.,1.],[.8,.1,2.],[3.,8.,2.]]).ravel()
    out=retain_space(g,y,[20],config(),True);s=solve(out,'local',config(),3.,.1)
    assert s['paths']['Radau'][0,5]==0
    assert np.all(s['paths']['Radau'][1:]>0) and s['solver_log']<1e-5
    assert log_error(np.array([0.,1.]),np.array([0.,1.]))==0
    with pytest.raises(ValueError):log_error(np.array([0.,1.]),np.array([1e-12,1.]))


@pytest.mark.parametrize('n,m',[(3,4),(14,16),(18,16)])
def test_expression_distance_matches_independent_transport_linear_program(n,m):
    rng=np.random.default_rng(n+m);a=rng.normal(size=(n,2));b=rng.normal(size=(m,2))
    cost=cdist(a,b)/np.sqrt(2)
    A=np.vstack([np.kron(np.eye(n),np.ones((1,m))),np.kron(np.ones((1,n)),np.eye(m))])
    p=linprog(cost.ravel(),A_eq=A,b_eq=np.r_[np.full(n,1/n),np.full(m,1/m)],bounds=(0,None),method='highs')
    assert p.success
    np.testing.assert_allclose(profile_distance(a,b),p.fun,atol=1e-12)
    np.testing.assert_allclose(profile_distance(a,b),profile_distance(b,a),atol=1e-12)
    assert profile_distance(a,a[::-1])==0


def test_continuous_outcome_uses_sham_trajectory_and_surviving_cell_mapping():
    # The remaining cells follow their own sham histories exactly. Neither
    # normal early differentiation nor a changed population size is recovery.
    ids=[10,20,30];sham=np.array([[2,3,4,1,.5,.25,2,3,4],[8,2,1,.1,1,2,8,2,1]],float)
    kept=[0,2];y=np.concatenate([sham[:,kept],sham[:,np.array(kept)+3],sham[:,6:]],axis=1)
    g=dict(ids=[10,30],origin_ids=[10,30]);c=config()
    out=expression_response(y,np.array([0.,1.]),dict(residual=0,growth=-1),g,ids,sham,c)
    assert abs(out['distance_reduction'])<1e-14 and out['final_cell_rms']==0 and out['peak_cell_rms']==0
    assert out['null_distance']>0


def test_continuous_effect_requires_all_numeric_repeats_and_settling():
    c=config();good=dict(distance_reduction=.02,stationary=True)
    assert continuous_decision([good]*4,True,c)['classification']=='closer'
    assert continuous_decision([good,dict(good,distance_reduction=-.01)],True,c)['classification']=='small_or_uncertain'
    assert continuous_decision([dict(good,stationary=False)],True,c)['classification']=='unsettled'
    assert continuous_decision([good],False,c)['classification']=='numerically_excluded'


def test_cell_site_permutation_preserves_extracellular_dynamics():
    a=model((0,2));b=model((2,0));y=np.array([2.,7.,.8,.1,3.,8.,2.]);order=[1,0,3,2,4,5,6]
    np.testing.assert_allclose(b.rhs(y[order]),a.rhs(y)[order],atol=1e-12)


def test_duplicate_or_absent_cell_sites_rejected():
    with pytest.raises(ValueError):model((0,0))
    with pytest.raises(ValueError):model((0,3))
