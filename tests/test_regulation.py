import numpy as np
import pytest
from scipy.optimize._numdiff import approx_derivative

from embryo.regulation import RegulatoryNetwork,reception
from embryo.regulatory_assays import change_population,solve,allocation_outcome


def model(signal=None):
    return RegulatoryNetwork(np.array([[.4,.6,0],[.2,.3,.5],[0,.7,.3]]),signal=signal)


@pytest.mark.parametrize('signal',[None,np.array([2.,4.,8.])])
def test_analytic_jacobian_matches_numerical_derivative(signal):
    m=model(signal);y=np.array([2.,7.,1.,.8,.1,2.,2.,7.,1.])
    numeric=approx_derivative(m.rhs,y,method='3-point')
    np.testing.assert_allclose(m.jacobian(y),numeric,atol=2e-8,rtol=2e-7)


def test_fast_variable_limit_exactly_recovers_reduced_published_form():
    m=model();N=np.array([.3,4.,8.]);S=m.w@N;G=S/(1+N*N)
    full=m.rhs(np.r_[N,G,N])
    np.testing.assert_allclose(full[:3],m.reduced_rhs(N),atol=2e-14)
    np.testing.assert_allclose(full[3:],0,atol=2e-14)


def test_reception_is_exposure_average_not_a_diffusion_laplacian():
    g=np.array([[0.,2,0],[2,0,1],[0,1,0]])
    w=reception(g,'contact',1.)
    np.testing.assert_allclose(w@np.ones(3),1)
    assert np.all(np.diag(w)>0) and np.all(w>=0)
    np.testing.assert_allclose(w[0],[1/3,2/3,0])
    np.testing.assert_allclose(reception(g,'global',1),1/3)
    np.testing.assert_array_equal(reception(g,'self',1),np.eye(3))
    with pytest.raises(ValueError):reception(g,'contact',0)


def test_uniform_equilibrium_and_progenitor_preparation():
    m=model();u=m.uniform()
    np.testing.assert_allclose(m.rhs(u),0,atol=1e-12)
    y=np.r_[np.full(3,3.),np.full(3,.3),np.full(3,3.)]
    assert np.all(m.progenitors(y)) and np.all(m.classify(y)==0)


def test_gene_profiles_define_labels_without_locking_dynamics():
    m=model();y=np.array([9.,.1,3.,.05,4.,.3,9.,.1,3.])
    np.testing.assert_array_equal(m.classify(y),[1,-1,0])
    before=m.rhs(y).copy()
    for band in [[.15,.85],[.2,.8],[.25,.75]]:m.classify(y,band)
    np.testing.assert_array_equal(m.rhs(y),before)
    assert np.all(abs(before[:3])>0)  # No clipping/freezing of classified cells.


def test_three_variable_permutation_invariance():
    m=model();y=np.array([[2.,7.,1.],[.8,.1,2.],[2.,7.,1.]])
    order=[2,0,1];p=RegulatoryNetwork(m.w[np.ix_(order,order)])
    np.testing.assert_allclose(p.rhs(y[:,order].ravel()).reshape(3,3),m.rhs(y.ravel()).reshape(3,3)[:,order])


def graph():
    g=np.array([[0.,2,0],[2,0,1],[0,1,0]]);v=np.array([1.,2.,3.])
    return dict(delta=(g-np.diag(g.sum(1)))/v[:,None],volumes=v,ids=[10,20,30])


def test_graph_surgery_preserves_all_regulatory_variables_and_amount_accounts():
    g=graph();y=np.array([[2.,7.,1.],[.8,.1,2.],[3.,8.,2.]])
    added=change_population(g,y.ravel(),[10,30],'add')
    np.testing.assert_array_equal(added['initial'].reshape(3,5),y[:,[0,1,2,0,2]])
    np.testing.assert_allclose(added['amount_change'],y[:,[0,2]]@g['volumes'][[0,2]],atol=1e-14)
    deleted=change_population(g,y.ravel(),[20],'remove')
    np.testing.assert_array_equal(deleted['initial'].reshape(3,2),y[:,[0,2]])
    np.testing.assert_allclose(deleted['amount_change'],-2*y[:,1],atol=1e-14)
    np.testing.assert_array_equal(deleted['delta'],0)


def test_dual_solver_preserves_uniform_equilibrium():
    g=graph();c=dict(alpha=10.,K=.9,tau_g=.1,tau_f=.1,self_weight=1.,rtol=1e-10,atol=1e-12)
    m=RegulatoryNetwork(reception(np.ones((3,3))-np.eye(3),'global',1))
    g=change_population(g,m.uniform())
    s=solve(g,'global',c,2.,.5)
    assert s['solver_log']<1e-10
    for path in s['paths'].values():np.testing.assert_allclose(path,np.tile(m.uniform(),(5,1)),atol=1e-10)


def test_early_counterfactual_does_not_count_normal_differentiation_as_compensation():
    # Two N-high cells are removed; remaining progenitors choose N/G profiles
    # exactly as in the sham. The composition is still displaced.
    ids=np.arange(6);g=dict(ids=ids,volumes=np.ones(6),delta=np.zeros((6,6)))
    early=np.array([[9.,9.,3.,3.,.1,.1],[.05,.05,.3,.3,4.,4.],[9.,9.,3.,3.,.1,.1]]).ravel()
    sham=np.array([[9.,9.,9.,.1,.1,.1],[.05,.05,.05,4.,4.,4.],[9.,9.,9.,.1,.1,.1]]).ravel()
    changed=change_population(g,early,[0,1],'remove');m=RegulatoryNetwork(np.eye(4))
    final=sham.reshape(3,6)[:,2:].ravel()
    path=np.vstack([changed['initial'],final,final,final])
    config=dict(alpha=10.,K=.9,tau_g=.1,tau_f=.1,late_window=2.,limits=dict(residual=1e-6,growth=-1e-8))
    o=allocation_outcome(path,np.arange(4.),dict(residual=0.,growth=-1.),m,changed,ids,sham,early,config,[.2,.8])
    assert o['immediate_fraction']==0 and o['final_fraction']==.25
    assert o['sham_fraction']==.5 and o['null_fraction']==.25
    assert o['classification']=='unchanged' and o['original_progenitors_changed_vs_sham']==0
