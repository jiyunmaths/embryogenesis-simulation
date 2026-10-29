import numpy as np
import pytest

from embryo.kinetics import Kinetics
from embryo.frozen_assays import Context, fold_between, integrate
from embryo.fresh_clamped_neighbors import local_system
from embryo.fresh_crossed_context import equilibria as old_equilibria


def test_zero_parameters_reproduce_original_context_and_roots():
    state=np.array([[.03,1.2,.4],[.3,1.1,.8]])
    delta=np.array([[-2.,1.,1.],[1.,-1.,0.],[1.,0.,-1.]])
    ctx=Context(2.,.02*1.6,.55*1.9)
    f,j=local_system(state,delta,0,2.,.02,.55)
    y=np.array([.2,.4])
    assert np.allclose(ctx.rhs(y,Kinetics(),1),f(0,y),rtol=1e-14,atol=1e-14)
    assert np.allclose(ctx.jacobian(y,Kinetics(),1),j(0,y))
    new=ctx.equilibria(Kinetics(),1)
    old=old_equilibria(state,delta,0,2.,.02,.55)['roots']
    assert np.allclose([r['state'] for r in new],[r['state'] for r in old])


@pytest.mark.parametrize('rho,kappa',[(0,0),(.001,0),(.01,.1)])
def test_jacobian_and_elimination_match_original_rational_system(rho,kappa):
    ctx=Context(1.64,.0287,.844); kinetics=Kinetics(rho,kappa)
    y=np.array([.3,.4]); eps=1e-6
    fd=np.column_stack([(ctx.rhs(y+eps*e,kinetics,.3)-ctx.rhs(y-eps*e,kinetics,.3))/(2*eps) for e in np.eye(2)])
    assert np.allclose(ctx.jacobian(y,kinetics,.3),fd,rtol=1e-8,atol=1e-9)
    for s in [0,1e-8,.01,1]:
        for r in ctx.equilibria(kinetics,s):
            assert max(abs(ctx.rhs(r['state'],kinetics,s)))<1e-9


def test_positive_basal_production_has_finite_fold_and_single_isolated_state():
    ctx=Context(1.64,.0287,.844); kin=Kinetics(rho=.001)
    assert len(ctx.equilibria(kin,.001))==1
    assert len(ctx.equilibria(kin,1))==3
    fold=fold_between(ctx,kin,.001,1)
    assert fold['root_counts_below_above']==[1,3]
    assert min(abs(np.array(fold['eigenvalues_real'])))<1e-8
    assert np.allclose(ctx.equilibria(kin,0)[0]['state'],[1.001,1.001**2])
    assert len(ctx.equilibria(Kinetics(),1e-8))==3


def test_network_transport_preserves_species_amounts():
    volumes=np.array([1.,2.,3.]); conductance=np.array([[0,1,2],[1,0,3],[2,3,0.]])
    delta=(conductance-np.diag(conductance.sum(axis=1)))/volumes[:,None]
    state=np.array([[.1,.6,1.4],[.2,.4,1.8]])
    kin=Kinetics(.01,.1)
    transport=kin.network_rhs(state,delta)-kin.reaction(state)
    assert np.allclose(transport@volumes,0,atol=1e-14)


def test_wait_and_ramp_have_distinct_paths_and_correct_clock():
    ctx=Context(1.64,.0287,.844); kin=Kinetics()
    initial=ctx.equilibria(kin,1)[0]['state']
    hold=dict(duration=10.,scale_start=1.,scale_end=1.,samples=21)
    post=dict(duration=20.,scale_start=.01,scale_end=.01,samples=21)
    t,y=integrate(ctx,kin,initial,[hold,post],'Radau')
    assert t[0]==0 and t[-1]==30 and np.all(np.diff(t)>0)
    assert np.allclose(y[20],initial,rtol=1e-8)
    _,ramp=integrate(ctx,kin,initial,[dict(hold,scale_end=.01),post],'DOP853')
    assert np.max(abs(np.log(y/ramp)))>.01


def test_invalid_coefficients_rejected():
    with pytest.raises(ValueError): Kinetics(rho=-.1)
    with pytest.raises(ValueError): Kinetics(kappa=float('nan'))
