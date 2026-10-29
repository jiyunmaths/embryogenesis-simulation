import numpy as np
import pytest

from embryo.continuation import trace, fixed_parameter
from embryo.frozen_network import Network, refine_event


def test_arclength_crosses_positive_fold_and_follows_unstable_branch():
    # x'= (x-2)^2 + p - 1: positive stable root x=1 at p=0;
    # fold x=2,p=1; unstable positive root x=3 at p=0.
    f=lambda z:np.array([(z[0]-2)**2+z[1]-1])
    j=lambda z:np.array([[2*(z[0]-2),1.]])
    result=trace(f,j,[1.,0.],[0.,1.2],step=.04)
    assert result['termination']=='parameter_boundary'
    assert result['points'][:,1].max()>.999
    assert np.allclose(result['points'][-1],[3.,0.],atol=1e-8)
    assert np.any(result['tangents'][:,-1]<0)
    assert max(abs(f(p)[0]) for p in result['points'])<1e-9


@pytest.mark.parametrize('parameter',['rho','coupling'])
def test_physical_and_scaled_full_network_jacobians(parameter):
    d=np.array([[-2.,2.],[1.,-1.]])
    model=Network(d,[1.,2.],parameter=parameter,rho=.003,kappa=.1)
    state=np.array([.07,1.2,.3,1.4]);p=.02
    eps=1e-6
    fd=np.column_stack([(model.rhs(state+eps*e,p)-model.rhs(state-eps*e,p))/(2*eps) for e in np.eye(4)])
    assert np.allclose(fd,model.jacobian(state,p),rtol=1e-7,atol=1e-8)
    z=model.pack(state,p)
    derivative=np.column_stack([(model.residual(z+eps*e)-model.residual(z-eps*e))/(2*eps) for e in np.eye(5)])
    assert np.allclose(derivative,model.derivative(z),rtol=1e-7,atol=1e-8)


@pytest.mark.parametrize('rho,kappa',[(0.,0.),(.001,0.),(.1,.1)])
def test_new_uniform_equilibrium_and_dispersion(rho,kappa):
    d=np.array([[-2.,2.],[1.,-1.]])
    model=Network(d,[1.,2.],parameter='rho',kappa=kappa)
    y=model.uniform(rho)
    assert abs(model.rhs(y,rho)).max()<1e-12
    assert np.allclose(y[2:],y[:2]**2)
    if rho>0 and kappa==0:assert np.allclose(y[:2],1+rho)
    reaction=model.jacobian(y,rho)[:2,:2]-.02*d
    a,b=y[0],y[2];h=1+kappa*a*a
    local=np.array([[2*a/(b*h*h)-1,-a*a/(b*b*h)],[4*a,-2]])
    expected=np.concatenate([np.linalg.eigvals(local+mu*np.diag([.02,.55])) for mu in np.linalg.eigvals(d)])
    assert np.allclose(np.sort_complex(expected),np.sort_complex(np.linalg.eigvals(model.jacobian(y,rho))))


def test_corrector_failure_is_reported_not_called_branch_loss():
    result=trace(lambda z:np.array([z[0]**2+z[1]]),lambda z:np.array([[2*z[0],1.]]),[1.,-1.],[-1,1],step=.1,max_points=3)
    assert result['termination']=='point_budget'


def test_fixed_parameter_correction_preserves_equations():
    f=lambda z:np.array([z[0]**2-z[1]])
    j=lambda z:np.array([[2*z[0],-1.]])
    assert np.allclose(fixed_parameter(f,j,[2.,4.],9.),[3.,9.])
