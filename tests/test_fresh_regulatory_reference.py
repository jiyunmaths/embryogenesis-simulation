"""Bounded numerical tests for the independent reference accuracy ladder."""
import importlib.util
from pathlib import Path
import numpy as np
import pytest
from scipy.integrate import solve_ivp

PATH=Path(__file__).resolve().parents[1]/'archive/study-reviews/2026-10-30-fresh-regulatory-reference/run.py'
spec=importlib.util.spec_from_file_location('fresh_reference_test',PATH)
R=importlib.util.module_from_spec(spec);spec.loader.exec_module(R)
C=dict(alpha=10.,K=.9,eta=.1,theta=.5,tau_g=.1,tau_f=.1,length_squared=.4531189267839659)


def geometry(single=False):
    t=np.array([0.]) if single else np.array([0.,.04,.1])
    v=np.array([[1.,2.],[1.1,1.9],[.9,2.1]])[:len(t)]
    g=np.array([[[0.,.2],[.2,0.]],[[0.,0.],[0.,0.]],[[0.,.1],[.1,0.]]])[:len(t)]
    return R.REF.Geometry(dict(times_0=t,ids_0=np.array([7,8]),volumes_0=v,graphs_0=g),0)


@pytest.mark.parametrize('t',[.0,.02,.04,.075,.1])
def test_analytic_jacobian_against_complex_step(t):
    geo=geometry();q=np.array([.1,.2]);u=.5*q
    state=np.r_[np.array([[2.,7.],[.8,.1],[3.,8.]])*np.stack((geo.v[0],geo.v[0],.1*geo.v[0]))].ravel()
    state=np.r_[state,0.,0.,0.];rhs,jac=R.REF.equations(geo,q,u,C)
    numerical=np.column_stack([np.imag(rhs(t,state.astype(complex)+1e-25j*np.eye(len(state))[k]))/1e-25 for k in range(len(state))])
    np.testing.assert_allclose(jac(t,state),numerical,rtol=2e-14,atol=2e-14)


@pytest.mark.parametrize('method',['Radau','BDF'])
def test_zero_duration_epoch_and_capacity_transfer(method):
    geo=geometry(True);q=np.array([.1,.2]);u=.5*q;state=np.arange(1.,10.)
    states,internal,counts=R.integrate(geo,state,q,u,C,method,1e-11,1e-13,.0046875)
    np.testing.assert_array_equal(states[0],state);np.testing.assert_array_equal(internal[0],state);assert counts==[0,0,0]
    T=np.array([[1.,0.],[0.,.4],[0.,.6]]);vnew=T@geo.v[0]
    after,qq,uu,errors=R.birth(state,T,geo.v[0],vnew,q,u,.1)
    np.testing.assert_allclose(after[:9].reshape(3,3).sum(1),state[:6].reshape(3,2).sum(1),rtol=1e-15)
    np.testing.assert_array_equal(after[-3:],state[-3:]);np.testing.assert_allclose(qq,T@q);np.testing.assert_allclose(uu,T@u)
    assert max(errors.values())<1e-14


@pytest.mark.parametrize('method',['Radau','BDF'])
@pytest.mark.parametrize('cap',[.01875,.0046875])
def test_interpolated_geometry_vs_knot_split_concentration_reference(method,cap):
    geo=geometry();q=np.array([.1,.2]);u=.5*q;y=np.array([[2.,7.],[.8,.1],[3.,8.]])
    amount=(y*np.stack((geo.v[0],geo.v[0],.1*geo.v[0]))).ravel();state=np.r_[amount,0.,0.,0.]
    states,internal,_=R.integrate(geo,state,q,u,C,method,1e-12,1e-14,cap)
    independent=np.r_[y.ravel(),0.,0.,0.]
    # Separately expressed concentration ODE with explicit dilution; restart at each kink.
    for i in range(2):
        lo,hi=geo.t[i:i+2];dv=(geo.v[i+1]-geo.v[i])/(hi-lo)
        def rhs(t,z):
            w=(t-lo)/(hi-lo);v=(1-w)*geo.v[i]+w*geo.v[i+1];g=(1-w)*geo.g[i]+w*geo.g[i+1]
            N,G,F=z[:6].reshape(3,2);E=.1*v
            P=q*N/.1;B=.5*E*F/.1;U=u*F/.1
            dN=10/(1+(F*G/.9**2)**2)-N-dv/v*N
            dG=(F/(1+N*N)-G)/.1-dv/v*G
            dF=(P-B-U-C['length_squared']*(np.diag(g.sum(1))-g)@F/.1)/E-dv/v*F
            return np.r_[dN,dG,dF,P.sum(),B.sum(),U.sum()]
        sol=solve_ivp(rhs,(lo,hi),independent,method='DOP853',rtol=1e-12,atol=1e-14,max_step=.001)
        assert sol.success;independent=sol.y[:,-1]
        expected=states[i+1,:6]/R.REF.scales(geo.v[i+1],.1)
        np.testing.assert_allclose(expected,independent[:6],rtol=2e-9,atol=1e-10)
    np.testing.assert_allclose(states[-1,-3:],independent[-3:],rtol=2e-9,atol=1e-10)
    for values in (states,internal):
        residual=values[:,4:6].sum(1)-amount[4:].sum()-values[:,-3]+values[:,-2]+values[:,-1]
        assert abs(residual).max()<1e-10


def test_comparison_includes_interior_native_knots(tmp_path):
    a=dict(times_0=np.array([0.,.1,.2]),ids_0=np.array([3]),amount_states_0=np.ones((3,6)))
    b={k:v.copy() for k,v in a.items()};b['amount_states_0'][1,1]=np.exp(2e-5)
    np.savez(tmp_path/'a.npz',**a);np.savez(tmp_path/'b.npz',**b)
    result=R.compare(tmp_path/'a.npz',tmp_path/'b.npz')
    assert abs(result['max_log']-2e-5)<1e-15
    assert result['time']==.1 and result['species']=='G' and result['cell_id']==3
