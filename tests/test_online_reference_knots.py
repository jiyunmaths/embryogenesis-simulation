"""Accuracy checks for the independent native-interval reference adapter."""
import importlib.util
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.integrate import solve_ivp


PATH = Path(__file__).resolve().parents[1]/'archive/study-reviews/2026-10-29-online-reference/run.py'
SPEC = importlib.util.spec_from_file_location('native_knot_reference_test', PATH)
REF = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(REF)


def geometry():
    return SimpleNamespace(t=np.array([0.,.04,.1]), v=np.array([[1.,2.],[1.1,1.9],[.9,2.1]]),
                           g=np.array([[[0.,.2],[.2,0.]],[[0.,0.],[0.,0.]],[[0.,.1],[.1,0.]]]))


def test_one_sided_derivatives_and_convex_vanishing_contact():
    geo = geometry(); left = REF.IntervalGeometry(geo,0); right = REF.IntervalGeometry(geo,1)
    a,b = left.sample(.04),right.sample(.04)
    np.testing.assert_array_equal(a[0],b[0])
    np.testing.assert_array_equal(a[1],b[1])
    np.testing.assert_allclose(a[2],[2.5,-2.5])
    np.testing.assert_allclose(b[2],[-10/3,10/3])
    assert np.all(a[1] == 0)
    with pytest.raises(ValueError): left.sample(.0401)


@pytest.mark.parametrize('method',['Radau','BDF'])
def test_piecewise_dilution_conserves_exact_amount(method):
    geo = geometry(); y = np.array([2.,.3]); amount = y*geo.v[0]
    for i in range(2):
        interval = REF.IntervalGeometry(geo,i)
        def rhs(t,x):
            v,_,dv = interval.sample(t)
            return -dv/v*x
        sol = solve_ivp(rhs,(interval.lo,interval.hi),y,method=method,rtol=1e-10,atol=1e-12)
        assert sol.success
        y = sol.y[:,-1]
        np.testing.assert_allclose(y*geo.v[i+1],amount,rtol=2e-8,atol=1e-10)


@pytest.mark.parametrize('method',['Radau','BDF'])
def test_concentration_reference_matches_independent_amount_equations(method):
    geo=geometry(); c=dict(alpha=10.,K=.9,tau_g=.1,tau_f=.1,theta=.5,eta=.1,length_squared=.453)
    q=np.array([.1,.2]);u=.5*q
    initial=np.array([[2.,7.],[.8,.1],[3.,8.]])
    state=np.r_[initial.ravel(),0.,0.,0.]
    amounts=initial*np.stack((geo.v[0],geo.v[0],c['eta']*geo.v[0]))
    amount_state=np.r_[amounts.ravel(),0.,0.,0.]
    for i in range(2):
        interval=REF.IntervalGeometry(geo,i)
        state,_=REF.integrate_interval(interval,state,q,u,c,method,1e-10,1e-12)
        def rhs(t,y):
            v,g,_=interval.sample(t);E=c['eta']*v
            N,G,F=y[:6].reshape(3,2)/np.stack((v,v,E))
            secretion=q*N/c['tau_f'];bulk=c['theta']*E*F/c['tau_f'];uptake=u*F/c['tau_f']
            dN=v*(c['alpha']/(1+(F*G/c['K']**2)**2)-N)
            dG=v*(F/(1+N*N)-G)/c['tau_g']
            dF=secretion-bulk-uptake-c['length_squared']*((np.diag(g.sum(1))-g)@F)/c['tau_f']
            return np.r_[dN,dG,dF,secretion.sum(),bulk.sum(),uptake.sum()]
        sol=solve_ivp(rhs,(interval.lo,interval.hi),amount_state,method='DOP853',rtol=1e-12,atol=1e-14,max_step=.001)
        assert sol.success
        amount_state=sol.y[:,-1]
        expected=amount_state[:6].reshape(3,2)/np.stack((geo.v[i+1],geo.v[i+1],c['eta']*geo.v[i+1]))
        np.testing.assert_allclose(state[:6].reshape(3,2),expected,rtol=2e-8,atol=1e-10)
        np.testing.assert_allclose(state[-3:],amount_state[-3:],rtol=2e-8,atol=1e-10)
        Q=state[4:6]@(c['eta']*geo.v[i+1]);P,B,U=state[-3:]
        assert abs(Q-amounts[2].sum()-P+B+U)<1e-8
