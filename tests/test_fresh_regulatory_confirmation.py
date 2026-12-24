"""Output isolation and the new tolerance against an independent concentration ODE."""
import importlib.util
from pathlib import Path
import warnings
import numpy as np
import pytest
from scipy.integrate import solve_ivp
from scipy.integrate._ivp.common import validate_tol

PATH=Path(__file__).resolve().parents[1]/'archive/study-reviews/2026-10-30-fresh-regulatory-confirmation/run.py'
spec=importlib.util.spec_from_file_location('confirmation_test',PATH)
C=importlib.util.module_from_spec(spec);spec.loader.exec_module(C)


def test_output_isolation_restores_directory_on_exception(tmp_path):
    before=C.R.DEST
    with pytest.raises(RuntimeError):
        with C.output_directory(tmp_path/'new'):
            assert C.R.DEST==tmp_path/'new'
            raise RuntimeError('test')
    assert C.R.DEST==before
    for forbidden in (C.PRIOR,C.R.SOURCE):
        with pytest.raises(ValueError):
            with C.output_directory(forbidden):pass


def test_exact_bounded_job_set_and_no_scipy_tolerance_clamping():
    jobs=C.planned_jobs();assert len(jobs)==4
    assert {(j['method'],j['max_step']) for j in jobs}=={(m,h) for m in ('Radau','BDF') for h in (.01875,.0046875)}
    assert all(j['source']=='h1201_control_refined' and j['rtol']==1e-13 and j['atol']==1e-15 for j in jobs)
    with warnings.catch_warnings(record=True) as caught:
        rtol,atol=validate_tol(1e-13,np.full(9,1e-17),9)
    assert rtol==1e-13 and not caught


@pytest.mark.parametrize('method',['Radau','BDF'])
@pytest.mark.parametrize('cap',[.01875,.0046875])
def test_confirmation_tolerance_vs_separately_expressed_dilution(method,cap):
    t=np.array([0.,.04,.1]);v=np.array([[1.,2.],[1.1,1.9],[.9,2.1]])
    g=np.array([[[0.,.2],[.2,0.]],[[0.,0.],[0.,0.]],[[0.,.1],[.1,0.]]])
    geo=C.R.REF.Geometry(dict(times_0=t,ids_0=np.array([7,8]),volumes_0=v,graphs_0=g),0)
    chemistry=dict(alpha=10.,K=.9,eta=.1,theta=.5,tau_g=.1,tau_f=.1,length_squared=.4531189267839659)
    q=np.array([.1,.2]);u=.5*q;y=np.array([[2.,7.],[.8,.1],[3.,8.]])
    initial=(y*np.stack((v[0],v[0],.1*v[0]))).ravel();state=np.r_[initial,0.,0.,0.]
    actual,internal,_=C.R.integrate(geo,state,q,u,chemistry,method,1e-13,1e-15,cap)
    independent=np.r_[y.ravel(),0.,0.,0.]
    for i in range(2):
        lo,hi=t[i:i+2];dv=(v[i+1]-v[i])/(hi-lo)
        def rhs(time,z):
            w=(time-lo)/(hi-lo);volume=(1-w)*v[i]+w*v[i+1];graph=(1-w)*g[i]+w*g[i+1]
            N,G,F=z[:6].reshape(3,2);E=.1*volume
            P=q*N/.1;B=.5*E*F/.1;U=u*F/.1
            dN=10/(1+(F*G/.9**2)**2)-N-dv/volume*N
            dG=(F/(1+N*N)-G)/.1-dv/volume*G
            dF=(P-B-U-chemistry['length_squared']*(np.diag(graph.sum(1))-graph)@F/.1)/E-dv/volume*F
            return np.r_[dN,dG,dF,P.sum(),B.sum(),U.sum()]
        sol=solve_ivp(rhs,(lo,hi),independent,method='DOP853',rtol=1e-13,atol=1e-15,max_step=.001)
        assert sol.success;independent=sol.y[:,-1]
        expected=actual[i+1,:6]/C.R.REF.scales(v[i+1],.1)
        np.testing.assert_allclose(expected,independent[:6],rtol=2e-10,atol=1e-11)
    np.testing.assert_allclose(actual[-1,-3:],independent[-3:],rtol=2e-10,atol=1e-11)
    for values in (actual,internal):
        residual=values[:,4:6].sum(1)-initial[4:].sum()-values[:,-3]+values[:,-2]+values[:,-1]
        assert abs(residual).max()<1e-10
