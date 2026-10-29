import importlib.util
from pathlib import Path
import numpy as np


def test_independent_concentration_jacobian_matches_finite_difference():
    path=Path(__file__).resolve().parents[1]/'archive/study-reviews/2026-10-28-online-regulation/review.py'
    spec=importlib.util.spec_from_file_location('online_audit_test',path)
    audit=importlib.util.module_from_spec(spec);spec.loader.exec_module(audit)
    arrays=dict(times_0=np.array([0.,1.]),ids_0=np.array([1,2]),
        volumes_0=np.array([[1.,2.],[1.2,1.8]]),
        graphs_0=np.array([[[0.,.1],[.1,0.]],[[0.,.2],[.2,0.]]]))
    geo=audit.NativeGeometry(arrays,0)
    c=dict(alpha=10.,K=.9,tau_g=.1,tau_f=.1,theta=.5,eta=.1,length_squared=.453)
    rhs,jac=audit.equations(geo,np.array([.1,.2]),np.array([.05,.1]),c)
    state=np.array([2.,7.,.8,.1,3.,8.,1.,2.,3.]);step=1e-6
    finite=np.column_stack([(rhs(.4,state+step*e)-rhs(.4,state-step*e))/(2*step) for e in np.eye(9)])
    np.testing.assert_allclose(jac(.4,state),finite,atol=5e-8,rtol=2e-8)
    # Independently check the dilution identity for extracellular amount.
    v,g,dv=geo.sample(.4);dF=rhs(.4,state)[4:6];F=state[4:6]
    amount_rate=(c['eta']*v*dF+c['eta']*dv*F).sum()
    budget=rhs(.4,state)[6:]
    np.testing.assert_allclose(amount_rate,budget[0]-budget[1]-budget[2],atol=1e-12)
