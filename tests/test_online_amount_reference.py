import importlib.util
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import solve_ivp

REPO=Path(__file__).resolve().parents[1]


def load(name,path):
    spec=importlib.util.spec_from_file_location(name,REPO/path)
    module=importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    return module


REF=load('amount_reference_test','archive/study-reviews/2026-10-29-amount-reference/run.py')
CONC=load('concentration_reference_test','archive/study-reviews/2026-10-28-online-regulation/review.py')


def example():
    arrays=dict(times_0=np.array([0.,.04,.1]),ids_0=np.array([7,9]),
        volumes_0=np.array([[1.,2.],[1.1,1.9],[.9,2.1]]),
        graphs_0=np.array([[[0.,.2],[.2,0.]],[[0.,0.],[0.,0.]],[[0.,.1],[.1,0.]]]))
    c=dict(alpha=10.,K=.9,tau_g=.1,tau_f=.1,theta=.5,eta=.1,length_squared=.453)
    return arrays,c,np.array([.1,.2]),np.array([.05,.1])


def test_amount_jacobian_and_concentration_chain_rule():
    arrays,c,q,u=example(); geo=REF.Geometry(arrays,0); rhs,jac=REF.equations(geo,q,u,c)
    oldgeo=CONC.NativeGeometry(arrays,0); oldrhs,oldjac=CONC.equations(oldgeo,q,u,c)
    concentration=np.array([2.,7.,.8,.1,3.,8.,1.,2.,3.])
    t=.025; v,g,dv=oldgeo.sample(t)
    scale=np.r_[REF.scales(v,c['eta']),[1.]*3]; derivative=np.r_[REF.scales(dv,c['eta']),[0.]*3]
    amount=scale*concentration; eps=1e-6
    finite=np.column_stack([(rhs(t,amount+eps*e)-rhs(t,amount-eps*e))/(2*eps) for e in np.eye(9)])
    np.testing.assert_allclose(jac(t,amount),finite,rtol=2e-8,atol=5e-8)
    np.testing.assert_allclose(rhs(t,amount),scale*oldrhs(t,concentration)+derivative*concentration,rtol=1e-13,atol=1e-12)
    np.testing.assert_allclose(jac(t,amount),(scale[:,None]*oldjac(t,concentration)+np.diag(derivative))/scale[None,:],rtol=1e-13,atol=1e-12)


def test_amount_rhs_is_continuous_at_volume_slope_change():
    arrays,c,q,u=example(); geo=REF.Geometry(arrays,0); rhs,_=REF.equations(geo,q,u,c)
    y=np.array([2.,7.,.8,.1,.3,.8,0.,0.,0.]); h=1e-12
    np.testing.assert_allclose(rhs(.04-h,y),rhs(.04+h,y),rtol=1e-8,atol=1e-8)
    np.testing.assert_array_equal(geo.sample(.04)[1],np.zeros((2,2)))
    with pytest.raises(ValueError): geo.sample(.11)


def test_transport_budget_and_division_preserve_amounts():
    arrays,c,q,u=example(); geo=REF.Geometry(arrays,0); y=np.array([2.,7.,.8,.1,.3,.8,0.,0.,0.])
    rhs,_=REF.equations(geo,q,u,c); rates=rhs(.02,y)
    np.testing.assert_allclose(rates[4:6].sum(),rates[6]-rates[7]-rates[8],rtol=1e-14,atol=1e-13)
    event=dict(ids_before=[7,9],ids_after=[9,20,21],parent=7,children=[20,21],volumes_after=[2.,.3,.7])
    T=REF.transfer(event); np.testing.assert_allclose(T.sum(0),1.)
    amounts=y[:6].reshape(3,2); new=amounts@T.T
    np.testing.assert_allclose(new.sum(1),amounts.sum(1),rtol=0,atol=1e-15)
    np.testing.assert_allclose(new/REF.scales(np.array(event['volumes_after']),c['eta']).reshape(3,-1),
        (amounts/REF.scales(np.array([1.,2.]),c['eta']).reshape(3,-1))@(T>0).T)


@pytest.mark.parametrize('method',['Radau','BDF'])
def test_epoch_amount_solve_matches_piecewise_concentration(method):
    arrays,c,q,u=example(); geo=REF.Geometry(arrays,0); rhs,jac=REF.equations(geo,q,u,c)
    initial=np.array([2.,7.,.8,.1,3.,8.]); state=np.r_[initial,0.,0.,0.]
    amount=np.r_[initial*REF.scales(geo.v[0],c['eta']),0.,0.,0.]
    sol=solve_ivp(rhs,(0.,.1),amount,method=method,jac=jac,rtol=1e-10,
        atol=np.r_[1e-12*REF.scales(geo.v.min(0),c['eta']),[1e-12]*3],max_step=.001,dense_output=True)
    assert sol.success
    for k in range(2):
        segment={key:(value[k:k+2] if key!='ids_0' else value) for key,value in arrays.items()}
        oldgeo=CONC.NativeGeometry(segment,0); oldrhs,oldjac=CONC.equations(oldgeo,q,u,c)
        old=solve_ivp(oldrhs,(oldgeo.t[0],oldgeo.t[-1]),state,method='Radau',jac=oldjac,rtol=1e-11,atol=1e-13,max_step=.001)
        assert old.success; state=old.y[:,-1]
        answer=sol.sol(oldgeo.t[-1]); scale=np.r_[REF.scales(oldgeo.v[-1],c['eta']),[1.]*3]
        np.testing.assert_allclose(answer/scale,state,rtol=5e-8,atol=1e-9)
