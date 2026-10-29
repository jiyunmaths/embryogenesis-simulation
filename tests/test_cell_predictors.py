import copy
import numpy as np
import pytest

from embryo.cell_predictors import (conservative_graph, projector_loading, features,
    surface_attributes, ridge_predict, analyze, outcome, sister_summary)


def fixture():
    v = np.array([1.,1.1,.9,1.2])
    g = np.array([[0,1,2,0],[1,0,1,1],[2,1,0,2],[0,1,2,0.]])
    d = (g-np.diag(g.sum(1)))/v[:,None]
    row = dict(volumes=v.tolist(),delta=d.tolist(),
               chemistry=[[1.001,.998,1.003,.999],[1.002,.999,1.,1.001]],
               centers=[[1,0,0],[0,1,0],[-1,0,0],[0,-1,0]],
               polarity=[[.1,.02,0],[.03,.1,0],[-.1,0,0],[0,-.1,0]])
    return row,dict(exposure_proxy=[.4,.5,.6,.7],free_area=[1.,2.,3.,4.])


def test_mass_graph_and_linear_prediction_permutation():
    r,s = fixture();x,checks=features(r,s)
    assert checks['modal_error']<1e-11
    order=np.array([2,0,3,1]); z=copy.deepcopy(r)
    for k in ['volumes','centers','polarity']:z[k]=np.array(r[k])[order].tolist()
    z['chemistry']=np.array(r['chemistry'])[:,order].tolist()
    z['delta']=np.array(r['delta'])[np.ix_(order,order)].tolist()
    y,_=features(z,{k:np.array(v)[order] for k,v in s.items()})
    for k in x:np.testing.assert_allclose(np.array(x[k])[order],y[k],rtol=1e-10,atol=1e-12)
    with pytest.raises(ValueError):conservative_graph(np.array(r['delta']).T,r['volumes'])


def test_degenerate_projector_is_basis_and_sign_invariant():
    q,_=np.linalg.qr(np.random.default_rng(2).normal(size=(7,7)))
    choice=np.array([False,True,True,True,False,False,False])
    u,_=np.linalg.qr(np.random.default_rng(4).normal(size=(3,3)))
    new=q.copy();new[:,choice]=q[:,choice]@u
    np.testing.assert_allclose(projector_loading(q,choice),projector_loading(new,choice),atol=1e-14)
    np.testing.assert_allclose(projector_loading(q,choice),projector_loading(-q,choice),atol=1e-14)


def test_surface_isolated_cell_and_volume():
    grid=np.indices((9,9,9))-4
    f=1/(1+np.exp((np.sqrt((grid*grid).sum(0))-2)*3))
    s=surface_attributes(f[None],.1)
    assert s['exposure_proxy']==[1.]
    assert s['free_area'][0]>0
    assert s['volume'][0]==pytest.approx(np.sum(f*f*(3-2*f))*.001)
    assert s['formulation_error']<1e-14


def test_scaling_uses_training_only_and_ridge_matches_augmented_lstsq():
    x=np.array([[-1.,2.,0.],[1.,-2.,0.],[-2.,1.,0.],[2.,-1.,0.]])
    y=np.array([-1.,1.,-2.,2.]);t=np.array([[100.,2.,5.]])
    p,fit=ridge_predict(x,y,t)
    scale=np.sqrt((x[:,:2]**2).mean(0));a=x[:,:2]/scale
    w=np.linalg.lstsq(np.vstack([a,np.sqrt(.1*len(y))*np.eye(2)]),np.r_[y,0.,0.],rcond=None)[0]
    np.testing.assert_allclose(p,(t[:,:2]/scale)@w)
    assert fit['retained']==[True,True,False]
    _,new=ridge_predict(x,y,t*100)
    assert fit==new


def test_outcome_centering_and_window_validation():
    rows=[dict(time=t,chemistry=[np.exp([t,t+1]).tolist(),[1,1]]) for t in [1,2,3]]
    np.testing.assert_allclose(outcome(rows,[1,3]),[-.5,.5])
    with pytest.raises(ValueError):outcome(rows,[0,3])


def test_held_out_outcomes_do_not_change_own_predictions():
    from embryo.cell_predictors import ATTRIBUTES
    records=[]
    for h in [1,2,3]:
        f={k:np.array([-1.,0.,1.,2.])+h for k in (*ATTRIBUTES,'initial_log_a','initial_log_b','linear_forecast')}
        records.append(dict(history=h,clock='fine',branch='off',ids=list(range(4)),features=f,
                            outcomes={'formation':[-1.,-2.,1.,2.]}))
    config=dict(clocks=['fine'],windows={'formation':[1,2]},histories=[1,2,3],ridge_penalty=.1,deadbands=[.1])
    a=analyze(records,config)
    records[2]['outcomes']['formation']=[20.,-10.,-5.,-5.]
    b=analyze(records,config)
    for x,y in zip(a['predictions'],b['predictions']):
        if x['history']==3:assert x==y


def test_sister_descriptor_does_not_encode_parent_number():
    r=dict(parents=np.repeat(np.arange(8),2).tolist())
    y=np.tile([-1.,1.],8)
    a=sister_summary(r,y)
    r['parents']=(np.repeat(np.arange(8),2)*17+5).tolist()
    assert sister_summary(r,y)==a
    assert a['sister_to_nonsister_ratio']>1
