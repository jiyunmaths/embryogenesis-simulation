import numpy as np
import pytest

from embryo.compartment_replay import CompartmentReplay


def fixture():
    v0=np.array([2.,3.]);g0=np.array([[0.,1.],[1.,0.]])
    T1=np.array([[0,1],[.3,0],[.7,0]])
    T2=np.array([[0,1,0],[0,0,1],[.6,0,0],[.4,0,0]])
    def row(t,ids,v,g):
        return dict(time=t,ids=ids,volumes=v.tolist(),delta=((g-np.diag(g.sum(1)))/v[:,None]).tolist())
    def event(t,parent,before,after,children,T,v,f):
        return dict(time=t,parent=parent,ids_before=before,ids_after=after,children=children,
                    volumes_before=v.tolist(),volumes_after=(T@v).tolist(),actual_fraction=f)
    ids0=[10,20];ids1=[20,11,12];ids2=[11,12,21,22]
    g1=T1@g0@T1.T;g1[1,2]=g1[2,1]=.4
    g2=T2@g1@T2.T;g2[2,3]=g2[3,2]=.2
    rows=[row(0,ids0,v0,g0),row(.5,ids1,T1@v0,g1),row(1,ids2,T2@T1@v0,g2)]
    events=[event(.3,10,ids0,ids1,[11,12],T1,v0,.3),event(.7,20,ids1,ids2,[21,22],T2,T1@v0,.6)]
    return rows,events


def test_reconstruction_recovers_saved_graphs_and_volumes_with_lineage_ordering():
    rows,events=fixture();r=CompartmentReplay(rows,events,1)
    for row in rows:
        v,g,_=r.geometry(row['time'],row['ids'])
        np.testing.assert_allclose(v,row['volumes'],atol=1e-14)
        expected=np.asarray(row['volumes'])[:,None]*row['delta'];np.fill_diagonal(expected,0)
        np.testing.assert_allclose(g,expected,atol=1e-14)
    assert r.volume_adjustment<1e-14


def test_event_transfer_preserves_amount_and_birth_concentration():
    rows,events=fixture();r=CompartmentReplay(rows,events,1)
    c=dict(eta=.1,theta=.5,alpha=10,K=.9,tau_g=.1,tau_f=.1)
    for e in events:
        before=r.model(e['time'],e['ids_before'],c,.3)
        after=r.model(e['time'],e['ids_after'],c,.3)
        a=before.amounts(np.arange(1,3*before.n+1));b=r.split(a,e);T=r.event_transfer(e)
        np.testing.assert_allclose(b.reshape(3,-1).sum(1),a.reshape(3,-1).sum(1),atol=1e-14)
        np.testing.assert_allclose(after.secretion,T@before.secretion,atol=1e-14)
        np.testing.assert_allclose(after.uptake,T@before.uptake,atol=1e-14)
        np.testing.assert_allclose(r.leaf_concentrations(a,e['time'],e['ids_before'],c,.3),
                                   r.leaf_concentrations(b,e['time'],e['ids_after'],c,.3),atol=1e-14)


def test_division_only_rhs_is_exact_lift_of_frozen_parent_rhs():
    rows,events=fixture();r=CompartmentReplay(rows,events,1,frozen=True)
    c=dict(eta=.1,theta=.5,alpha=10,K=.9,tau_g=.1,tau_f=.1)
    m=r.model(0,r.initial_ids,c,.3);y=np.array([2.,5.,.7,.2,3.,4.]);a=m.amounts(y)
    expected=m.rhs(a)
    for e in events:
        a=r.split(a,e);expected=r.split(expected,e) if np.all(expected>=0) else np.concatenate([r.event_transfer(e)@x for x in expected.reshape(3,-1)])
        new=r.model(e['time'],e['ids_after'],c,.3)
        np.testing.assert_allclose(new.rhs(a),expected,atol=1e-12)


def test_unborn_sister_edges_do_not_become_self_exchange():
    rows,events=fixture();r=CompartmentReplay(rows,events,1)
    v,g,dv=r.geometry(.2,r.initial_ids)
    np.testing.assert_array_equal(np.diag(g),0)
    np.testing.assert_allclose(g,[[0,1],[1,0]],atol=1e-14)
    np.testing.assert_allclose(dv,0,atol=1e-14)


def test_downsampling_retains_event_volume_anchors():
    rows,events=fixture();r=CompartmentReplay(rows,events,1,stride=2)
    assert list(r.graph_times)==[0,1]
    for e in events:
        np.testing.assert_allclose(r.geometry(e['time'],e['ids_before'])[0],e['volumes_before'])
    with pytest.raises(ValueError):r.geometry(2,r.initial_ids)
    with pytest.raises(ValueError):r.maps([10,11,20])
    with pytest.raises(ValueError):CompartmentReplay(rows,events[:1],1)
