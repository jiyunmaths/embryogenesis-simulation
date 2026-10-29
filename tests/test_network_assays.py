import numpy as np
import pytest
from embryo.contact_exchange import recover_geometry,reference_length,contact_law
from embryo.network_assays import uniform_probe,spectrum,trajectory_outcomes,same_outcomes,worker


def geometry():
    v=np.array([1.,2.,3.]);g=np.array([[0,1.,2.],[1.,0,3.],[2.,3.,0]])
    d=(g-np.diag(g.sum(1)))/v[:,None]
    c=np.array([[0.,0.,0.],[2.,0.,0.],[.3,2.,0.]])
    return recover_geometry(d,v,c)


def test_one_trace_match_retains_support_and_amount_conservation():
    g=geometry();ref=reference_length([g]);old=contact_law(g,'distance',ref);new=contact_law(g,'membrane',ref)
    assert new.delta.diagonal().sum()==pytest.approx(old.delta.diagonal().sum(),rel=1e-14)
    assert np.array_equal(new.conductance.toarray()>0,old.conductance.toarray()>0)
    assert not np.allclose(new.delta.toarray(),old.delta.toarray())
    for tr in [old,new]:
        np.testing.assert_allclose(tr.volumes@tr.delta.toarray(),0,atol=1e-14)
        np.testing.assert_allclose(tr.delta@np.ones(3),0,atol=1e-14)


def test_fixed_permeability_has_distinct_geometric_scaling():
    g=geometry();ref=reference_length([g]);factor=3.
    # Under physical size change, area->s²A, distance->s*l, volume->s³V.
    old=contact_law(g,'distance',ref).delta.toarray()
    large=recover_geometry(old/factor**2,g['volumes']*factor**3,g['centers']*factor)
    np.testing.assert_allclose(contact_law(large,'distance',ref).delta.toarray(),old/factor**2)
    np.testing.assert_allclose(contact_law(large,'membrane',ref).delta.toarray(),contact_law(g,'membrane',ref).delta.toarray()/factor)


def test_equal_distances_make_laws_identical():
    g=geometry();g['centers']=np.array([[0,0,0],[2,0,0],[1,np.sqrt(3),0]])
    g=recover_geometry(contact_law(g,'distance',1).delta.toarray(),g['volumes'],g['centers'])
    ref=reference_length([g]);assert ref==pytest.approx(2)
    np.testing.assert_allclose(contact_law(g,'distance',ref).delta.toarray(),contact_law(g,'membrane',ref).delta.toarray(),atol=1e-14)


def test_invalid_graph_or_reference_cannot_leak_amount():
    g=geometry();d=contact_law(g,'distance',1).delta.toarray();d[0,0]-=.01
    with pytest.raises(ValueError):recover_geometry(d,g['volumes'],g['centers'])
    with pytest.raises(ValueError):contact_law(g,'membrane',0)
    with pytest.raises(ValueError):reference_length([])
    with pytest.raises(ValueError):recover_geometry(contact_law(g,'distance',1).delta.toarray(),g['volumes'],np.zeros((3,3)))


def test_probe_conserves_amounts_and_follows_ids():
    ids=np.array([17,15,21]);v=np.array([.5,2.,1.]);u=uniform_probe(ids,v,.001)
    np.testing.assert_allclose(u@v,[v.sum()]*2,atol=1e-14)
    order=[2,0,1]
    np.testing.assert_allclose(uniform_probe(ids[order],v[order],.001),u[:,order],atol=1e-14)
    assert np.ptp(u)>0 and np.all(u>0)


def test_dispersion_matches_full_operator_with_unequal_masses():
    g=geometry();config=dict(beta=2.,da=.02,db=.55)
    for law in ['distance','membrane']:
        s=spectrum(contact_law(g,law,reference_length([g])),config)
        assert s['dispersion_error']<1e-12
        assert sum(s['eigenvalues'])==pytest.approx(s['trace'])


def test_short_transient_is_not_sustained_formation():
    times=np.arange(41.);c=np.zeros(41);c[5:10]=.3;c[30:]=.3
    state=np.column_stack([np.exp(c),np.exp(-c),np.ones((41,2))])
    config=dict(duration=40.,sustained_window=12.,sample_interval=1.,thresholds=[.1])
    a=trajectory_outcomes(times,state,config)
    assert not a['thresholds'][0]['sustained'] and not a['thresholds'][0]['late_persistent']
    c[20:]=.3;state[:,:2]=np.exp(np.column_stack([c,-c]));b=trajectory_outcomes(times,state,config)
    assert b['thresholds'][0]['first_sustained_onset']==20 and b['thresholds'][0]['late_persistent']
    assert not same_outcomes(a,b,1.)


def test_shared_network_integrator_preserves_uniform_steady_state(tmp_path):
    g=geometry();tr=contact_law(g,'distance',1)
    job=dict(key='uniform',source='test',history=1,branch='off',clock='fine',age=18,law='distance',start='inherited',
             volumes=g['volumes'].tolist(),delta=tr.delta.toarray().tolist(),initial=np.ones((2,3)).tolist())
    config=dict(beta=2.,da=.02,db=.55,duration=4.,sustained_window=2.,sample_interval=.5,thresholds=[.05,.1,.2],
                rtol=1e-11,atol=1e-13,limits=dict(solver_log=1e-5,solver_onset=.5))
    result=worker((str(tmp_path/'case'),job,config))
    assert result['numerically_passed']
    with np.load(tmp_path/'case/paths.npz') as a:
        np.testing.assert_allclose(a['Radau'],1,atol=1e-12)
        np.testing.assert_allclose(a['BDF'],1,atol=1e-12)
