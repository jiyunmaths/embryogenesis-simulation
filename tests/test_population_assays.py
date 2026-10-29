import numpy as np
import pytest

from embryo.population_assays import (
    intervene, conductance, labels, choose_pairs, solve_pair, composition,
)


def example():
    g = np.array([[0., 2., 0.], [2., 0., 3.], [0., 3., 0.]])
    v = np.array([1., 2., 4.])
    d = (g-np.diag(g.sum(1)))/v[:, None]
    y = np.array([[1., 2., 3.], [4., 5., 6.]])
    return d, v, y, np.array([10, 20, 30])


def test_removal_rebuilds_diagonal_without_ghost_sink():
    d,v,y,ids = example()
    result = intervene(d,v,y,ids,[20],'remove')
    np.testing.assert_array_equal(result['delta'], np.zeros((2,2)))
    assert result['components'] == 2
    np.testing.assert_allclose(result['amount_change'], -2*y[:,1])
    assert result['amount_error'] < 1e-14
    # Merely deleting rows and columns would leave a spurious chemical sink.
    assert np.all(d[np.ix_([0,2],[0,2])].sum(1) < 0)


def test_addition_has_explicit_reciprocal_links_and_accounts_external_amount():
    d,v,y,ids = example()
    result = intervene(d,v,y,ids,[10,20],'add')
    g = conductance(d,v); new_g = conductance(result['delta'],result['volumes'])
    np.testing.assert_allclose(new_g[:3,:3],g)
    np.testing.assert_allclose(new_g[3:,:3],g[[0,1],:])
    np.testing.assert_array_equal(new_g[3:,3:],0)
    np.testing.assert_allclose(new_g,new_g.T)
    np.testing.assert_allclose(result['volumes']@result['delta'],0,atol=1e-14)
    np.testing.assert_allclose(result['delta']@np.ones(5),0,atol=1e-14)
    np.testing.assert_allclose(result['amount_change'],y[:,:2]@v[:2])
    np.testing.assert_array_equal(result['origin_ids'],[10,20,30,10,20])
    assert len(set(result['ids'])) == 5
    np.testing.assert_array_equal(result['added'],[False,False,False,True,True])


def test_interventions_do_not_mutate_sources_and_sham_is_exact():
    d,v,y,ids = example()
    saved = [a.copy() for a in (d,v,y,ids)]
    for operation,selected in [('sham',[]),('remove',[10]),('add',[30])]:
        result = intervene(d,v,y,ids,selected,operation)
        if operation == 'sham':
            np.testing.assert_allclose(result['delta'],d,atol=0)
            np.testing.assert_array_equal(result['initial'],y.ravel())
    for a,b in zip((d,v,y,ids),saved):
        np.testing.assert_array_equal(a,b)


def test_invalid_graph_or_donors_are_rejected():
    d,v,y,ids = example()
    with pytest.raises(ValueError):
        intervene(d,v,y,ids,[20,20],'add')
    with pytest.raises(ValueError):
        intervene(d,v,y,ids,ids,'remove')
    with pytest.raises(ValueError):
        intervene(d,v,y,ids,[11],'remove')
    d[0,0] -= .1
    with pytest.raises(ValueError):
        intervene(d,v,y,ids)


def test_fixed_threshold_cannot_invent_recovery_by_recentering():
    a = np.exp([-2.,-1.,1.,2.])
    center = np.mean(np.log(a))
    remaining = a[:2]
    np.testing.assert_array_equal(labels(remaining,center,.1),[-1,-1])
    # Recentring would falsely assign a high label with no chemical evolution.
    np.testing.assert_array_equal(labels(remaining,np.log(remaining).mean(),.1),[-1,1])


def test_pair_selection_is_reproducible_unique_and_not_row_order_dependent():
    ids = np.arange(10,18); roles = np.array([-1,1]*4)
    a = choose_pairs(ids,roles,4,91)
    b = choose_pairs(ids[::-1],roles[::-1],4,91)
    assert a == b and len(a) == 12
    lookup = dict(zip(ids,roles))
    for kind in ['high','low','mixed']:
        pairs = [tuple(x['selected']) for x in a if x['pair_class'] == kind]
        assert len(set(pairs)) == 4
        for i,j in pairs:
            expected = 2 if kind=='high' else -2 if kind=='low' else 0
            assert lookup[i]+lookup[j] == expected


def outcome(initial,final,reference,added=None):
    n = len(initial)
    times = np.arange(4.)
    path = np.ones((4,2*n))
    path[0,:n] = np.exp(initial)
    path[1:,:n] = np.exp(final)
    baseline = np.r_[np.exp(reference), np.ones(len(reference))]
    graph = dict(volumes=np.ones(n),added=np.zeros(n,bool) if added is None else np.array(added,bool))
    config = dict(late_window=2.,limits=dict(residual=1e-6,growth=-1e-8,contrast=.1))
    endpoint = dict(residual=0.,growth=-1.,log_contrast=1.)
    return composition(times,path,endpoint,graph,baseline,0.,.1,config)


def test_recovery_requires_closer_composition_and_reports_individual_switches():
    r = outcome([-1,-1,-1,1],[-1,-1,1,1],[-1,-1,-1,1,1,1])
    assert r['classification'] == 'restored'
    assert r['recovery_fraction'] == 1.
    assert r['low_to_high_original'] == 1
    assert r['high_to_low_original'] == 0
    r = outcome([-1,-1,-1,1],[-1,-1,-1,1],[-1,-1,-1,1,1,1])
    assert r['classification'] == 'unchanged' and r['recovery_fraction'] == 0


def test_balanced_controls_are_not_recovery_and_ambiguous_states_are_unresolved():
    r = outcome([-1,-1,1,1],[-1,-1,1,1],[-1,-1,-1,1,1,1])
    assert r['classification'] == 'preserved' and r['recovery_fraction'] is None
    r = outcome([-1,-1,-1,1],[-1,-1,0,1],[-1,-1,-1,1,1,1])
    assert r['classification'] == 'unresolved' and r['final_unresolved'] == 1


def test_addition_recovery_distinguishes_added_cells_from_recipients():
    r = outcome([-1,-1,-1,1,1,1,1,1],[-1,-1,-1,1,1,1,-1,1],
                [-1,-1,-1,1,1,1],added=[False]*6+[True]*2)
    assert r['classification'] == 'restored'
    assert r['high_to_low_original'] == 0 and r['high_to_low_added'] == 1


def test_two_solvers_preserve_positive_basal_uniform_equilibrium():
    d,v,_,ids = example()
    a = 1.01
    graph = intervene(d,v,np.array([[a]*3,[a*a]*3]),ids)
    config = dict(beta=2.,da=.02,db=.55,kappa=0.,interval=.5,rtol=1e-10,atol=1e-12)
    times,paths,end,check = solve_pair(graph,config,.01,4.)
    assert check['solver_log'] < 1e-12
    for path in paths.values():
        np.testing.assert_allclose(path,np.broadcast_to(graph['initial'],path.shape),atol=1e-12)
