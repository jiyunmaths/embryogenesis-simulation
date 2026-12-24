"""Algebraic invariants for the endpoint decomposition and support partition."""
import numpy as np
import pytest
from embryo.contact_organization import COMPONENTS, decompose, normalized_factors


def states():
    w0 = np.array([[0, 2, 0, 1], [2, 0, 3, 0], [0, 3, 0, 1], [1, 0, 1, 0.]])
    w1 = np.array([[0, 1, 2, 0], [1, 0, 4, 1], [2, 4, 0, 1], [0, 1, 1, 0.]])
    return w0, np.array([.2, 4, 1, 8]), w1, np.array([1, 6, .3, 4])


def explicit_moran(w, x):
    z = np.log(x); z -= sum(z)/len(z)
    return len(x)*sum(w[i,j]*z[i]*z[j] for i in range(len(x)) for j in range(len(x)))/(sum(w.flat)*sum(z*z))


def test_hybrids_match_explicit_double_sums_and_partition_exactly():
    w0, x0, w1, x1 = states(); d = decompose(w0, x0, w1, x1)
    expected = [explicit_moran(w0,x0), explicit_moran(w1,x0), explicit_moran(w0,x1), explicit_moran(w1,x1)]
    np.testing.assert_allclose(list(d['hybrids'].values()), expected, atol=1e-15)
    assert max(abs(v) for v in d['residuals'].values()) < 1e-15
    assert d['support_counts'] == dict(shared_edges=3, gained_edges=2, lost_edges=1)


def test_equal_states_and_uniform_rescalings_do_not_create_an_effect():
    w0, x0, _, _ = states()
    for w1,x1 in [(w0,x0), (17*w0,x0), (w0,3*x0)]:
        d = decompose(w0,x0,w1,x1)
        assert max(abs(v) for v in d['components'].values()) < 1e-14


def test_one_changed_factor_has_zero_other_contribution():
    w0,x0,w1,x1 = states()
    assert abs(decompose(w0,x0,w1,x0)['components']['chemical_values']) < 1e-15
    assert abs(decompose(w0,x0,w0,x1)['components']['weights']) < 1e-15


def test_order_reversal_and_family_permutation_preserve_attribution():
    w0,x0,w1,x1 = states(); d=decompose(w0,x0,w1,x1)
    rev=decompose(w1,x1,w0,x0); perm=np.array([2,0,3,1])
    moved=decompose(w0[np.ix_(perm,perm)],x0[perm],w1[np.ix_(perm,perm)],x1[perm])
    for k in COMPONENTS:
        assert abs(moved['components'][k]-d['components'][k]) < 1e-14
    for k in ('weights','chemical_values','shared_edges'):
        assert abs(rev['components'][k]+d['components'][k]) < 1e-14
    assert abs(rev['components']['gained_edges']+d['components']['lost_edges']) < 1e-14


@pytest.mark.parametrize('w,x',[(np.zeros((3,3)),[1,2,3]), (np.ones((3,3))-np.eye(3),[1,1,1]),
    (np.eye(3),[1,2,3]), (np.array([[0,1],[0,0]]),[1,2]), (np.array([[0,-1],[-1,0]]),[1,2]),
    (np.array([[0,1],[1,0]]),[0,2]), (np.array([[0,np.nan],[np.nan,0]]),[1,2])])
def test_undefined_or_invalid_inputs_fail_explicitly(w,x):
    with pytest.raises(ValueError): normalized_factors(w,x)
