import numpy as np
import pytest

from benchmarks.stage_response import entry_cue as E, entry_cue_maps as M
from benchmarks.stage_response.entry_cue_native_check import rhs


def test_equal_totals_opposite_maps_and_intermediate_changes():
    plus = {'00': 'N', '01': 'I', '10': 'G', '11': 'G'}
    minus = {'00': 'G', '01': 'G', '10': 'I', '11': 'N'}
    result = M.contrast(plus, minus, dict(reversed(plus.items())))
    assert result['plus'] == result['minus'] == {'N': 1, 'G': 2, 'I': 1}
    assert result['changed'] == 4
    assert result['transitions'] == {'G>N': 1, 'G>I': 1, 'I>G': 1, 'N>G': 1}
    assert result['plus_vs_zero'] == 0
    assert result['minus_vs_zero'] == 4


def test_labels_follow_ids_through_reordering(monkeypatch):
    lineage = {150+i: format(i, '05b') for i in range(32)}
    expected = np.tile(np.array([-1, 0, 1, 0]), 8)
    ids = list(reversed(lineage))
    row = dict(ids=ids, concentrations=[expected[::-1]])
    monkeypatch.setattr(E, 'profiles', lambda values, threshold: np.asarray(values[0]))
    assert M.cell_map(row, lineage, (.2, .8)) == {
        a: M.LABELS[p] for a, p in zip(lineage.values(), expected)}
    with pytest.raises(ValueError):
        M.cell_map(dict(row, ids=ids[:-1]), lineage, (.2, .8))


def test_native_equations_match_archived_reference():
    # Species and geometry vary by cell and arm to exercise all flux directions.
    v = np.array([.09, .08, .12])
    g = np.array([[0., .2, .8], [.2, 0., .4], [.8, .4, 0.]])
    q = np.array([.04, .025, .06])
    u = np.array([.11, .07, .06])
    cfg = dict(eta=.1, theta=.5, alpha=10., K=.9, tau_g=.1, tau_f=.1, length_squared=.453)
    p = np.array(list(cfg.values()))
    data = np.random.default_rng(12).uniform(.02, .1, size=(3, 3, 4))
    class ConstantGeometry:
        def sample(self, t):
            return v, g
    reference, _ = E.R.REF.equations(ConstantGeometry(), q, u, cfg)
    actual = rhs(data, v, g, q, u, p)
    for i in range(4):
        expected = reference(.25, np.r_[data[:, :, i].ravel(), np.zeros(3)])
        np.testing.assert_allclose(actual[:, :, i].ravel(), expected[:-3], rtol=1e-13, atol=1e-13)
