import numpy as np
import pytest

from benchmarks.stage_response.zygote_partial_sham_ligand import DoseStudy, bracket
from benchmarks.stage_response.zygote_single_cell_pulse import perceived_ligand


def test_fraction_uses_each_daughters_own_sham_and_leaves_neighbors_sensing():
    f = np.array([[10., 12., 9.], [3., 14., 11.], [7., 8., 12.]])
    route = (np.array([0,2]), np.array([2,2]), np.array([0,0]), np.array([.25,.25]))
    np.testing.assert_array_equal(perceived_ligand(f,None,route),
                                  [[10.,12.,2.5],[3.,14.,11.],[7.,8.,1.75]])
    np.testing.assert_array_equal(f[:,-1],[9.,11.,12.])


def test_transient_daughter_exit_counts_as_loss_after_reentry():
    d = DoseStudy({})
    d.index, d.part, d.cell, d.arm = map(np.array, ([0,0],[1,2],[0,1],[0,0]))
    d.n_cut = d.g_cut = 1.
    d.minimum, d.first_loss = np.full((1,3),np.inf),np.full((1,3),np.inf)
    d.last, d.seen = np.full((1,3,2),np.nan),np.zeros((1,3),int)
    amounts = np.ones((3,2,1))
    amounts[0] = .4
    amounts[1] = 1.2
    for t,g in ((33.,1.2),(34.,1.),(35.,1.3)):
        amounts[1,0,0] = g
        d.observe(amounts,np.ones(2),t)
    assert d.minimum[0,1] == 0 and d.first_loss[0,1] == 34
    assert d.last[0,1,1] > d.g_cut and d.minimum[0,2] > 0


def test_nonmonotone_doses_cannot_be_bisected():
    values = {str(t):{'retained':ok} for t,ok in enumerate([False,True,False,True])}
    with pytest.raises(ValueError,match='nonmonotone'):
        bracket({'family':values})
