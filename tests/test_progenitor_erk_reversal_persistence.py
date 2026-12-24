import numpy as np

from benchmarks.stage_response.progenitor_erk_reversal_persistence import aggregate, measures, shuffled_control


def test_cross_return_tie_and_missing_are_distinct():
    signs = np.array([[-1,-1,-1], [-1,1,-1], [-1,0,-1], [-1,-1,1],
                      [-1,np.nan,-1], [-1,np.nan,1], [1,-1,-1]])
    times, paths = measures(signs)
    assert times[-1]['at_time'] == [4,6]
    assert times[-1]['uninterrupted'] == [1,4]
    assert times[-1]['lower'] == [1,6] and times[-1]['upper'] == [2,6]
    assert paths == dict(always=1, returned=1, tie_then_reversed=1, ended_positive=1,
                         ended_tied=0, complete=4, incomplete=2)


def test_empty_and_equal_embryo_weight():
    times, _ = measures(np.empty((0,5)))
    assert times[-1]['at_time'] == [0,0]
    actual = aggregate([[0,0], [0,10], [1,1]])
    assert actual['embryos'] == 2 and actual['mean'] == .5 and actual['eligible'] == 11


def test_shuffle_moves_whole_followup_and_excludes_incomplete_cells():
    # Each complete G trace outranks N at one of the two follow-up images.
    # An independently shuffled frame or partial inclusion could fake persistence.
    g = np.array([[1,1,3], [1,3,1], [1,np.nan,1]])
    n = np.array([[2,2,2]])
    result = shuffled_control([(g,n)], iterations=20)
    assert result['observed'] == result['shuffled_mean'] == 0
    assert result['one_sided_p'] == 1
