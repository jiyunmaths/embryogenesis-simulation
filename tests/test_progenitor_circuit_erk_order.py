import numpy as np

from benchmarks.stage_response.progenitor_circuit_erk_order import pair_counts, summary


def test_cross_class_order_and_negative_controls():
    erk = np.array([.1, .2, .2, .3, .99])
    end = np.array([0, 0, 1, 1, 2])
    row = pair_counts(erk, end)
    assert row == dict(wins=3, ties=1, pairs=4, score=.875)
    assert pair_counts(-erk, end)['score'] == 1 - row['score']
    assert pair_counts(np.ones(5), end)['score'] == .5


def test_subsets_cover_all_pairs_and_undefined_units_have_no_score():
    erk = np.array([.4, .3, .6, .2])
    end = np.array([0, 0, 1, 1])
    start = np.array([0, 2, 1, 2])
    old = pair_counts(erk, end, start, 'already')
    new = pair_counts(erk, end, start, 'new')
    assert old['pairs'] == 1 and new['pairs'] == 3
    assert old['wins'] + new['wins'] == pair_counts(erk, end)['wins']
    assert pair_counts(erk, end, start, 'both_coexpressing')['pairs'] == 1
    missing = pair_counts(erk, np.zeros(4))
    assert missing['score'] is None
    assert summary([old, new, missing])['mean'] == (old['score'] + new['score']) / 2
