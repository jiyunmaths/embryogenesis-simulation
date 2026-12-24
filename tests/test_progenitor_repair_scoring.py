from fractions import Fraction

import numpy as np

from benchmarks.stage_response.progenitor_repair_scoring import measure, paired_removals, recovery, summarize


def cells(s):
    return np.array(list(s))


def test_crossing_and_distance_are_distinct():
    # Sham is 1/2 N, depletion leaves 1/4 N, and the final share is 2/3.
    r = recovery(cells('NGGG'), cells('NNG'), cells('NGC'))
    assert r['crossed'] and r['closed'] == Fraction(1, 3)
    assert r['end_gap'] == Fraction(1, 6)
    equal = recovery(cells('NGGG'), cells('NNNG'), cells('NGC'))
    assert equal['crossed'] and equal['closed'] == 0
    worse = recovery(cells('NGGG'), cells('NNNN'), cells('NGC'))
    assert worse['crossed'] and worse['closed'] == -1


def test_lineage_share_neutrality_undefined_and_full_composition():
    r = recovery(cells('NG'), cells('NG'), cells('NGCC'))
    assert r['closed'] is None and r['start_gap'] == r['end_gap'] == 0
    assert r['tv_after'] == r['tv_end'] == Fraction(1, 2)
    assert 'start_gap' not in recovery(cells('CC'), cells('NG'), cells('NG'))


def test_only_original_survivors_contribute_to_response():
    prep = cells('GNGC')
    kept = np.arange(4)
    # Added G cells can change but cannot count as progenitor responses.
    r = measure(prep, kept, cells('GNGCGG'), cells('GNGCNN'), prep, 'add_G')
    assert r['direction'] is False and r['tagged'] == {'C': 1}
    # Surviving progenitor becomes N after N removal.
    kept = np.array([0, 2, 3])
    success = measure(prep, kept, cells('GGC'), cells('GGN'), prep, 'remove_N')
    assert success['direction'] is True and success['single_changes'] == 0
    assert measure(prep, kept, cells('GGC'), cells('GGN'), cells('GNGG'), 'remove_N')['direction'] is None
    summary = summarize([success])
    assert summary['exact_returns'] == 1 and summary['median_fraction_closed'] == 1


def test_same_preparation_must_be_evaluable_on_both_removals():
    group = {('remove_G', 2): {(0, 0): {'direction': True}, (0, 1): {'direction': True}},
             ('remove_N', 2): {(0, 0): {'direction': False}, (0, 1): {'direction': None},
                               (1, 0): {'direction': True}}}
    assert paired_removals(group, 2) == {
        'both_evaluable': 1, 'both_succeeded': 0,
        'noise_histories_evaluable': 1, 'noise_histories_succeeding_at_one_or_more_spreads': 0,
        'by_spread': {'0': [0, 1], '1': [0, 0], '2': [0, 0]}}
