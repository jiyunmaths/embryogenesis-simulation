import numpy as np
import pytest

from benchmarks.stage_response.early_circuit_erk import evaluate, support
from benchmarks.stage_response.progenitor_circuit_erk_order import windows


def test_one_endpoint_in_only_one_preparation_cannot_be_validated():
    rows = [dict(embryo=e,truth=t,start='DP',duration=30) for e,t in
            [('a','DP'),('a','EPI'),('b','DP'),('c','unclassified')]]
    report, predictions = evaluate(rows,save_scores=True)
    item = report['outcomes']['any_gata6']
    assert item['cells']==3 and item['mixed_preparations']==1
    assert item['negative_preparations']==1 and item['gain'] is None
    assert report['final']['unclassified']==1 and not predictions
    counts = support([],{'DP'},{'EPI'})
    assert counts['preparations']==counts['positive_cells']==0


def test_short_noise_window_matches_a_longer_sequence_and_rejects_overlap():
    def draws(ages):
        rng = np.random.default_rng(39)
        return dict(windows(rng,[0,1],.25,100,ages=ages))
    np.testing.assert_array_equal(draws((10,20))[20],draws((20,))[20])
    with pytest.raises(ValueError,match='nonoverlapping'):
        draws((10,11))
